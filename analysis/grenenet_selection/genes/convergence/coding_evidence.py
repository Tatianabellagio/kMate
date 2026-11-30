#!/usr/bin/env python
"""A second evidence track for the non-SNP variants that change a coding sequence.

The main matrix (score_evidence.py) was built around GPX6, a promoter deletion, and three
of its lines -- mechanism, chromatin, motif -- are defined for regulatory positions. A
coding indel can reach at most climate + locus + gwas + mechanism + expression, so the
ranking leans to promoters by construction. This track asks the coding question instead:
what does the variant do to the PROTEIN, and is the expression consequence the one that
mechanism predicts?

Expression is not a generic readout for coding variants. A premature stop that triggers
nonsense-mediated decay lowers the mRNA, and a whole-gene deletion removes it -- both
constitutively, so a single-condition rosette dataset can see them. An in-frame change, a
missense or a truncation in the last exon changes the protein and leaves the mRNA alone,
so a null expression result says nothing about them. The expression line therefore counts
only where the predicted mechanism expects lower expression, and is tested one-sided.

Per variant (the 89 CDS-affecting records in the evidence matrix):
  consequence     gene_loss / ptc_nmd / ptc_escape / coding_sv / cterm / inframe / synonymous,
                  from the transcript model (build_sv_hit_dossier.tx_effect) plus an NMD call:
                  premature stop > 50 nt upstream of the last exon-exon junction
  protein_frac_lost   fraction of the reference protein removed or replaced
  pfam            InterPro Pfam matches for the gene's UniProt entry (cached); `domain_hit`
                  = the affected residues overlap a Pfam domain
  protein_grade   3 gene loss / NMD / >= 50% lost; 2 >= 10% lost, domain hit by a truncation,
                  coding SV, in-frame >= 10 aa; 1 small in-frame change inside a domain; 0 else

Lines: L_climate, L_locus, L_gwas (from the main matrix), L_protein (grade >= 2),
L_expr_pred (expected lower, observed lower, one-sided BH q < 0.10 within that set, beats
the lineage control). The `_2` versions use the pc3 + bio15 dropped climate and locus lines.
Flags, never filters: repeat_copy (indel changes a repeat copy number -- the least reliable
indel call class), effect_ambiguous (same-length alleles at the key with different
effects), isoforms_disagree, uniprot_len_mismatch, expr_unexpected (expression differs
where no mechanism predicts it -- points at a linked regulatory variant), plus the
genotype flags carried from the main matrix.

env: kmate; needs outbound HTTPS for UniProt / InterPro on the first run (cached after).
Compute node, ~2 min. Writes results{lib.VSUF}/coding_evidence.csv.
"""
from __future__ import annotations
import os, sys, json, time, urllib.request, urllib.parse
import numpy as np, pandas as pd
from statsmodels.stats.multitest import multipletests

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import build_sv_hit_dossier as BD                                # noqa: E402

lib = BD.lib
OUT = lib.CONV_RESULTS                                           # results{lib.VSUF} (KMATE_PANEL)
K4 = ["chrom", "pos", "ref_len", "alt_len"]
CODING = ["gene loss", "truncation", "in-frame / minor coding"]
CACHE = f"{lib.CONV_RESULTS_SHARED}/coding_pfam_cache.json"     # per-gene Pfam lookups: panel-independent, shared
UA = {"User-Agent": "kmate-analysis/1.0 (candidate-gene review)"}
NMD_NT = 50


def nmd_call(t: dict, mut_aa: int, net: int) -> tuple[bool | None, str]:
    """Would a stop after `mut_aa` codons trigger NMD on transcript `t`?

    Stop position is taken in REFERENCE transcript coordinates (mutant CDS offset minus
    the indel's net length, since the stop lies downstream of the change). NMD is called
    when the stop ends more than 50 nt upstream of the last exon-exon junction.
    """
    ex, cds, strand = t["exons"], t["cds"], t["strand"]
    if not cds:
        return None, "no CDS"
    if len(ex) == 1:
        return False, "single-exon transcript"
    order = ex if strand == "+" else ex[::-1]
    cds_start = cds[0][0] if strand == "+" else cds[-1][1]
    tx5 = 0
    for s, e in order:
        if s <= cds_start <= e:
            tx5 += (cds_start - s) if strand == "+" else (e - cds_start)
            break
        tx5 += e - s + 1
    stop_end = tx5 + mut_aa * 3 + 3 - net
    last_jn = sum(e - s + 1 for s, e in order[:-1])
    d = last_jn - stop_end
    return d > NMD_NT, f"stop ends {d} nt before the last junction ({len(ex)} exons)"


def _get(url: str) -> bytes:
    for k in range(4):
        try:
            return urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=60).read()
        except Exception:
            time.sleep(2 ** (k + 1))
    raise RuntimeError(f"failed: {url}")


def pfam_for(genes: list[str]) -> dict:
    """gene -> {acc, reviewed, length, domains: [(pfam, name, start, end)]}; cached."""
    cache = json.load(open(CACHE)) if os.path.exists(CACHE) else {}
    for g in genes:
        if g in cache:
            continue
        q = urllib.parse.quote(f"gene:{g} AND organism_id:3702")
        tsv = _get(f"https://rest.uniprot.org/uniprotkb/search?query={q}"
                   "&fields=accession,reviewed,length,gene_oln&format=tsv").decode().splitlines()[1:]
        rows = [r.split("\t") for r in tsv if r]
        rows = [r for r in rows if g.lower() in r[3].lower().replace(";", " ").split()]
        if not rows:
            cache[g] = None; continue
        rows.sort(key=lambda r: (r[1] != "reviewed", -int(r[2])))
        acc, rev, ln = rows[0][0], rows[0][1] == "reviewed", int(rows[0][2])
        doms = []
        raw = _get(f"https://www.ebi.ac.uk/interpro/api/entry/pfam/protein/uniprot/{acc}/")
        if raw.strip():
            for r in json.loads(raw)["results"]:
                m = r["metadata"]
                for p in r["proteins"]:
                    for loc in p["entry_protein_locations"]:
                        for f in loc["fragments"]:
                            doms.append((m["accession"], m["name"], int(f["start"]), int(f["end"])))
        cache[g] = dict(acc=acc, reviewed=rev, length=ln, domains=sorted(doms, key=lambda x: x[2]))
        json.dump(cache, open(CACHE, "w"))
    return cache


def consequence(r, t) -> dict:
    f, wt, mt = r.site_feature, r.wt_aa, r.mut_aa
    net = int(r.alt_len - r.ref_len)
    o = dict(consequence="", nmd=None, nmd_note="", aff_lo=np.nan, aff_hi=np.nan,
             protein_frac_lost=np.nan)
    pp = int(str(r.protein_pos).split("/")[0]) if isinstance(r.protein_pos, str) and "/" in r.protein_pos else None
    if f == "CDS:whole-CDS-deleted":
        o.update(consequence="gene_loss", protein_frac_lost=1.0, aff_lo=1, aff_hi=9e9)
    elif f == "CDS:span":
        o.update(consequence="coding_sv")
    elif f == "CDS:synonymous":
        o.update(consequence="synonymous", protein_frac_lost=0.0)
    elif f == "CDS:truncating" and pp and net % 3 == 0 and net < 0 and wt - mt <= -net // 3 + 1:
        # the annotator calls an in-frame deletion "truncating" because the protein is shorter
        o.update(consequence="inframe", aff_lo=pp, aff_hi=pp - net // 3,
                 protein_frac_lost=(wt - mt) / wt)
    elif f in ("CDS:truncating", "CDS:frameshift") and pp:
        # a frameshift corrupts everything from the change on; an in-frame stop removes the tail
        lost = max(0.0, 1 - (pp - 1) / wt) if net % 3 else max(0.0, 1 - mt / wt)
        o.update(aff_lo=pp, aff_hi=wt, protein_frac_lost=lost)
        if f == "CDS:frameshift" or lost < 0.10:
            o["consequence"] = "cterm"
        else:
            nmd, note = nmd_call(t, int(mt), net) if t else (None, "no transcript")
            o.update(consequence="ptc_nmd" if nmd else "ptc_escape", nmd=nmd, nmd_note=note)
    elif f in ("CDS:in-frame", "CDS:altered", "CDS:stop-lost") and pp:
        o.update(consequence="inframe", aff_lo=pp, aff_hi=pp + max(1, abs(net) // 3),
                 protein_frac_lost=abs(net) / 3 / wt)
    return o


def main():
    D = pd.read_csv(f"{OUT}/drop_pc3+bio15_sensitivity.csv", low_memory=False)
    D = D[D["mode"].isin(CODING)].copy()
    R = pd.read_csv(f"{OUT}/repeat_variants.csv", low_memory=False)
    R["sev"] = R.site_feature.map(BD.SEVERITY).fillna(0)
    amb = (R.groupby(K4).protein_effect.nunique() > 1).rename("effect_ambiguous").reset_index()
    R = R.sort_values("sev", ascending=False).drop_duplicates(K4)
    add = ["site_tx", "protein_pos", "wt_aa", "mut_aa", "n_isoforms", "isoforms_disagree",
           "isoform_effects", "unit", "n_units_changed", "REF", "ALT"]
    D = D.drop(columns=[c for c in add if c in D]).merge(R[K4 + add], on=K4, how="left")
    D = D.merge(amb, on=K4, how="left")
    print(f"{len(D)} coding variants in {D.target_gene.nunique()} genes", flush=True)

    _, tx, _ = BD.load_tair_features()
    C = pd.DataFrame([consequence(r, tx.get(r.site_tx)) for r in D.itertuples()], index=D.index)
    D = pd.concat([D, C], axis=1)

    P = pfam_for(sorted(D.site_effect_gene.dropna().unique()))
    hit, names, mism = [], [], []
    for r in D.itertuples():
        p = P.get(r.site_effect_gene)
        if not p:
            hit.append(np.nan); names.append(""); mism.append(np.nan); continue
        mism.append(bool(np.isfinite(r.wt_aa) and int(r.wt_aa) != p["length"]))
        if not np.isfinite(r.aff_lo):
            hit.append(np.nan); names.append(""); continue
        h = [d for d in p["domains"] if d[3] >= r.aff_lo and d[2] <= r.aff_hi]
        hit.append(bool(h)); names.append(";".join(sorted({d[1] for d in h})))
    D["domain_hit"], D["domains_hit"], D["uniprot_len_mismatch"] = hit, names, mism
    D["pfam_all"] = [";".join(f"{d[1]}[{d[2]}-{d[3]}]" for d in (P.get(g) or {}).get("domains", []))
                     for g in D.site_effect_gene]

    fl, dh, cq = D.protein_frac_lost.fillna(0), D.domain_hit.fillna(False).astype(bool), D.consequence
    inframe_aa = (D.alt_len - D.ref_len).abs() / 3
    D["protein_grade"] = np.select(
        [cq.isin(["gene_loss", "ptc_nmd"]) | (fl >= 0.5),
         (fl >= 0.10) | ((cq == "cterm") & dh) | (cq == "coding_sv")
         | ((cq == "inframe") & (inframe_aa >= 10)),
         dh & cq.isin(["inframe", "cterm"])],
        [3, 2, 1], 0)
    D["L_protein"] = (D.protein_grade >= 2).astype(int)

    D["expr_expect"] = np.where(cq.isin(["gene_loss", "ptc_nmd"]), "lower", "none")
    t = (D.expr_expect == "lower") & D.p_expr.notna()
    D["p_expr_lower"] = np.where(D.expr_fold < 1, D.p_expr / 2, 1 - D.p_expr / 2)
    D.loc[t, "q_expr_lower"] = multipletests(D.loc[t, "p_expr_lower"], method="fdr_bh")[1]
    D["L_expr_pred"] = (t & (D.q_expr_lower < 0.10) & (D.p_expr_emp <= 0.05)).astype(int)
    D["expr_unexpected"] = (D.expr_expect == "none") & (D.L_expression == 1)
    D["repeat_copy"] = D.repeat_copy_change.astype(str).str.lower().eq("true")

    L = ["L_climate", "L_locus", "L_gwas", "L_protein", "L_expr_pred"]
    D["n_lines_coding"] = D[L].sum(1)
    D["n_lines_coding_2"] = D[["L_climate_2", "L_locus_2", "L_gwas", "L_protein",
                               "L_expr_pred"]].sum(1)
    keep = (K4 + ["size", "vclass", "target_gene", "site_effect_gene", "site_tx", "store_row",
                  "site_feature", "protein_effect", "consequence", "nmd", "nmd_note",
                  "protein_frac_lost", "domain_hit", "domains_hit", "pfam_all", "protein_grade"]
            + L + ["n_lines_coding", "L_climate_2", "L_locus_2", "n_lines_coding_2",
                   "best_axis", "pct_sel", "best_axis_2", "pct_sel_2", "gw_share",
                   "local_rank", "snp_rivals", "in_gea", "in_gwas", "gea_n_clusters",
                   "expr_expect", "expr_fold", "p_expr", "p_expr_lower", "q_expr_lower",
                   "p_expr_emp", "gene_median_raw", "n_car_expr", "n_ref_expr",
                   "expr_unexpected", "carriers", "called", "call_rate_lt90", "mac_lt5",
                   "gene_silent", "af_shared_vector", "repeat_copy", "unit",
                   "effect_ambiguous", "isoforms_disagree", "n_isoforms",
                   "uniprot_len_mismatch", "n_lines"])
    D = D[keep].sort_values(["n_lines_coding", "protein_grade", "pct_sel"], ascending=False)
    D.to_csv(f"{OUT}/coding_evidence.csv", index=False)
    print("consequence:", D.consequence.value_counts().to_dict())
    print("protein_grade:", D.protein_grade.value_counts().sort_index().to_dict())
    print("lines:", {c: int(D[c].sum()) for c in L})
    print("n_lines_coding:", D.n_lines_coding.value_counts().sort_index().to_dict())
    print(f"wrote {OUT}/coding_evidence.csv")


if __name__ == "__main__":
    main()
