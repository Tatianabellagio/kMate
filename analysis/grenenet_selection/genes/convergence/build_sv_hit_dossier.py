#!/usr/bin/env python
"""Per-locus dossier for every significant SV insertion: what IS it, and what could it DO?

`build_sv_cargo.py` gives each of the 193 hit insertion loci its content from the project's one
source (`sv_content.record_content`): the 8-class content class of its event (sv_event_gcargo.csv
`cls`), the TE classification of the allele (graffite/sv_repeat_class_records.csv: span_te, cargo,
top_family, top_superfamily, top_div) and the Col-0 genes a carrier assembly places inside it
(asm_genes/), plus descriptive evidence (adjacent-copy blastn, bp-level carrier CDS / TRASH /
organellar coverage). This goes locus by locus and adds everything else that can be said:

  1. THE SEQUENCE ITSELF (arch3 ALT allele): GC, dustmasker low-complexity fraction, internal
     tandem period, terminal poly-A/T.
  2. THE LANDING SITE in TAIR10, for EVERY transcript of every gene at the site: feature (CDS /
     UTR / non-coding exon / intron); for CDS the full mutant protein (length, truncation,
     inserted peptide); for introns the distance to the nearest splice site. The locus is
     summarised by its most severe transcript; `isoform_effects` lists them all.
  3. GENE FUNCTION for the site gene, nearest gene and carried (copied) genes (TAIR GO +
     UniProt, `annotate_genes_tair_uniprot.py`).

One row per locus is built from the DOMINANT record (most carriers); record-level facts that
differ between split records are carried as counts. The carrier evidence comes from one lift-back
per record; each record is one founder haplotype and the assemblies are long-read, so one
assembly represents it.

Env: kmate (Bio, network for UniProt), dustmasker from novelseq. Compute node, ~5 min.
Writes results{lib.VSUF}/sv_hit_dossier.csv, sv_hit_dossier_records.csv, sv_hit_dossier_genes.csv.
"""
from __future__ import annotations
import os, sys, re, subprocess
import numpy as np, pandas as pd
from Bio.Seq import Seq

HERE = os.path.dirname(os.path.abspath(__file__))
GEA = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, GEA)
sys.path.insert(0, HERE)
sys.path.insert(0, f"{GEA}/r2_gea_nonsnp/phase1_replication")
import lib                                                       # noqa: E402
import sv_content as SC                                          # noqa: E402

OUT = lib.CONV_RESULTS          # results{lib.VSUF}: the panel version's (KMATE_PANEL; arch3 = results/)
CACHE = f"{OUT}/dossier_cache"
R1 = lib.SV_ADAPTIVE            # the panel version's SV layer; NOTE arch3v2 has no seq/ (insertion FASTA) yet, so main()
                                # stops there under arch3v2. load_tair_features / site_effect (audit_candidate) are panel-independent.
CHROMS = SC.CHROMS
K4 = ["unit"]                                   # a hit locus = one v2 GEA unit (never chrom/pos/ref_len/alt_len: not a key)
SPLICE_BP = 10
CEN = {"Chr1": 15.086, "Chr2": 3.607, "Chr3": 13.587, "Chr4": 3.956, "Chr5": 11.725}


def load_inputs():
    L = pd.read_csv(f"{OUT}/sv_hit_cargo.csv", keep_default_na=False)
    R = pd.read_csv(f"{OUT}/sv_hit_cargo_records.csv", keep_default_na=False)
    for df in (L, R):
        for c in ("pos", "ref_len", "alt_len"):
            df[c] = df[c].astype(int)
    assert "content_all" in L and "c_trash_frac" in R, "rerun build_sv_cargo.py (content + evidence)"
    R["ok"] = R.lifted.astype(str).str.lower().eq("true")
    for c in [c for c in R if c.startswith("c_") and c.endswith("_frac")] + ["flank_adj_cov", "flank_cov"]:
        R[c] = pd.to_numeric(R[c], errors="coerce")
    for c in ("span_te", "span_simple", "top_div"):
        L[c] = pd.to_numeric(L[c], errors="coerce")
    return L, R


# ---------------------------------------------------------------------------------------------
# 1. sequence-intrinsic
# ---------------------------------------------------------------------------------------------
def tandem_period(s: str, max_p: int = 500, min_match: float = 0.80):
    """Smallest period p with s[i]==s[i+p] for >= min_match of positions and >= 2 copies."""
    a = np.frombuffer(s.encode(), dtype=np.uint8)
    for p in range(1, min(max_p, len(a) // 2) + 1):
        if (a[:-p] == a[p:]).mean() >= min_match:
            return p, len(a) / p
    return 0, 0.0


def terminal_run(s: str) -> int:
    m1 = re.search(r"(A+|T+)$", s); m2 = re.match(r"^(A+|T+)", s)
    return max(len(m1.group(0)) if m1 else 0, len(m2.group(0)) if m2 else 0)


def dust_fraction(seqs: dict) -> dict:
    fa = f"{CACHE}/ins.fa"
    with open(fa, "w") as f:
        for k, s in seqs.items():
            f.write(f">{k}\n{s}\n")
    out = subprocess.run([f"{SC.NOVEL}/dustmasker", "-in", fa, "-outfmt", "fasta"],
                         capture_output=True, text=True, check=True).stdout
    res, k, buf = {}, None, []
    for line in out.splitlines() + [">"]:
        if line.startswith(">"):
            if k is not None:
                s = "".join(buf); res[k] = sum(c.islower() for c in s) / max(len(s), 1)
            k, buf = (line[1:].split()[0] if len(line) > 1 else None), []
        else:
            buf.append(line.strip())
    return res


# ---------------------------------------------------------------------------------------------
# TAIR10 features: TE intervals, genes, and every transcript
# ---------------------------------------------------------------------------------------------
TX_TYPES = {"mRNA", "ncRNA", "miRNA", "snoRNA", "snRNA", "tRNA", "rRNA", "pseudogenic_transcript"}
EXON_TYPES = {"exon", "pseudogenic_exon"}


def _attrs(s):
    return dict(p.split("=", 1) for p in s.strip().strip(";").split(";") if "=" in p)


def load_tair_features():
    te = {c: [] for c in CHROMS}; gn = {c: [] for c in CHROMS}
    tx, exons, cds = {}, {}, {}
    for line in open(lib.TAIR10_GENES_TE):
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[0] not in te:
            continue
        s, e, t, a = int(f[3]), int(f[4]), f[2], _attrs(f[8])
        if t == "transposable_element":
            te[f[0]].append((s, e, a.get("Alias", "")))
        elif t in ("gene", "transposable_element_gene", "pseudogene"):
            kind = {"gene": a.get("Note", "gene"), "transposable_element_gene": "TE_gene",
                    "pseudogene": "pseudogene"}[t]
            gn[f[0]].append((s, e, a.get("ID", ""), kind, f[6]))
        elif t in TX_TYPES:
            tx[a["ID"]] = dict(gene=a.get("Parent", "").split(",")[0], chrom=f[0], start=s, end=e, strand=f[6])
        elif t in EXON_TYPES:
            for p in a.get("Parent", "").split(","):
                exons.setdefault(p, []).append((s, e))
        elif t == "CDS":
            cds.setdefault(a.get("Parent", "").split(",")[0], []).append((s, e))
    iv = {}
    for nm, d in (("te", te), ("gene", gn)):
        iv[nm] = {}
        for c, v in d.items():
            v.sort()
            iv[nm][c] = (np.array([x[0] for x in v]), np.array([x[1] for x in v]), [x[2:] for x in v])
    by_gene = {}
    for tid, t in tx.items():
        t["exons"] = sorted(exons.get(tid, [(t["start"], t["end"])]))
        t["cds"] = sorted(cds.get(tid, []))
        by_gene.setdefault(t["gene"], []).append(tid)
    return iv, tx, {g: sorted(v) for g, v in by_gene.items()}


# ---------------------------------------------------------------------------------------------
# 2. landing site, every transcript
# ---------------------------------------------------------------------------------------------
SEVERITY = {"CDS:whole-CDS-deleted": 9, "CDS:span": 8, "CDS:truncating": 7, "CDS:frameshift": 6,
            "CDS:stop-lost": 6, "CDS:in-frame": 5, "CDS:altered": 4, "splice-region": 4,
            "exon-intron span": 4, "CDS:synonymous": 2, "5'UTR": 3, "3'UTR": 3,
            "exon(non-coding)": 3, "intron": 2, "transcript(other)": 1}


def change_coords(r, alt, ref):
    """-> (p0, p1, ins): REF bases p0..p1 (1-based, inclusive) are replaced by `ins`, after trimming
    the prefix/suffix REF and ALT share. For a pure insertion p1 = p0 - 1 (the new bases go
    between p0-1 and p0)."""
    REF = ref[r.chrom][r.pos - 1:r.pos - 1 + r.ref_len]
    i = 0
    while i < min(len(REF), len(alt)) and REF[i] == alt[i]:
        i += 1
    j = 0
    while j < min(len(REF), len(alt)) - i and REF[-1 - j] == alt[-1 - j]:
        j += 1
    return r.pos + i, r.pos + r.ref_len - 1 - j, alt[i:len(alt) - j]


def _in_any(x, ivs):
    return any(s <= x <= e for s, e in ivs)


def tx_effect(t, r, alt, ref) -> dict:
    """Consequence of one record on one transcript, over the whole changed span."""
    strand, ex, cds = t["strand"], t["exons"], t["cds"]
    p0, p1, ins = change_coords(r, alt, ref)
    out = dict(feature="", effect="", protein_pos="", ins_peptide="", wt_aa="", mut_aa="",
               wt_context="", mut_context="", intron_no="", splice_dist="")
    pure_ins = p1 < p0
    a, b = (p0 - 1, p0) if pure_ins else (p0, p1)        # insertion: junction a|b; else bases a..b
    if not pure_ins and (p1 < t["start"] or p0 > t["end"]):
        return None                                      # only the shared anchor base touches it
    if pure_ins and (b < t["start"] or a > t["end"]):
        return None
    net = len(ins) - (0 if pure_ins else p1 - p0 + 1)

    seg = [x for x in cds if x[0] <= a and b <= x[1]]    # the whole change inside one CDS segment
    if seg:
        chrom_seq = ref[r.chrom]
        mut_g = chrom_seq[:p0 - 1] + ins + chrom_seq[(p0 - 1 if pure_ins else p1):]
        wt_tx = "".join(chrom_seq[cs - 1:ce] for cs, ce in cds)
        mt_tx = "".join(mut_g[cs - 1:ce] if ce < p0 else
                        (mut_g[cs - 1 + net:ce + net] if cs > (p0 - 1 if pure_ins else p1) else mut_g[cs - 1:ce + net])
                        for cs, ce in cds)
        if strand == "+":
            before = sum(max(0, min(ce, p0 - 1) - cs + 1) for cs, ce in cds)
        else:
            last = a if pure_ins else p1
            before = sum(max(0, ce - max(cs, last + 1) + 1) for cs, ce in cds)
            wt_tx = str(Seq(wt_tx).reverse_complement()); mt_tx = str(Seq(mt_tx).reverse_complement())
        wt = str(Seq(wt_tx[:len(wt_tx) // 3 * 3]).translate()).split("*")[0]
        mt = str(Seq(mt_tx[:len(mt_tx) // 3 * 3]).translate()).split("*")[0]
        i = before // 3
        frame = "in-frame" if net % 3 == 0 else "frameshift"
        expected = len(wt) + net // 3
        diff = sum(x != y for x, y in zip(wt, mt))
        out.update(protein_pos=f"{i + 1}/{len(wt)}", wt_aa=len(wt), mut_aa=len(mt),
                   wt_context=wt[max(0, i - 10):i + 11],
                   mut_context=mt[max(0, i - 10):i + 11 + max(0, net // 3)])
        if mt == wt:
            f, e = "CDS:synonymous", f"protein unchanged ({len(wt)} aa)"
        elif len(mt) < len(wt):
            f, e = "CDS:truncating", (f"{frame}; protein ends at {len(mt)} of {len(wt)} aa "
                                      f"({100*len(mt)/max(len(wt), 1):.0f}%)")
        elif frame == "in-frame" and len(mt) == expected:
            f, e = "CDS:in-frame", f"in-frame {net // 3:+d} aa, no new stop ({len(wt)} -> {len(mt)} aa)"
            if net > 0:
                out["ins_peptide"] = mt[i:i + net // 3 + 1]
        elif frame == "in-frame" and len(mt) > expected:
            f, e = "CDS:stop-lost", f"in-frame, stop codon lost: {len(wt)} -> {len(mt)} aa"
        elif frame == "in-frame":
            f, e = "CDS:altered", (f"new stop inside the inserted sequence: {len(mt)} aa vs {len(wt)} "
                                   f"({diff} residue(s) of the reference length changed)")
        else:
            f, e = "CDS:frameshift", f"frameshift; C-terminus replaced, {len(wt)} -> {len(mt)} aa"
        out.update(feature=f, effect=e)
        return out

    in_ex_a, in_ex_b = _in_any(a, ex), _in_any(b, ex)
    cds_bp = 0 if pure_ins else sum(max(0, min(ce, p1) - max(cs, p0) + 1) for cs, ce in cds)
    tot_cds = sum(ce - cs + 1 for cs, ce in cds)
    if cds_bp:
        if cds_bp == tot_cds:
            out.update(feature="CDS:whole-CDS-deleted", effect=f"deletes the entire coding sequence ({tot_cds} bp)")
        else:
            out.update(feature="CDS:span", effect=(f"deletes {cds_bp} of {tot_cds} coding bp across an exon/CDS "
                                                   f"boundary ({'in-frame' if net % 3 == 0 else 'frameshift'} "
                                                   f"if spliced as is)"))
        return out
    if pure_ins and (a < t["start"] or b > t["end"]):
        three = (b > t["end"]) == (strand == "+")
        f = "3'UTR" if three else "5'UTR"
        out.update(feature=f, effect=f"insertion at the transcript's {'3' if three else '5'}' end")
        return out
    if pure_ins and in_ex_a != in_ex_b:
        out.update(feature="splice-region", effect="insertion exactly at an exon/intron junction", splice_dist=0)
        return out
    if not pure_ins and (in_ex_a != in_ex_b or any(p0 < s <= p1 or p0 <= e < p1 for s, e in ex)):
        out.update(feature="exon-intron span", effect="deletion spans an exon/intron junction (non-coding exon)")
        return out
    mid = (a + b) / 2
    if in_ex_a and in_ex_b:
        if not cds:
            f = "exon(non-coding)"
        else:
            upstream = (mid < cds[0][0]) if strand == "+" else (mid > cds[-1][1])
            f = "5'UTR" if upstream else "3'UTR"
        out.update(feature=f, effect=f)
        return out
    for n in range(len(ex) - 1):
        e0, s1 = ex[n][1], ex[n + 1][0]                     # last base of exon n, first base of exon n+1
        if e0 < mid < s1:
            k = n + 1 if strand == "+" else len(ex) - 1 - n
            d = int(min(a - e0, s1 - b)) if pure_ins else int(min(p0 - e0 - 1, s1 - p1 - 1))
            f = "splice-region" if d <= SPLICE_BP else "intron"
            out.update(feature=f, intron_no=f"{k}/{len(ex) - 1}", splice_dist=d,
                       effect=f"intron {k}/{len(ex) - 1}, {d} bp from the nearest exon")
            return out
    out.update(feature="transcript(other)", effect="inside the transcript span")
    return out


def genes_overlapping(iv, chrom, lo, hi):
    st, en, lab = iv.get(chrom, (np.array([]),) * 2 + ([],))
    if len(st) == 0:
        return []
    j = np.searchsorted(st, hi, side="right")
    return [lab[i] for i in range(max(0, j - 300), j) if en[i] >= lo]


def site_effect(r, alt, ref, iv, tx, by_gene) -> dict:
    """Most severe effect over every transcript of every gene the REF span touches. The
    per-transcript list covers all genes; `n_isoforms` / `isoforms_disagree` refer to the
    transcripts of the chosen gene only."""
    out = dict(site_effect_gene="", site_gene_type="", site_strand="", site_feature="", site_tx="",
               protein_effect="", protein_pos="", ins_peptide="", wt_aa="", mut_aa="",
               wt_context="", mut_context="", intron_no="", splice_dist="", isoform_effects="",
               n_isoforms=0, isoforms_disagree=False, n_genes_hit=0)
    lo, hi = r.pos, r.pos + max(r.ref_len, 1) - 1
    genes = genes_overlapping(iv["gene"], r.chrom, lo, hi)
    effs = []
    for gid, kind, strand in genes:
        for tid in by_gene.get(gid, []):
            t = tx[tid]
            if t["start"] <= hi and t["end"] >= lo:
                e = tx_effect(t, r, alt, ref)
                if e is None:
                    continue
                effs.append((SEVERITY.get(e["feature"], 0), tid, gid, kind, strand, e))
    if not effs:                          # no transcript is touched by a changed base
        return out
    effs.sort(key=lambda x: (-x[0], x[1]))
    sev, tid, gid, kind, strand, e = effs[0]
    same = [x for x in effs if x[2] == gid]
    out.update(site_effect_gene=gid, site_gene_type=kind, site_strand=strand, site_feature=e["feature"],
               site_tx=tid, protein_effect=e["effect"], protein_pos=e["protein_pos"],
               ins_peptide=e["ins_peptide"], wt_aa=e["wt_aa"], mut_aa=e["mut_aa"],
               wt_context=e["wt_context"], mut_context=e["mut_context"],
               intron_no=e["intron_no"], splice_dist=e["splice_dist"], n_isoforms=len(same),
               isoforms_disagree=len({x[5]["feature"] for x in same}) > 1,
               n_genes_hit=len({x[2] for x in effs}),
               isoform_effects=" | ".join(f"{x[1]}: {x[5]['effect']}" for x in effs))
    return out


# ---------------------------------------------------------------------------------------------
def main():
    os.makedirs(CACHE, exist_ok=True)
    L, R = load_inputs()
    print(f"{len(L)} hit loci, {len(R)} records, {int(R.ok.sum())} with a trusted lift-back", flush=True)
    ref = SC.load_ref()
    alt = SC.load_alt(f"{R1}/seq", set(R.key))
    ins = {k: SC.inserted_part(ref[c][p - 1:p - 1 + rl], alt[k])
           for k, c, p, rl in zip(R.key, R.chrom, R.pos, R.ref_len)}
    R["gc"] = R.key.map(lambda k: (ins[k].count("G") + ins[k].count("C")) / max(len(ins[k]), 1))
    tp = {k: tandem_period(ins[k]) for k in R.key}
    R["tandem_period"] = R.key.map(lambda k: tp[k][0]); R["tandem_copies"] = R.key.map(lambda k: round(tp[k][1], 1))
    R["polyA_end"] = R.key.map(lambda k: terminal_run(ins[k]))
    R["dust_frac"] = R.key.map(dust_fraction(ins))
    print("[1] sequence stats done", flush=True)

    iv, tx, by_gene = load_tair_features()
    E = pd.DataFrame([site_effect(r, alt[r.key], ref, iv, tx, by_gene) for r in R.itertuples()], index=R.index)
    R = pd.concat([R, E], axis=1)
    R["ins_seq"] = R.key.map(ins)
    R.to_csv(f"{OUT}/sv_hit_dossier_records.csv", index=False)
    print("[2] site effects done (all transcripts)", flush=True)

    # ---- one row per locus: dominant record + counts -------------------------------------
    dom = R.sort_values("n_alt", ascending=False).groupby(K4, sort=False).first().reset_index()
    keep = ["key", "ins_len", "gc", "tandem_period", "tandem_copies", "polyA_end", "dust_frac",
            "flank_cov", "flank_adj_cov", "flank_best_id", "flank_best_dist",
            "event_key", "rep_key", "gene_kind", "top_family_frac", "n_te_families", "tsd_status", "tsd_len",
            "asm", "ok", "c_helixer_frac", "c_helixer_cds_frac", "c_helixer_orphan", "c_helixer_len",
            "c_liftoff_frac", "c_liftoff_cds_frac", "c_liftoff_genes", "c_liftoff_extra_copy",
            "c_trash_frac", "c_trash_family", "c_repeat_frac", "c_repeat_type", "c_organellar_frac",
            "site_effect_gene", "site_gene_type", "site_strand", "site_feature", "site_tx", "protein_effect",
            "protein_pos", "ins_peptide", "wt_aa", "mut_aa", "wt_context", "mut_context", "intron_no", "splice_dist",
            "isoform_effects", "n_isoforms", "isoforms_disagree", "n_genes_hit", "ins_seq"]
    D = L.merge(dom[K4 + keep].rename(columns={"key": "dom_key"}), on=K4, how="left", validate="1:1")
    agg = R.groupby(K4).agg(
        truncating_records=("site_feature", lambda s: f"{(s == 'CDS:truncating').sum()}/{s.str.startswith('CDS').sum()}"
                            if s.str.startswith("CDS").any() else ""),
        carrier_asms=("asm", lambda s: s.nunique()),
        trash_family_best=("key", lambda k: _best_trash_family(R.loc[k.index])),
        orphan_any=("c_helixer_orphan", lambda s: ",".join(sorted({x for v in s.fillna("") for x in str(v).split(",") if x}))[:120]),
        n_carriers=("n_alt", "sum")).reset_index()
    D = D.merge(agg, on=K4, how="left")
    D["cen_dist"] = [abs(p / 1e6 - CEN[c]) for c, p in zip(D.chrom, D.pos)]
    for c in [c for c in D if c.startswith("max_")] + ["dust_frac", "gc", "c_helixer_frac"]:
        D[c] = pd.to_numeric(D[c], errors="coerce").fillna(0.0)

    # ---- gene function ------------------------------------------------------------------
    genes = set()
    for col in ("site_gene", "nearest_gene", "copied_gene", "gene", "site_effect_gene"):
        for v in D[col].astype(str):
            genes |= {x.split("_")[0] for x in re.split("[,;]", v) if x.upper().startswith("AT")}
    ann_f = f"{OUT}/sv_hit_dossier_genes.csv"
    if os.path.exists(ann_f) and set(pd.read_csv(ann_f).gene) >= genes:
        GA = pd.read_csv(ann_f, keep_default_na=False)
    else:
        import annotate_genes_tair_uniprot as AG
        GA = AG.annotate(sorted(genes)); GA.to_csv(ann_f, index=False)
    nm = {g: (s or p or t) for g, s, p, t in zip(GA.gene, GA.symbol, GA.protein_name, GA.tair_name)}
    pn = {g: (p or t or m) for g, p, t, m in zip(GA.gene, GA.protein_name, GA.tair_name, GA.mygene_name)}

    def lab(g):
        g = str(g).split("_")[0]
        return f"{g} [{pn.get(g, '') or '?'}]" if g else ""
    D["site_gene_fn"] = D.site_gene.map(lambda v: "; ".join(lab(x) for x in str(v).split(",") if x))
    D["nearest_gene_fn"] = D.nearest_gene.map(lab)
    D["copied_gene_fn"] = D.copied_gene.map(lambda v: "; ".join(lab(x) for x in str(v).split(",") if x))
    D["site_effect_gene_fn"] = D.site_effect_gene.fillna("").map(lab)
    D["site_symbol"] = D.site_gene.map(lambda v: ",".join(nm.get(x, "") for x in str(v).split(",") if x))
    # ---- host gene: the gene a region call is actually ABOUT ------------------------------
    # `nearest_gene` is the nearest GFF `gene` feature and nothing more. screen_sig_blocks.
    # load_gff keeps only typ == "gene", so a transposable_element_gene or a pseudogene can
    # never appear there -- which makes `nearest_gene` the wrong partner for a region/tier
    # call. Pairing them reads as "TE gene of AT1G38630" when the TE gene the insertion sits
    # in is AT1G38340 and AT1G38630 is 78.7 kb away. Audited over the 193 cargo insertion
    # loci: of the 110 whose call claims a host, 36 named a different gene that way -- all 18
    # TE-gene and all 3 pseudogene calls (wrong by construction) plus 15 of 57 promoters.
    #
    # `host_gene` is that gene. Body overlap wins over promoter adjacency, because one locus
    # (Chr3_11718952) is both: inside TE gene AT3G29798 and in AT3G29800's promoter.
    # An EMPTY host_gene is meaningful -- the call claims no host (TE region / intergenic /
    # gene desert) and `nearest_gene` there is a neighbour, to be reported as one.
    spans = {}
    for line in open(lib.TAIR10_GENES_TE):
        if line.startswith("#"):
            continue
        f = line.split("\t")
        if len(f) > 8 and f[2] in ("gene", "transposable_element_gene", "pseudogene"):
            spans[f[8].split("ID=")[1].split(";")[0]] = (f[0], int(f[3]), int(f[4]))

    def host_of(r):
        for v, basis in ((r.site_gene, "body"), (r.site_effect_gene, "te_pseudogene_body"),
                         (r.gene, "promoter")):
            v = str(v).split(",")[0]
            if v:
                return v, basis
        return "", "none"
    hg = [host_of(r) for r in D.itertuples()]
    D["host_gene"] = [g for g, _ in hg]
    D["host_gene_basis"] = [b for _, b in hg]

    def host_dist(ch, pos, rl, g):
        t = spans.get(str(g))
        if not t or t[0] != ch:
            return np.nan
        vs, ve = int(pos), int(pos) + int(rl) - 1
        return float(max(t[1] - ve, vs - t[2], 0))
    D["host_dist_bp"] = [host_dist(c, p, rl, g) for c, p, rl, g in
                         zip(D.chrom, D.pos, D.ref_len, D.host_gene)]
    D["host_gene_fn"] = D.host_gene.map(lab)

    D["identity"] = [identity(r) for r in D.itertuples()]
    D["consequence"] = [consequence(r) for r in D.itertuples()]
    D["caveats"] = [caveats(r) for r in D.itertuples()]
    D.to_csv(f"{OUT}/sv_hit_dossier.csv", index=False)
    print(f"wrote {OUT}/sv_hit_dossier.csv ({len(D)} loci), sv_hit_dossier_records.csv, sv_hit_dossier_genes.csv")
    print(D.content_class.value_counts().to_string())
    print(D.site_feature.replace("", "(intergenic)").value_counts().to_string())
    print(f"loci whose transcripts disagree on the effect: {int(D.isoforms_disagree.astype(str).eq('True').sum())}")


def _best_trash_family(g) -> str:
    fr = pd.to_numeric(g.c_trash_frac, errors="coerce")
    if fr.notna().any() and fr.max() > 0:
        return str(g.loc[fr.idxmax(), "c_trash_family"] or "?")
    return ""


def toint(x, default=0):
    v = pd.to_numeric(x, errors="coerce")
    return default if pd.isna(v) else int(v)


def f0(x, d=0):
    try:
        return f"{float(x):.{d}f}"
    except (TypeError, ValueError):
        return "?"


def te_phrase(r) -> str:
    """The TE classification of the allele (graffite/sv_repeat_class_records.csv), locus medians."""
    if not r.top_family:
        return ""
    div = "" if pd.isna(r.top_div) else f", {f0(r.top_div, 1)}% diverged from the consensus"
    return (f"{r.top_family} ({r.top_superfamily or '?'}), {100*r.span_te:.0f}% of the allele "
            f"masked as TE{div}")


def identity(r) -> str:
    """What the inserted sequence is: the event's content class (sv_event_gcargo.csv) in words,
    then the descriptive evidence that holds whatever the class."""
    size = f"{int(r.size):,} bp"
    u = r.content_class
    te = te_phrase(r)
    genes = r.copied_gene_fn or r.asm_lo_genes or "a Col-0 gene"
    rel = f", {r.asm_lo_relation}" if r.asm_lo_relation else ""
    if u == "TE":
        s = f"{size} TE: {te}"
    elif u == "partial TE":
        s = f"{size} partly TE: {te}"
    elif u in ("known gene + TE", "known gene, no TE"):
        s = f"{size} carries {genes} in the carrier assembly{rel}"
        if u.endswith("+ TE") and te:
            s += f"; with TE sequence: {te}"
    elif u in ("unannotated gene + TE", "unannotated gene, no TE"):
        orph = f" ({r.orphan_any})" if r.orphan_any else ""
        s = f"{size} carries a carrier-only Helixer gene model{orph} whose protein matches a non-TE Col-0 gene"
        if u.endswith("+ TE") and te:
            s += f"; with TE sequence: {te}"
    elif u == "simple repeat":
        s = f"{size} simple repeat / low complexity ({100*r.span_simple:.0f}% of the allele)"
    elif u == "nothing identified":
        s = f"{size} no repeat or gene identified (dust {100*r.dust_frac:.0f}%, GC {100*r.gc:.0f}%)"
    else:
        s = f"{size} not classified (record outside the SV event map)"
    if u and str(r.gene_called).lower() != "true" and "gene" not in u:
        s += "; not placed in a carrier assembly, so gene content unknown"
    # descriptive evidence, never a class
    if r.max_flank_adj >= 0.5:
        s += (f"; an extra copy of the sequence next to it ({100*r.max_flank_adj:.0f}% covered, "
              f"{f0(r.flank_best_id)}% id)")
    if r.max_trash >= 0.2:
        s += f"; TRASH {r.trash_family_best or '?'} array, {100*r.max_trash:.0f}% of the insertion"
    if r.max_organellar >= 0.2:
        s += f"; in a carrier {r.c_repeat_type or r.repeat} region ({100*r.max_organellar:.0f}% of it)"
    if "gene" not in u and max(r.max_helixer_cds, r.max_liftoff_cds) >= 0.5:
        s += f"; {100*max(r.max_helixer_cds, r.max_liftoff_cds):.0f}% of it is CDS of a carrier gene model"
    return s


def consequence(r) -> str:
    g = r.site_effect_gene_fn or r.site_gene_fn or ""
    if r.site_gene_type in ("TE_gene", "pseudogene"):
        g = f"{g} ({r.site_gene_type})"
    f = str(r.site_feature)
    iso = ""
    if int(float(r.n_isoforms or 0)) > 1:
        iso = (f" [most severe of {int(float(r.n_isoforms))} transcripts; they differ]"
               if str(r.isoforms_disagree) == "True" else f" [all {int(float(r.n_isoforms))} transcripts agree]")
    if f in ("CDS:span", "CDS:whole-CDS-deleted", "exon-intron span"):
        more = f" (and {toint(r.n_genes_hit) - 1} more gene(s))" if toint(r.n_genes_hit) > 1 else ""
        return f"{g}{more} ({r.site_tx}): {r.protein_effect}{iso}"
    if f.startswith("CDS"):
        return f"CDS of {g} ({r.site_tx}) at codon {r.protein_pos}: {r.protein_effect}{iso}"
    if f in ("5'UTR", "3'UTR", "exon(non-coding)"):
        return f"{f} of {g} ({r.site_tx}){iso}"
    if "intron" in f or f == "splice-region":
        sp = " -- splice region" if f.startswith("splice") else ""
        return f"{r.protein_effect} of {g} ({r.site_tx}){sp}{iso}"
    if f:
        return f"inside {g} ({r.site_gene_type}, {f}){iso}"
    d = f0(r.dist_to_gene)
    where = {"3_promoter": "promoter/upstream", "6_TE": "TE region", "7_proximal_intergenic": "intergenic",
             "8_gene_desert": "gene desert"}.get(r.tier, f"no transcript overlap (site tier {r.tier or 'none'})")
    return f"{where}; nearest gene {r.nearest_gene_fn} at {d} bp"


def caveats(r) -> str:
    f = []
    if int(r.n_content) > 1:
        f.append(f"records disagree on content class ({r.content_all})")
    if toint(r.n_events) > 1:
        f.append(f"split records fall in {toint(r.n_events)} SV events (class = majority)")
    if float(r.lifted_frac) < 1:
        f.append(f"lifted {100*float(r.lifted_frac):.0f}% of records")
    if r.orphan_any and r.c_helixer_frac >= 0.2:
        f.append("orphan Helixer model" + (" (but a TAIR10 TE gene)" if r.site_gene_type == "TE_gene" else ""))
    edge = [t for t in ("helixer", "liftoff", "trash") if str(getattr(r, t + "_hit")) == "True"
            and float(pd.to_numeric(getattr(r, f"c_{t}_frac"), errors="coerce") or 0) < 0.2]
    if edge:
        f.append("any-overlap flag is edge-only (<20% of the insertion): " + ",".join(edge))
    if r.truncating_records:
        a, b = r.truncating_records.split("/")
        if a not in ("0", b):
            f.append(f"truncating in {r.truncating_records} records")
    if str(r.carrier_evidence) != "True":
        f.append("no trusted lift-back: carrier CDS / TRASH / organellar evidence not measured")
    if toint(r.ref_len) >= 50:
        f.append(f"replacement allele: ALT replaces {toint(r.ref_len):,} bp of Col-0")
    if toint(r.n_called) and toint(r.n_called) < 116:
        f.append(f"genotyped in only {toint(r.n_called)} of 231 panel genomes")
    if r.cen_dist <= 2.5:
        f.append("pericentromeric")
    return "; ".join(f)


if __name__ == "__main__":
    main()
