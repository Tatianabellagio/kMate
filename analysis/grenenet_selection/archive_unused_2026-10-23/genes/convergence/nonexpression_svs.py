#!/usr/bin/env python
"""GEA-significant SVs whose effect would NOT show as expression of a reference gene -- the blind spot of an evidence
ranking that leans on expression / eQTL / TF-site layers. Three questions, each hit set against every SV event the GEA
tested (results/gea_hit_landscape.csv.gz: tile_cr50 units, MAF >= 0.05, founder call rate >= 0.50, SVs as Truvari
events; hit = raw LFMM Bonferroni on any of the 22 axes, no inflation correction):

  1  WHOLE-GENE DELETIONS   deletion events whose representative REF span [pos, pos + ref_len - 1] contains an entire
                            TAIR10 protein-coding gene (TE-derived genes excluded, tair10_te_derived_genes.csv).
  2  GENE-CARRYING INSERTIONS  insertion events whose inserted sequence carries a gene: content gene / geneTE in
                            sv_event_gcargo.csv (the project's one content classification), with the carried genes from
                            the assembly placement (asm_genes/insertion_asm_genes_Chr*.csv: lo_whole_genes = whole TAIR10
                            genes lifted onto the insertion, he_novel = Helixer genes with no TAIR10 counterpart).
  3  TE FAMILIES            per RepeatMasker / GraffiTE top family (sv_repeat_class_events.csv; events with TE content,
                            content TE or partialTE): observed hits against the number expected from the hit rate of
                            SV events of the same kind x MAF decile x size quintile, with a permutation p (hit labels
                            shuffled within those strata, 5,000 draws). The same at superfamily level. GEA power rises
                            with MAF and TE insertions are mostly rare, so a raw hit-rate comparison would mislead.

Key: GEA unit -> event key "{chrom}|{rec0}" (nonsnp_event_units.npz), the key of sv_event_catalog / gcargo / GraffiTE.
Gene names: TAIR GAF symbol / name (annotator cache). Each hit carries its GEA axes (hit_axes) and MAF.
Writes results/nonexpression_svs/{whole_gene_deletions, gene_insertions, te_family_enrichment,
te_superfamily_enrichment, hits_annotated}.csv. env: basic. Compute node, a few minutes.
"""
import glob, gzip, os, re
import numpy as np, pandas as pd
from scipy.stats import fisher_exact

HERE = os.path.dirname(os.path.abspath(__file__))
GEA = os.path.abspath(os.path.join(HERE, "..", ".."))
G = f"{GEA}/r1_sv_negative_selection/results/sv_adaptive"
OUT = f"{HERE}/results/nonexpression_svs"
GFF = "/global/scratch/users/tbellg/gea_grene-net/key_files/TAIR10_GFF3_genes.gff"
GAF = f"{GEA}/r2_gea_nonsnp/phase1_replication/results/cache/tair.gaf.gz"
NPERM = 5000


def gene_names():
    sym, nm = {}, {}
    with gzip.open(GAF, "rt") as f:
        for line in f:
            if line.startswith("!"): continue
            c = line.split("\t")
            for x in [c[2]] + c[10].split("|"):
                x = x.upper()
                if re.fullmatch(r"AT[1-5]G\d{5}", x): sym.setdefault(x, c[2]); nm.setdefault(x, c[9])
    return sym, nm


def perm_matrix(df, rng):
    """NPERM x events: hit labels shuffled within kind x MAF x size strata, drawn once and reused by every test"""
    hit = df.hit.to_numpy(); st = df.stratum.to_numpy(); P = np.empty((NPERM, len(hit)), dtype=bool)
    groups = [np.where(st == s)[0] for s in np.unique(st)]
    for k in range(NPERM):
        for g in groups: P[k, g] = rng.permutation(hit[g])
    return P


def strata_test(df, mask, P):
    """observed hits among `mask`, expected from stratum hit rates, permutation p from P"""
    m = np.asarray(mask); obs = int(df.hit.to_numpy()[m].sum())
    exp = float(df.groupby("stratum").hit.transform("mean").to_numpy()[m].sum())
    return obs, exp, (int((P[:, m].sum(1) >= obs).sum()) + 1) / (NPERM + 1)


def main():
    os.makedirs(OUT, exist_ok=True); rng = np.random.default_rng(1)
    U = np.load(f"{G}/nonsnp_event_units.npz", allow_pickle=True)
    L = pd.read_csv(f"{HERE}/results/gea_hit_landscape.csv.gz", low_memory=False)
    S = L[L.is_sv.astype(bool)].copy(); S["hit"] = S.hit.astype(bool)
    S["key"] = [f"{U['chrom'][u]}|{U['rec0'][u]}" for u in S.unit]
    C = pd.read_csv(f"{G}/sv_event_gcargo.csv", usecols=["key", "content", "cls", "span_te"])
    E = pd.read_csv(f"{G}/graffite/sv_repeat_class_events.csv", usecols=["rep_key", "top_family", "top_superfamily", "cargo"]) \
          .rename(columns={"rep_key": "key"}).drop_duplicates("key")
    S = S.merge(C, on="key", how="left").merge(E, on="key", how="left")
    S["maf_bin"] = pd.qcut(S.MAF, 10, labels=False, duplicates="drop")
    S["size_bin"] = pd.qcut(np.log10(S["size"].abs().clip(lower=51)), 5, labels=False, duplicates="drop")
    S["stratum"] = S.kind.astype(str) + "_" + S.maf_bin.astype(str) + "_" + S.size_bin.astype(str)
    S = S.reset_index(drop=True); P = perm_matrix(S, rng)
    sym, nm = gene_names()
    print(f"SV events tested {len(S):,}; GEA hits {S.hit.sum()} ({100 * S.hit.mean():.2f}%); "
          f"joined to content {S.content.notna().mean():.1%}, to TE table {S.top_family.notna().mean():.1%} of events with any repeat")

    # ---- 1 whole-gene deletions ----
    g = pd.read_csv(GFF, sep="\t", header=None, comment="#", usecols=[0, 2, 3, 4, 8], names=["chrom", "feat", "start", "end", "attr"])
    g = g[(g.feat == "gene") & g.attr.str.contains("protein_coding")].copy(); g["gene"] = g.attr.str.extract(r"ID=([^;]+)")
    ted = set(pd.read_csv(f"{G}/tair10_te_derived_genes.csv").query("te_derived").gene)
    g = g[~g.gene.isin(ted)]
    D = S[S.kind == "deletion"].copy(); D["end"] = D.pos + D.ref_len - 1
    whole = {}
    for ch, gg in g.groupby("chrom"):
        st, en, nmg = gg.start.to_numpy(), gg.end.to_numpy(), gg.gene.to_numpy()
        for r in D[D.chrom == ch].itertuples():
            w = nmg[(st >= r.pos) & (en <= r.end)]
            if len(w): whole[r.unit] = list(w)
    D["whole_genes"] = D.unit.map(lambda u: ";".join(whole.get(u, [])))
    D["n_whole_genes"] = D.unit.map(lambda u: len(whole.get(u, [])))
    wg = D.n_whole_genes > 0
    o, e, p = strata_test(S, S.unit.isin(D.unit[wg]), P)
    ft = fisher_exact([[int((wg & D.hit).sum()), int((wg & ~D.hit).sum())], [int((~wg & D.hit).sum()), int((~wg & ~D.hit).sum())]])
    print(f"\n1 WHOLE-GENE DELETIONS: {wg.sum()} of {len(D):,} tested deletion events remove >= 1 whole gene; hits {int((wg & D.hit).sum())} "
          f"of {int(D.hit.sum())} hit deletions; vs other deletions OR {ft[0]:.2f}, Fisher p {ft[1]:.2g}; "
          f"MAF x size-stratified: observed {o}, expected {e:.1f}, permutation p {p:.3g}")
    WD = D[wg & D.hit].copy()
    WD["names"] = WD.whole_genes.map(lambda s: "; ".join(f"{x} {sym.get(x, '')} ({nm.get(x, '')[:40]})" for x in s.split(";")))
    WD = WD.sort_values("min_p")
    WD[["unit", "key", "chrom", "pos", "ref_len", "MAF", "n_called", "hit_axes", "min_p", "n_whole_genes", "whole_genes", "names",
        "content", "top_family"]].to_csv(f"{OUT}/whole_gene_deletions.csv", index=False)
    for r in WD.itertuples():
        print(f"  {r.chrom}:{r.pos:<10} {r.ref_len - 1:>6} bp  MAF {r.MAF:.2f}  axes {r.hit_axes}  | {r.names[:150]}")

    # ---- 2 gene-carrying insertions ----
    I = S[S.kind == "insertion"].copy(); gi = I.content.isin(["gene", "geneTE"])
    o, e, p = strata_test(S, S.unit.isin(I.unit[gi]), P)
    ft = fisher_exact([[int((gi & I.hit).sum()), int((gi & ~I.hit).sum())], [int((~gi & I.hit).sum()), int((~gi & ~I.hit).sum())]])
    print(f"\n2 GENE-CARRYING INSERTIONS: {gi.sum()} of {len(I):,} tested insertion events carry a gene (gene / geneTE); hits "
          f"{int((gi & I.hit).sum())} of {int(I.hit.sum())}; OR {ft[0]:.2f}, Fisher p {ft[1]:.2g}; stratified: observed {o}, "
          f"expected {e:.1f}, permutation p {p:.3g}")
    AG = pd.concat([pd.read_csv(f, dtype={"asm": str}, usecols=lambda c: c in {"key", "lo_whole_genes", "n_lo_whole", "lo_relation",
                    "lo_ref_protein", "he_novel", "n_he_novel", "n_asm_carriers", "mapped"}) for f in glob.glob(f"{G}/asm_genes/insertion_asm_genes_Chr*.csv")])
    GI = I[gi & I.hit].merge(AG.drop_duplicates("key"), on="key", how="left")
    def carried(r):
        out = []
        for x in str(r.lo_whole_genes).split(";") if pd.notna(r.lo_whole_genes) and str(r.lo_whole_genes) else []:
            x = x.strip().split(".")[0].upper()
            if x: out.append(f"{x} {sym.get(x, '')} ({nm.get(x, '')[:35]})")
        return "; ".join(out)
    GI["carried_tair10"] = GI.apply(carried, axis=1)
    GI = GI.sort_values("min_p")
    GI[["unit", "key", "chrom", "pos", "size", "MAF", "n_called", "hit_axes", "min_p", "content", "top_family", "nearest_tss_gene",
        "tier_1kb", "n_lo_whole", "carried_tair10", "lo_relation", "n_he_novel", "he_novel", "mapped"]].to_csv(f"{OUT}/gene_insertions.csv", index=False)
    for r in GI.itertuples():
        print(f"  {r.chrom}:{r.pos:<10} {int(r.size):>6} bp  MAF {r.MAF:.2f}  axes {r.hit_axes}  {r.content:7s} lands {r.tier_1kb} "
              f"({r.nearest_tss_gene}) | carries: {r.carried_tair10[:110] or '-'}  novel {r.n_he_novel if pd.notna(r.n_he_novel) else '-'}")

    # ---- 3 TE families ----
    T = S[S.content.isin(["TE", "partialTE"]) & S.top_family.notna()]
    rows = []
    for lvl, col in (("family", "top_family"), ("superfamily", "top_superfamily")):
        R = []
        for fam, sub in T.groupby(col):
            if sub.hit.sum() < 2 and len(sub) < 20: continue
            o, e, p = strata_test(S, S.unit.isin(sub.unit), P)
            R.append(dict(level=lvl, name=fam, superfamily=sub.top_superfamily.iloc[0], n_events=len(sub),
                          n_ins=int((sub.kind == "insertion").sum()), hits=o, expected=round(e, 2),
                          ratio=round(o / e, 2) if e > 0 else np.nan, p_perm=p))
        R = pd.DataFrame(R).sort_values("p_perm")
        m = len(R); R["q_bh"] = (R.p_perm * m / np.arange(1, m + 1)).iloc[::-1].cummin().iloc[::-1].clip(upper=1)
        R.to_csv(f"{OUT}/te_{lvl}_enrichment.csv", index=False); rows.append(R)
        print(f"\n3 TE {lvl.upper()} (events with TE content: {len(T):,}, hits {int(T.hit.sum())}); top by permutation p:")
        print(R.head(15).to_string(index=False))
    on = rows[0][rows[0].name.str.contains("COPIA78|ONSEN", case=False, regex=True)]
    print("\nONSEN (ATCOPIA78, heat-activated):", on.to_string(index=False) if len(on) else "no events with that top family in the tested set")

    S.loc[S.hit, ["unit", "key", "chrom", "pos", "kind", "size", "MAF", "n_called", "hit_axes", "min_p", "tier_1kb", "nearest_tss_gene",
                  "content", "top_family", "top_superfamily"]].merge(D[["unit", "whole_genes"]], on="unit", how="left") \
        .to_csv(f"{OUT}/hits_annotated.csv", index=False)


if __name__ == "__main__":
    main()
