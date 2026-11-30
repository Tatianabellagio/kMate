#!/usr/bin/env python
"""Genomic context for every variant in `sv_purging_classify_variants{TAG}.csv`.

One class per variant and the gene it names, by the project's location rule (`lib.locate`): CDS > UTR > intron > TE >
promoter (<= 1 kb upstream, strand-aware) > intergenic, first match wins; an SV (|ALT - REF| > 50) is located by its
two flanking bases (`lib.flanks`), a short indel by its REF span; gene models without the TE-derived "protein-coding"
genes. gene = the gene whose body holds the variant, else the gene whose promoter window holds it.

Env: basic. Writes results/sv_adaptive/sv_purging_annotated{TAG}.csv.
"""
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import lib

OUT = lib.SV_ADAPTIVE           # the panel version's SV layer (KMATE_PANEL; arch3: results/sv_adaptive)
TAG = os.environ.get("SV_TAG", "")
merged, hit = lib.merged_intervals, lib.hit_intervals         # older callers import these from here


def alleles(afrow):
    """REF / ALT strings of af_store non-SNP rows (the panel's non-SNP records, in panel order per chromosome)."""
    idx = np.load(f"{lib.AF_STORE}/index_nonsnp.npz"); ch = idx["chrom"].astype(str)
    ref = np.empty(len(afrow), dtype=object); alt = np.empty(len(afrow), dtype=object)
    for c in lib.CHROMS:
        m = np.flatnonzero(ch[afrow] == c)
        if not m.size: continue
        meta = np.load(f"{lib.var_pa_prefix(c)}.meta.npz", allow_pickle=True)
        rl, al = meta["ref_len"].astype(np.int64), meta["alt_len"].astype(np.int64)
        panel = np.flatnonzero(~((rl == 1) & (al == 1)))
        off = int(np.flatnonzero(ch == c)[0]); assert panel.size == int((ch == c).sum())
        col = panel[afrow[m] - off]
        assert (meta["pos"][col] == idx["pos"][afrow[m]]).all() and (rl[col] == idx["ref_len"][afrow[m]]).all()
        ref[m], alt[m] = meta["ref"][col], meta["alt"][col]
    return ref, alt


def main():
    V = pd.read_csv(f"{OUT}/sv_purging_classify_variants{TAG}.csv")
    idx = np.load(f"{lib.AF_STORE}/index_nonsnp.npz")
    afrow = V.afrow.to_numpy()
    V["ref_len"] = idx["ref_len"].astype(np.int64)[afrow]
    V["alt_len"] = idx["alt_len"].astype(np.int64)[afrow]
    ref, alt = alleles(afrow)
    L = lib.locate(V.chrom, V.pos, V.ref_len, V.alt_len, ref, alt)
    V["context"], V["gene"] = L.location.to_numpy(), L.gene.to_numpy()
    V.to_csv(f"{OUT}/sv_purging_annotated{TAG}.csv", index=False)
    print(pd.crosstab([V.cls, V.origin], V.context).loc[["insertion", "deletion", "indel"]]
          [["CDS", "UTR", "intron", "TE", "promoter", "intergenic"]].to_string())
    print(f"\n[wrote] {OUT}/sv_purging_annotated{TAG}.csv")


if __name__ == "__main__":
    main()
