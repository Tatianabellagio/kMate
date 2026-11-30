#!/usr/bin/env python
"""Classic site-frequency-spectrum data: synonymous coding SNPs (the putatively neutral reference), nonsynonymous
coding SNPs (the known-selected comparator), the stricter 4-fold / 0-fold degenerate versions, SNPs by genomic context,
short indels and SV events.

SYNONYMOUS / NONSYNONYMOUS (the default neutral reference / selected comparator): every SNP in CDS is
called from the reference codon and the codon carrying the ALT base (standard code, representative
`.1` model) -- the SnpEff-style annotation. 4-fold / 0-fold classes are kept as the stricter version.

DEGENERACY. The project's coding-site annotation (`_coding_sites.py`, the same one piN/piS uses): TAIR10 reference
and the CDS of the representative gene model (`.1`) of every protein-coding gene except the TE-derived ones; for every
codon position the number of the three alternative bases that leave the amino acid unchanged: 3 -> 4-fold, 0 -> 0-fold.
A base in the CDS of two genes is left out.

FREQUENCIES. Panel presence/absence in 231 inbred founders (haploid sample). Per variant: carriers c (of the non-Col-0
allele) among k called founders; kept if k >= 90% of 231 and 1 <= c <= k-1 (singletons INCLUDED -- this is a
spectrum; the paper's spectra, Fig. 2A in `burden/figures.ipynb` and `sfs_per_region` in `sv_main_fig1.ipynb`, keep
minor-allele count min(c, k - c) >= 2). SNPs and indels per record, located by the one location rule (`lib.location_index`);
SVs per Truvari event, with the catalogue's counts and `context` (sv_event_catalog.csv, never re-derived).
Missing data: every variant is projected to a common sample of M = 200 by hypergeometric sampling
(the standard down-projection), giving the expected SFS xi_j, j = 1..M-1, per class.

Env: kmate. Writes results/sv_adaptive/classic_sfs.npz:
  {class}_c, {class}_k  per-variant carriers and called;  {class}_sfs  projected unfolded SFS (M = 200)
"""
import os, sys
import numpy as np, pandas as pd
import scipy.sparse as sp
from scipy.stats import hypergeom
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import lib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _coding_sites as CS
INS_CDS_GROUPS = {"TE": "TE", "partialTE": "partial TE", "gene": "carries a gene", "simple": "simple repeat",
                  "nothing": "nothing identified"}                  # spectrum tag -> cls5 group

OUT = lib.SV_ADAPTIVE           # the panel version's SV layer (KMATE_PANEL; arch3: results/sv_adaptive)
CALL_MIN = float(os.environ.get("SV_CALL_MIN", 0.9))   # founder call-rate floor; != 0.9 -> outputs tagged _cr{pct}
CRTAG = "" if CALL_MIN == 0.9 else f"_cr{int(round(CALL_MIN * 100))}"
SV_BP = 50
M = min(200, int(np.floor(CALL_MIN * 231 / 10) * 10))   # projection size: must not exceed the smallest k kept (0.9 -> 200, 0.7 -> 160)

def project(c, k):
    """expected unfolded SFS in a sample of M, from per-variant carriers c of k called."""
    sfs = np.zeros(M + 1)
    u, cnt = np.unique(np.c_[c, k], axis=0, return_counts=True)
    j = np.arange(M + 1)
    for (ci, ki), n in zip(u, cnt):
        sfs += n * hypergeom.pmf(j, ki, ci, M)
    return sfs[1:M]                                                   # segregating in the subsample


def main():
    _, B, _, _ = CS.coding_bases(CS.cds_models(te_genes=False))       # the one coding-site annotation
    IV = lib.location_layers(); N = 231
    acc = {}
    def add(name, c, k):
        a = acc.setdefault(name, [[], []]); a[0].append(c); a[1].append(k)
    for C in lib.CHROMS:
        base = lib.var_pa_prefix(C)
        meta = np.load(f"{base}.meta.npz", allow_pickle=True)
        pos = meta["pos"].astype(np.int64); rl = meta["ref_len"].astype(np.int64); al = meta["alt_len"].astype(np.int64)
        vp = sp.load_npz(f"{base}.var_pa.npz").tocsc(); vc = sp.load_npz(f"{base}.var_called.npz").tocsc()
        c = np.asarray((vp > 0).sum(0)).ravel(); k = np.asarray((vc > 0).sum(0)).ravel()
        ok = (k >= CALL_MIN * N) & (c >= 1) & (c <= k - 1)
        ctx = lib.location_index(np.full(pos.size, C, dtype=object), pos, rl, al, meta["ref"], meta["alt"], IV=IV)   # the one location rule
        snp = (rl == 1) & (al == 1) & ok
        ii, _, syn, same = CS.coding_snps(C, meta, B); m = ok[ii]; ii, syn, same = ii[m], syn[m], same[m]
        add("snp_4fold", c[ii[same == 3]], k[ii[same == 3]]); add("snp_0fold", c[ii[same == 0]], k[ii[same == 0]])
        add("snp_syn", c[ii[syn]], k[ii[syn]]); add("snp_nonsyn", c[ii[~syn]], k[ii[~syn]])
        for i, x in enumerate(lib.LOCATIONS):
            add(f"snp_{x}", c[snp & (ctx == i)], k[snp & (ctx == i)])
        ind = (np.abs(al - rl) >= 1) & (np.abs(al - rl) <= SV_BP) & ~((rl == 1) & (al == 1)) & ok
        for i, x in enumerate(lib.LOCATIONS):
            add(f"indel_{x}", c[ind & (ctx == i)], k[ind & (ctx == i)])
        print(f"[{C}] SNPs {int(snp.sum()):,} (4-fold {int((same == 3).sum()):,}, 0-fold {int((same == 0).sum()):,}; "
              f"synonymous {int(syn.sum()):,}, nonsynonymous {int((~syn).sum()):,})", flush=True)
    E = pd.read_csv(f"{OUT}/sv_event_catalog.csv")
    E = E[(E.n_called >= CALL_MIN * N) & (E.n_carriers >= 1) & (E.n_carriers <= E.n_called - 1)]
    for kind in ("ins", "del"):
        for x in lib.LOCATIONS:
            d = E[(E.kind == kind) & (E.context == x)]; add(f"{kind}_{x}", d.n_carriers.to_numpy(), d.n_called.to_numpy())
    # CDS insertions by what they carry: the 5 groups of sv_event_gcargo.csv (cls5; _sv_gcargo_classes.py)
    E = E.merge(pd.read_csv(f"{OUT}/sv_event_gcargo.csv", usecols=["key", "cls5"]), on="key", how="left")
    assert E.cls5.notna().all(), "events without a class in sv_event_gcargo.csv"
    for tag, cls in INS_CDS_GROUPS.items():
        d = E[(E.kind == "ins") & (E.context == "CDS") & (E.cls5 == cls)]
        add(f"insCDS_{tag}", d.n_carriers.to_numpy(), d.n_called.to_numpy())
    S = {}
    for name, (cc, kk) in acc.items():
        c = np.concatenate(cc).astype(np.int64); k = np.concatenate(kk).astype(np.int64)
        S[f"{name}_c"] = c.astype(np.int16); S[f"{name}_k"] = k.astype(np.int16); S[f"{name}_sfs"] = project(c, k)
        print(f"  {name:<22} n = {c.size:>9,}", flush=True)
    np.savez_compressed(f"{OUT}/classic_sfs{CRTAG}.npz", M=M, **S)
    print(f"[wrote] {OUT}/classic_sfs{CRTAG}.npz (M = {M}, call rate >= {CALL_MIN})")


if __name__ == "__main__":
    main()
