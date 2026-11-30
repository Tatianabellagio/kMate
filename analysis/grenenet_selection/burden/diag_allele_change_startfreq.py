#!/usr/bin/env python
"""Diagnostic (not a paper output): what drives Fig. 3B's ~-20% excess of TE-content coding SV minor alleles in the
warm gardens? Question from the PI (2026-11-10): is it carried by alleles at high starting frequency, and does it depend
on the reference / alternative designation?

Reuses allele_change.load / bin_matching / excess unchanged (the one copy of the computation). For TE · CDS:
  1. the class as reported (must reproduce allele_change.csv), then subsets of its alleles, each keeping the bins and
     matched SNPs it has in the full class: starting-frequency (p0) terciles, minor allele = non-reference vs reference,
     insertion vs deletion, and kind x orientation;
  2. per-allele view at generation 3 in the two warmest groups: each allele's relative excess and its absolute excess
     (p - p0) - p0 * rel_SNP, in percentage points, averaged over plot pools -> gardens -> the two groups; how the class
     mean splits over p0 strata and how concentrated it is in a few alleles.
Prints only. Env: basic. Compute node. Usage: python burden/diag_allele_change_startfreq.py [class]
"""
import os, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(HERE))
import lib
import allele_change as ac

WARM = (4, 5)


def subset_estimate(X, m, keep, group, G, s):
    """class estimate restricted to the alleles s (bool over the class's alleles), same bins and SNPs as the full class"""
    k2 = keep & s
    traj, _, _ = ac.excess(X, m, k2, group[s[keep]], G)
    lo, hi = np.nanpercentile(traj[1:, :, -1], [2.5, 97.5], axis=0)
    return int(k2.sum()), traj[0, :, -1], lo, hi


def per_allele(X, m, keep, group, G, g=3):
    """per allele, generation g: relative and absolute excess averaged over pools -> gardens -> gardens of the WARM groups"""
    idx = np.flatnonzero(m)[keep]
    snps = np.unique(G.indices); G = G[:, snps].tocsr(); sp0 = X.sp0[snps]
    P, site = X.pools[g]; P = P[:, idx]
    S = X.snp_pools[g][:, snps].astype(np.float64); sok = np.isfinite(S)
    rel = ((G @ np.where(sok, S - sp0, 0).T).T / (G @ (sok * sp0).T).T)[:, group]
    ok = np.isfinite(P) & np.isfinite(rel); p0 = X.p0[idx]
    erel = np.where(ok, (P - p0) / p0 - rel, np.nan)
    eabs = np.where(ok, (P - p0) - p0 * rel, np.nan)
    raw = np.where(ok, P - p0, np.nan)
    warm = np.array([X.group_of[s] in WARM for s in site])
    out = {}
    for name, E in (("rel", erel), ("abs", eabs), ("raw_abs", raw)):
        gm = pd.DataFrame(E[warm]).groupby(site[warm]).mean()     # gardens x alleles
        out[name] = gm.mean(0).to_numpy()
    return pd.DataFrame(dict(idx=idx, p0=p0, **out))


def main(name="TE · CDS"):
    X = ac.load()
    m = ac.class_mask(X, name); keep, group, G = ac.bin_matching(X, m)
    C = X.D[m].reset_index(drop=True)
    print(f"{name}: {m.sum()} alleles, {keep.sum()} in bins with SNPs; temperature groups: {dict(X.temp)}\n")

    print("== who the alleles are ==")
    print("p0 (pool starting freq of the minor allele):", C.p0.describe(percentiles=[.1, .25, .5, .75, .9]).round(3).to_dict())
    print("minor allele = non-reference:", C.minor_nonref.value_counts().to_dict())
    print(pd.crosstab(C.kind, C.minor_nonref, margins=True).rename(columns={True: "minor=ALT", False: "minor=REF"}), "\n")

    # reproduce
    full = pd.read_csv(f"{lib.BURDEN_RESULTS}/allele_change.csv")
    full = full[(full.cls == name) & (full.generation == 3)].set_index("group").estimate
    n, est, lo, hi = subset_estimate(X, m, keep, group, G, np.ones(m.sum(), bool)); est_all = est
    assert np.allclose(est, full.sort_index().to_numpy(), atol=1e-9), (est, full)
    print("reproduces allele_change.csv generation 3:", " ".join(f"{100 * e:+.1f}" for e in est), "\n")

    print("== generation-3 excess (%) by subset, six garden-temperature groups (cold -> warm), 95% CI for the two warmest ==")
    terc = pd.qcut(C.p0, 3, labels=["p0 low", "p0 mid", "p0 high"])
    subsets = {"all": np.ones(len(C), bool)}
    for t in terc.cat.categories:
        subsets[f"{t} ({C.p0[terc == t].min():.3f}-{C.p0[terc == t].max():.3f})"] = (terc == t).to_numpy()
    subsets["p0 >= 0.10"] = (C.p0 >= 0.10).to_numpy(); subsets["p0 >= 0.20"] = (C.p0 >= 0.20).to_numpy()
    subsets["p0 < 0.10"] = (C.p0 < 0.10).to_numpy()
    subsets["minor = ALT"] = C.minor_nonref.to_numpy(bool); subsets["minor = REF"] = ~C.minor_nonref.to_numpy(bool)
    for k in ("ins", "del"):
        subsets[k] = (C.kind == k).to_numpy()
        for o, lab in ((True, "ALT"), (False, "REF")):
            subsets[f"{k}, minor = {lab}"] = ((C.kind == k) & (C.minor_nonref == o)).to_numpy()
    for lab, s in subsets.items():
        if (keep & s).sum() < 5: print(f"  {lab:28s} n={int((keep & s).sum())} (too few)"); continue
        n, est, lo, hi = subset_estimate(X, m, keep, group, G, s)
        print(f"  {lab:28s} n={n:4d}  " + " ".join(f"{100 * e:+6.1f}" for e in est)
              + "   warm CIs: " + "  ".join(f"[{100 * lo[q]:+.1f},{100 * hi[q]:+.1f}]" for q in WARM))

    print("\n== per allele, generation 3, two warmest groups ==")
    A = per_allele(X, m, keep, group, G)
    print(f"mean relative excess {100 * A.rel.mean():+.1f}% (class estimate averages the two groups' "
          f"{100 * est_all[4]:+.1f} / {100 * est_all[5]:+.1f}; not identical: pool-level vs allele-level averaging)")
    print(f"mean absolute excess {100 * A['abs'].mean():+.3f} pp; mean raw p - p0 {100 * A.raw_abs.mean():+.3f} pp; "
          f"mean p0 {100 * A.p0.mean():.2f}%")
    print(f"aggregate relative (sum abs excess / sum p0): {100 * A['abs'].sum() / A.p0.sum():+.1f}%  "
          "(weights alleles by p0: what high-frequency alleles alone would give)")
    A["stratum"] = pd.qcut(A.p0, 5)
    t = A.groupby("stratum", observed=True).agg(n=("rel", "size"), rel=("rel", "mean"), abs_pp=("abs", "mean"),
                                                 share_of_rel=("rel", "sum"))
    t["share_of_rel"] = t.share_of_rel / A.rel.sum(); t[["rel", "abs_pp"]] *= 100
    print(t.round(3).to_string())
    print(f"Spearman(p0, rel excess) = {A[['p0', 'rel']].corr('spearman').iloc[0, 1]:+.3f}; "
          f"share of alleles with rel <= -0.99 (lost): {(A.rel <= -0.99).mean():.2f}")
    r = A.rel.sort_values()
    for k in (5, 10, 25):
        print(f"  class mean without the {k} most negative alleles: {100 * r.iloc[k:].mean():+.1f}%  "
              f"(without the {k} most positive: {100 * r.iloc[:-k].mean():+.1f}%)")
    print(f"  median allele: {100 * r.median():+.1f}%; trimmed mean 10%: "
          f"{100 * r.iloc[int(.1 * len(r)):int(.9 * len(r))].mean():+.1f}%")


if __name__ == "__main__":
    main(*sys.argv[1:2])


def peek(name="TE · CDS"):
    """extra: the SNP baseline per p0 stratum and the tail of per-allele values"""
    X = ac.load(); m = ac.class_mask(X, name); keep, group, G = ac.bin_matching(X, m)
    A = per_allele(X, m, keep, group, G)
    A["snp_rel"] = A.raw_abs / A.p0 - A.rel          # (p-p0)/p0 - rel_excess = SNP relative change (pool-averaged approx)
    A["sv_rel"] = A.raw_abs / A.p0
    print("NaN alleles:", A.rel.isna().sum())
    print(A.sort_values("rel").head(12)[["p0", "sv_rel", "snp_rel", "rel"]].round(3).to_string())
    A["stratum"] = pd.qcut(A.p0, 5)
    print(A.groupby("stratum", observed=True)[["sv_rel", "snp_rel", "rel"]].agg(["mean", "median"]).mul(100).round(1).to_string())
