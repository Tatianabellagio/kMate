#!/usr/bin/env python
"""Frequency change of SV minor alleles in the evolving populations, relative to matched SNPs (Fig. 2E).

For every plot pool of generations 1-3 and every SV minor allele of a class, the excess is the allele's relative change
(p - p0) / p0 minus the pooled relative change sum(p - p0) / sum(p0) of the SNPs matched to it. A class's value is the
unweighted mean over its alleles, averaged over the plot pools of each garden, then over the gardens of each of six
groups of garden temperature (sextiles of the 30 gardens). 95% intervals: 300 bootstrap resamples of the class's
alleles (the SNP baseline, pools and gardens held fixed).

Matched SNPs (Fig. 2E): the baseline SNPs in the allele's bin, bins being deciles of logit p0 x terciles of carrier origin
temperature x terciles of the carriers' mean kinship PC1 and of PC2, edges from the class. `excess()` takes any matching
as a sparse (groups x SNPs) indicator plus each allele's group, so the supplement's nearest-SNP matching
(`allele_matching.py`) runs through the same code.

Sensitivity (`--snp-mean`): the SNP side averaged as the SV side is, each matched SNP's own relative change (p - p0) / p0
and the plain mean over the SNPs of the bin, instead of the pooled sum(p - p0) / sum(p0) (which weights SNPs by p0).
Written to results/allele_change_snp_mean.csv, next to the main table; the main outputs are left as they are.

Inputs (r1_sv_negative_selection/results/sv_adaptive): sv_allele_change.csv + _gardens.npz (one row per passing SV event
with its minor allele, p0, carrier climate and kinship PCs; `_sv_allele_change_table.py`), garden_afgen_event.npz and
garden_af_event.npz (kMate frequencies per plot pool and generation, SV events and a 10% SNP sample; `_sv_garden_af.py`).
Writes results/allele_change.csv (cls, group, temperature, generation, n_gardens, estimate, lo, hi),
results/allele_change_gardens.csv (cls, garden, generation, excess), results/gardens.csv (garden, bio1, group).
Env: basic. Compute node (~4 GB). Usage: python allele_change.py [--snp-mean]
"""
import os, sys
from types import SimpleNamespace
import numpy as np, pandas as pd, scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE))
import lib                                                       # KMATE_PANEL picks the panel version
SA = lib.SV_ADAPTIVE
CLASSES = {"TE · CDS": ("CDS", True), "non-TE · CDS": ("CDS", False),
           "TE · intergenic": ("intergenic", True), "non-TE · intergenic": ("intergenic", False)}
N_BOOT = 300


def load():
    """SV alleles, baseline SNPs and their pool frequencies, minor allele throughout."""
    D = pd.read_csv(f"{SA}/sv_allele_change.csv")
    Z = np.load(f"{SA}/sv_allele_change_gardens.npz", allow_pickle=True); assert (Z["key"] == D.key.to_numpy()).all()
    GA = np.load(f"{SA}/garden_af_event.npz", allow_pickle=True); AG = np.load(f"{SA}/garden_afgen_event.npz", allow_pickle=True)
    assert np.array_equal(AG["sites"], GA["sites"]) and np.allclose(AG["bio1"].astype(float), Z["bio1"].astype(float))
    assert not set(GA["sites"].astype(int).tolist()) & lib.EXCLUDED_SITES, "garden_af_event.npz holds an excluded site (lib.EXCLUDED_SITES): rerun _sv_garden_af.py"
    # the allele table's rows in the per-generation file
    ir = pd.Series(np.arange(len(AG["cat_row"])), index=AG["cat_row"]).reindex(GA["cat_row"][D.row]).to_numpy()
    assert not np.isnan(ir).any(); ir = ir.astype(int)
    flip = lambda p, m: np.where(m, p, 1 - p)
    minor_nonref = D.minor_nonref.to_numpy(bool)
    p0 = flip(AG["p0"][ir].astype(float), minor_nonref); assert np.allclose(p0, D.p0.to_numpy(), atol=1e-5)
    gens = [int(g) for g in AG["gens"]]
    pools = {g: (flip(AG[f"af_gen{g}"][:, ir].astype(float), minor_nonref[None, :]), AG[f"site_gen{g}"].astype(int)) for g in gens}
    m = AG["snp_minor_nonref"].astype(bool); sp0 = flip(AG["snp_p0"], m).astype(float)
    keep = (AG["snp_mn"] >= 2) & (sp0 > 0) & (sp0 < 1)
    snp = pd.DataFrame(dict(lp0=np.log(sp0 / (1 - sp0)), b1m=AG["snp_b1m"].astype(float), pc1=AG["snp_pcm"][:, 0],
                            pc2=AG["snp_pcm"][:, 1], row=AG["snp_row"], minor_nonref=m))[keep].reset_index(drop=True)
    snp_pools = {g: flip(AG[f"snp_af_gen{g}"].astype(np.float32), m[None, :])[:, keep] for g in gens}
    gardens = pd.DataFrame(dict(garden=GA["sites"].astype(int), bio1=Z["bio1"].astype(float)))
    gardens["group"] = pd.qcut(gardens.bio1, 6, labels=False)
    temp = gardens.groupby("group").bio1.agg(lambda b: f"{b.min():.1f}–{b.max():.1f} °C")
    return SimpleNamespace(D=D, p0=p0, pools=pools, snp=snp, sp0=sp0[keep], snp_pools=snp_pools, gens=gens, gardens=gardens,
                           group_of=dict(zip(gardens.garden, gardens.group)), temp=temp)


def class_mask(X, name):
    location, te = CLASSES[name]
    return ((X.D.context == location) & (X.D.te.astype(bool) == te)).to_numpy()


def bins(X, m):
    """bin code of each allele of the class and of each baseline SNP (edges from the class)"""
    cr, cs, mult = np.zeros(int(m.sum()), int), np.zeros(len(X.snp), int), 1
    for col, nb in (("lp0", 10), ("b1m", 3), ("pc1", 3), ("pc2", 3)):
        e = np.unique(np.quantile(X.D.loc[m, col], np.linspace(0, 1, nb + 1))); e[0], e[-1] = -np.inf, np.inf
        cr = cr + mult * np.digitize(X.D.loc[m, col], e[1:-1]); cs = cs + mult * np.digitize(X.snp[col], e[1:-1]); mult *= len(e)
    return cr, cs


def bin_matching(X, m):
    """(keep, group of each kept allele, groups x SNPs indicator): an allele is matched to the SNPs of its bin; alleles in
    a bin without SNPs are dropped"""
    cr, cs = bins(X, m)
    used = np.intersect1d(cr, cs); keep = np.isin(cr, used)
    col = pd.Series(np.arange(used.size), index=used)
    sel = np.flatnonzero(np.isin(cs, used))
    G = sp.csr_matrix((np.ones(sel.size), (col[cs[sel]].to_numpy(), sel)), shape=(used.size, len(X.snp)))
    return keep, col[cr[keep]].to_numpy(), G


def excess(X, m, keep, group, G, snp_mean=False):
    """(trajectories [bootstrap 0 = estimate, 1..N_BOOT] x 6 temperature groups x generations 0..3, per-garden estimates
    {generation: Series}, gardens per group per generation) for the class's alleles m[keep], each compared with the SNPs
    of its matching group (row `group` of G): their pooled relative change, or with snp_mean the mean of their own"""
    idx = np.flatnonzero(m)[keep]
    snps = np.unique(G.indices); G = G[:, snps].tocsr(); sp0 = X.sp0[snps]
    rng = np.random.default_rng(0)
    W = np.vstack([np.ones(idx.size)] + [np.bincount(rng.integers(0, idx.size, idx.size), minlength=idx.size) for _ in range(N_BOOT)])
    traj = np.full((N_BOOT + 1, 6, len(X.gens) + 1), np.nan); traj[:, :, 0] = 0
    n_gardens = np.zeros((6, len(X.gens) + 1), int); n_gardens[:, 0] = X.gardens.group.value_counts().sort_index().to_numpy()
    per_garden = {}
    for gi, g in enumerate(X.gens):
        P, site = X.pools[g]; P = P[:, idx]
        S = X.snp_pools[g][:, snps].astype(np.float64); sok = np.isfinite(S)
        if snp_mean: base = (G @ np.where(sok, (S - sp0) / sp0, 0).T).T / (G @ sok.T.astype(float)).T     # pools x groups
        else: base = (G @ np.where(sok, S - sp0, 0).T).T / (G @ (sok * sp0).T).T
        rel = base[:, group]                                                                  # pools x alleles
        ok = np.isfinite(P) & np.isfinite(rel)                                                # a group with no SNP in a pool drops only its alleles
        e = np.where(ok, (np.where(ok, P, 0) - X.p0[idx]) / X.p0[idx] - np.where(ok, rel, 0), 0)
        gm = pd.DataFrame((e @ W.T) / (ok @ W.T)).groupby(site).mean(); per_garden[g] = gm[0]
        for q in range(6):
            s = [x for x in gm.index if X.group_of[x] == q]; n_gardens[q, gi + 1] = len(s)
            if s: traj[:, q, gi + 1] = gm.loc[s].mean(0).to_numpy()
    return traj, per_garden, n_gardens


def table(X, name, traj, n_gardens):
    lo, hi = np.nanpercentile(traj[1:], [2.5, 97.5], axis=0)
    return [dict(cls=name, group=q, temperature=X.temp[q], generation=t, n_gardens=n_gardens[q, t],
                 estimate=traj[0, q, t], lo=lo[q, t], hi=hi[q, t]) for q in range(6) for t in range(len(X.gens) + 1)]


def main(snp_mean=False):
    X = load(); rows, grows = [], []
    for name in CLASSES:
        m = class_mask(X, name); keep, group, G = bin_matching(X, m)
        traj, per_garden, n_gardens = excess(X, m, keep, group, G, snp_mean)
        rows += table(X, name, traj, n_gardens)
        for g, s in per_garden.items():
            grows += [dict(cls=name, garden=k, generation=g, excess=v) for k, v in s.items()]
        print(f"{name}: {int(m.sum())} alleles, {100 * keep.mean():.1f}% in bins with SNPs; generation 3: "
              + "; ".join(f"{X.temp[q]} {100 * traj[0, q, -1]:+.1f}%" for q in range(6)))
    T = pd.DataFrame(rows)
    if snp_mean:
        main_T = pd.read_csv(f"{lib.BURDEN_RESULTS}/allele_change.csv")
        M = T.merge(main_T, on=["cls", "group", "generation"], suffixes=("", "_pooled"))
        g3 = M[M.generation == 3].assign(v=lambda d: d.apply(lambda x: f"{100 * x.estimate:+.1f} ({100 * x.lo:+.1f}, {100 * x.hi:+.1f})"
                                                                         f" vs {100 * x.estimate_pooled:+.1f}", axis=1))
        print("generation 3, SNP side averaged per SNP (95% CI) vs pooled (Fig. 2E):\n"
              + g3.pivot(index="cls", columns="temperature", values="v").to_string())
        T.to_csv(f"{lib.BURDEN_RESULTS}/allele_change_snp_mean.csv", index=False); return
    # against Fig. 2E as reported before the 2026-10-17 flank fix of the catalogue (`sv_matched_excess.csv`, bins rows)
    if lib.PANEL == "arch3":                              # legacy reproduction check: arch3-only reference file
        old = pd.read_csv(f"{SA}/sv_matched_excess.csv"); old = old[old.method == "bins, kinship PC1-2"]
        new = T.merge(old, on=["cls", "group", "generation"], suffixes=("", "_old"))
        assert len(new) == len(T) == len(old), (len(new), len(T), len(old))
        print("largest change from the reported Fig. 2E (percentage points): "
              + ", ".join(f"{c} {100 * (new[c] - new[f'{c}_old']).abs().max():.2f}" for c in ("estimate", "lo", "hi")))
    else:
        print(f"panel {lib.PANEL}: legacy comparison with sv_matched_excess.csv (arch3) skipped")
    print("gardens averaged per temperature group and generation:\n"
          + T.drop_duplicates(["group", "generation"]).pivot(index="temperature", columns="generation", values="n_gardens").to_string())
    os.makedirs(lib.BURDEN_RESULTS, exist_ok=True)
    T.to_csv(f"{lib.BURDEN_RESULTS}/allele_change.csv", index=False)
    pd.DataFrame(grows).to_csv(f"{lib.BURDEN_RESULTS}/allele_change_gardens.csv", index=False)
    X.gardens.to_csv(f"{lib.BURDEN_RESULTS}/gardens.csv", index=False)


if __name__ == "__main__":
    main(snp_mean="--snp-mean" in sys.argv[1:])
