#!/usr/bin/env python
"""Exploratory (not a paper output): Fig. 3B (allele_change.py) on three scales, asked 2026-11-11 after the PI found the
relative -20% hard to read.

Same alleles, same bin matching (allele_change.bin_matching), same averaging (plot pools -> garden mean -> mean over the
gardens of each of six garden-temperature groups) and the same bootstrap (300 resamples of the class's alleles) as Fig. 3B.
Per allele and plot pool, on three scales:
  relative  SV (p - p0) / p0;            matched SNPs: pooled sum(p - p0) / sum(p0) of the allele's bin (= Fig. 3B)
  absolute  SV p - p0 (percentage pts);  matched SNPs: mean p - p0 over the bin
  log-odds  SV logit(p) - logit(p0);     matched SNPs: mean logit(p) - logit(p0) over the bin; p clipped to [EPS, 1 - EPS]
For each scale three quantities: the SV class, its matched SNPs (each allele's bin baseline, averaged as the SVs are), and
the excess SV - SNPs (Fig. 3B's quantity on the relative scale; reproduces allele_change.csv, asserted).

Writes results/explore_allele_change_variants/{variants.csv, excess.png/pdf, sv_vs_snps.png/pdf}.
Env: basic. Compute node (~4 GB). Usage: python burden/allele_change_variants.py
"""
import os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.colors as mcol

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(HERE))
import lib
import allele_change as ac

EPS = 1e-3
OUT = f"{lib.BURDEN_RESULTS}/explore_allele_change_variants"
SCALES = ("relative", "absolute", "log-odds")
QUANT = ("sv", "snp", "excess")


def logit(p):
    p = np.clip(p, EPS, 1 - EPS); return np.log(p / (1 - p))


def trajectories(X, m, keep, group, G):
    """{(scale, quantity): array [bootstrap 0 = estimate, 1..N] x 6 groups x generations 0..3}"""
    idx = np.flatnonzero(m)[keep]; p0 = X.p0[idx]
    snps = np.unique(G.indices); G = G[:, snps].tocsr(); sp0 = X.sp0[snps]
    rng = np.random.default_rng(0)
    W = np.vstack([np.ones(idx.size)] + [np.bincount(rng.integers(0, idx.size, idx.size), minlength=idx.size)
                                         for _ in range(ac.N_BOOT)])
    T = {(s, q): np.full((ac.N_BOOT + 1, 6, len(X.gens) + 1), np.nan) for s in SCALES for q in QUANT}
    for v in T.values(): v[:, :, 0] = 0
    for gi, g in enumerate(X.gens):
        P, site = X.pools[g]; P = P[:, idx]
        S = X.snp_pools[g][:, snps].astype(np.float64); sok = np.isfinite(S); S0 = np.where(sok, S, 0)
        nsnp = (G @ sok.T.astype(float)).T
        base = {"relative": (G @ np.where(sok, S0 - sp0, 0).T).T / (G @ (sok * sp0).T).T,
                "absolute": (G @ np.where(sok, S0 - sp0, 0).T).T / nsnp,
                "log-odds": (G @ np.where(sok, logit(S0) - logit(sp0), 0).T).T / nsnp}
        Pz = np.where(np.isfinite(P), P, 0)
        sv = {"relative": (Pz - p0) / p0, "absolute": Pz - p0, "log-odds": logit(Pz) - logit(p0)}
        for s in SCALES:
            b = base[s][:, group]
            ok = np.isfinite(P) & np.isfinite(b)
            vals = {"sv": sv[s], "snp": np.where(ok, b, 0), "excess": sv[s] - np.where(ok, b, 0)}
            for q in QUANT:
                e = np.where(ok, vals[q], 0)
                gm = pd.DataFrame((e @ W.T) / (ok @ W.T)).groupby(site).mean()
                for k in range(6):
                    sel = [x for x in gm.index if X.group_of[x] == k]
                    if sel: T[(s, q)][:, k, gi + 1] = gm.loc[sel].mean(0).to_numpy()
    return T


def main():
    os.makedirs(OUT, exist_ok=True)
    X = ac.load(); rows = []
    ref = pd.read_csv(f"{lib.BURDEN_RESULTS}/allele_change.csv")
    for name in ac.CLASSES:
        m = ac.class_mask(X, name); keep, group, G = ac.bin_matching(X, m)
        T = trajectories(X, m, keep, group, G)
        r = ref[ref.cls == name].pivot(index="group", columns="generation", values="estimate").to_numpy()
        assert np.allclose(T[("relative", "excess")][0], r, atol=1e-9), f"{name}: does not reproduce allele_change.csv"
        for (s, q), v in T.items():
            lo, hi = np.nanpercentile(v[1:], [2.5, 97.5], axis=0)
            rows += [dict(cls=name, scale=s, quantity=q, group=k, temperature=X.temp[k], generation=t,
                          estimate=v[0, k, t], lo=lo[k, t], hi=hi[k, t]) for k in range(6) for t in range(v.shape[2])]
        g3 = lambda s, q: " ".join(f"{T[(s, q)][0, k, -1]:+.4f}" for k in range(6))
        print(f"{name}: {int(keep.sum())} alleles; generation 3 by group (cold -> warm)")
        for s in SCALES:
            print(f"  {s:9s} SV {g3(s, 'sv')} | SNPs {g3(s, 'snp')} | excess {g3(s, 'excess')}")
    D = pd.DataFrame(rows); D.to_csv(f"{OUT}/variants.csv", index=False)
    plot(D, X)


# ---- plotting (colours / line styles as figures.ipynb panel E) ----
REG = {"CDS": "#3F6B35", "intergenic": "#A04A7C"}
def mixc(c, w, t):
    a, b = np.array(mcol.to_rgb(c)), np.array(mcol.to_rgb(w)); return tuple(a * (1 - t) + b * t)
STYLE = {"TE · CDS": (mixc(REG["CDS"], "black", 0.35), "-", 1.4), "non-TE · CDS": (mixc(REG["CDS"], "white", 0.45), "-", 1.1),
         "TE · intergenic": (mixc(REG["intergenic"], "black", 0.35), "--", 1.0),
         "non-TE · intergenic": (mixc(REG["intergenic"], "white", 0.45), "--", 1.0)}
YLAB = {"relative": "relative change\n(p − p0) / p0 (%)", "absolute": "absolute change\np − p0 (percentage points)",
        "log-odds": "log-odds change\nlogit p − logit p0"}
SCALE_MULT = {"relative": 100, "absolute": 100, "log-odds": 1}


def grid(D, X, rows, draw, fname, ylab_prefix):
    fig, axes = plt.subplots(len(rows), 6, figsize=(13, 2.6 * len(rows)), sharex=True, sharey="row", squeeze=False)
    for i, s in enumerate(rows):
        for k in range(6):
            ax = axes[i, k]; ax.axhline(0, color="0.6", lw=0.6)
            draw(ax, D[(D.scale == s) & (D.group == k)], SCALE_MULT[s])
            ax.annotate(X.temp[k], (0.03, 0.04), xycoords="axes fraction", fontsize=8, color="0.3")
            ax.set_xticks([0, 1, 2, 3])
            if k == 0: ax.set_ylabel(f"{ylab_prefix}\n{YLAB[s]}", fontsize=8)
            if i == len(rows) - 1: ax.set_xlabel("generation")
            ax.spines[["top", "right"]].set_visible(False)
    h, l = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=len(l), frameon=False, fontsize=8)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    for ext in ("png", "pdf"): fig.savefig(f"{OUT}/{fname}.{ext}", dpi=200)
    plt.close(fig)


def plot(D, X):
    def excess(ax, d, mult):
        for c, (col, ls, lw) in STYLE.items():
            e = d[(d.cls == c) & (d.quantity == "excess")].sort_values("generation")
            ax.fill_between(e.generation, mult * e.lo, mult * e.hi, color=col, alpha=0.12, lw=0)
            ax.plot(e.generation, mult * e.estimate, ls=ls, color=col, lw=lw, label=c)
    grid(D, X, SCALES, excess, "excess", "SV minus matched SNPs,")

    def sv_vs_snp(ax, d, mult):
        for c in ("TE · CDS", "non-TE · CDS"):
            col, _, lw = STYLE[c]
            for q, ls, lab in (("sv", "-", f"{c} SVs"), ("snp", ":", f"{c} matched SNPs")):
                e = d[(d.cls == c) & (d.quantity == q)].sort_values("generation")
                ax.fill_between(e.generation, mult * e.lo, mult * e.hi, color=col, alpha=0.10, lw=0)
                ax.plot(e.generation, mult * e.estimate, ls=ls, color=col, lw=lw, label=lab)
    grid(D, X, SCALES, sv_vs_snp, "sv_vs_snps", "SVs and their matched SNPs,")


if __name__ == "__main__":
    main()
