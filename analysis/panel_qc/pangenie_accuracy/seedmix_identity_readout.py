#!/usr/bin/env python
"""Readout of the seed-mix identity test (after seedmix_identity_sites.py + _run_seedmix_kmers.sh).

Per founder and site set (asm = assembly-private SNPs, reads = short-read-private SNPs), pooled
over sites and the 8 seed-mix pools:
  ALT frequency   = sum(ALT k-mer counts) / sum(ALT + REF k-mer counts)
  noise floor     = same with the THIRD base (an allele no founder carries)
  expected        = the founder's share of the seed mix (seedmix_recipe_normalized.tsv)
The version that was actually sown should sit near its seed share; the other near the floor.
95% interval: Wilson, on the pooled counts.

Out: seedmix_identity/readout.csv, seedmix_identity/readout.png
env: kmate.
"""
import glob
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = f"{HERE}/seedmix_identity"
P = "/global/scratch/projects/fc_moilab/tbellg/kmate"


def wilson(k, n, z=1.96):
    if n == 0:
        return np.nan, np.nan
    p = k / n; d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


def main():
    S = pd.read_csv(f"{OUT}/sites.csv", dtype={"founder": str})
    cnt = {}
    for f in sorted(glob.glob(f"{OUT}/counts_SEEDMIX_S*.tsv")):
        d = pd.read_csv(f, sep=r"\s+", header=None, names=["k", "n"])
        for k, n in zip(d.k, d.n):
            cnt[k] = cnt.get(k, 0) + int(n)
    print(f"{len(glob.glob(f'{OUT}/counts_SEEDMIX_S*.tsv'))} pools counted")
    for a in ("ref", "alt", "third"):
        S[f"n_{a}"] = S[f"k_{a}"].map(cnt).fillna(0).astype(int)
    share = pd.read_csv(f"{P}/data/seedmix_recipe_normalized.tsv", sep="\t", dtype={"ID": str}).set_index("ID").seed_prop
    rows = []
    for (fo, st), g in S.groupby(["founder", "set"]):
        a, r, t = g.n_alt.sum(), g.n_ref.sum(), g.n_third.sum()
        lo, hi = wilson(a, a + r)
        rows.append(dict(founder=fo, set=st, sites=len(g), alt=a, ref=r, third=t,
                         alt_freq=a / max(a + r, 1), ci_lo=lo, ci_hi=hi,
                         noise_freq=t / max(t + r, 1), seed_share=share.get(fo, np.nan),
                         sites_with_alt=(g.n_alt > 0).mean()))
    R = pd.DataFrame(rows)
    R["alt_over_share"] = R.alt_freq / R.seed_share
    R.to_csv(f"{OUT}/readout.csv", index=False)
    pd.set_option("display.width", 220)
    show = R.copy()
    for c in ("alt_freq", "ci_lo", "ci_hi", "noise_freq", "seed_share"):
        show[c] = (100 * show[c]).round(3)
    print(show[["founder", "set", "sites", "alt", "ref", "alt_freq", "ci_lo", "ci_hi", "noise_freq",
                "seed_share", "alt_over_share"]].round(2).to_string(index=False))

    order = ["10002", "765", "6911", "7298", "9606", "7164", "6939", "9940", "9992", "5772", "9947"]
    fig, ax = plt.subplots(figsize=(10, 4))
    for j, (st, col, lab) in enumerate([("asm", "#00897A", "assembly-private SNPs"),
                                        ("reads", "#D08A10", "short-read-private SNPs")]):
        for i, fo in enumerate(order):
            r = R[(R.founder == fo) & (R.set == st)]
            if not len(r):
                continue
            r = r.iloc[0]; x = i + (j - 0.5) * 0.28
            ax.errorbar(x, r.alt_freq, yerr=[[r.alt_freq - r.ci_lo], [r.ci_hi - r.alt_freq]], fmt="o",
                        color=col, ms=6, capsize=2, label=lab if i == 0 else None)
            ax.plot([x - 0.1, x + 0.1], [r.noise_freq] * 2, color="#888", lw=1)
        for i, fo in enumerate(order):
            ax.plot([i - 0.4, i + 0.4], [share.get(fo, np.nan)] * 2, color="#3F3A36", lw=1.2, ls="--",
                    label="seed share" if (i == 0 and j == 0) else None)
    ax.set_xticks(range(len(order))); ax.set_xticklabels(order, fontsize=8)
    ax.set_ylabel("ALT frequency in the seed mix"); ax.set_ylim(0, None)
    ax.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=1))
    ax.legend(frameon=False, fontsize=8)
    plt.savefig(f"{OUT}/readout.png", dpi=150, bbox_inches="tight")


if __name__ == "__main__":
    main()
