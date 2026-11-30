#!/usr/bin/env python3
"""Combined SNP-AF accuracy: kMate vs hapFIRE vs vg-giraffe in one figure.

Same visual language as the two source figures (transparent boxes + jittered
colored points, hue = tool, faceted by depth, shared y per row, x = pooled
founders). This stitches the two benchmarks that share kMate as the common tool:

  - hapFIRE arm  (benchmarks/speed_vs_hapfire/results/hapfire_vs_kmate_af_table.tsv)
        depths 1x/5x/10x, N in {2,5,20,50,150,231}, seeds 42-46.
        Wide table: kmate_af_{R2,RMSE} + hapfire_af_{R2,RMSE} per (N,depth,seed).
  - vg arm  (benchmarks/accuracy_vs_competitors/results/vg_vs_kmate_p231_5seed.tsv)
        depths 10x/50x, same N grid, seeds 42-46. Long table: tool in
        {kMate, vg-giraffe}, R2/RMSE per (cov,npool,seed).

Depth coverage is deliberately ragged (the user is fine with missing cells):
    1x  -> kMate, hapFIRE
    5x  -> kMate, hapFIRE
    10x -> kMate, hapFIRE, vg-giraffe   (only depth with all three)
    50x -> kMate, vg-giraffe            (hapFIRE was not benchmarked at 50x)

kMate dedup: at 10x both tables carry a kMate column scored on *different* SNP
panels (hapFIRE arm = own-panel arch3 >=90%-called; vg arm = shared panel). To
keep kMate a single series we take its hapFIRE-arm values at 1/5/10x and its
vg-arm values at 50x. The panels differ slightly -- flagged in the writeup, not
in the figure (project convention: no titles).

Run with the `basic` env:
    /global/home/users/tbellg/miniforge3/envs/basic/bin/python \
        benchmarks/accuracy_vs_competitors/scripts/plot_three_tool_af_accuracy.py
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HAPFIRE_TAB = Path("benchmarks/speed_vs_hapfire/results/hapfire_vs_kmate_af_table.tsv")
VG_TAB = Path("benchmarks/accuracy_vs_competitors/results/vg_vs_kmate_p231_5seed.tsv")
OUT = Path("benchmarks/accuracy_vs_competitors/results/plots/three_tool_p231_snp_accuracy.png")
OUT.parent.mkdir(parents=True, exist_ok=True)

POOL_SIZES = [2, 5, 20, 50, 150, 231]
DEPTHS = [1, 5, 10, 50]

# kMate green is shared across both source figures; hapFIRE & vg both used red
# in their own plots (collision), so hapFIRE is reassigned to blue here.
TOOL_ORDER = ["kMate", "hapFIRE", "vg-giraffe"]
TOOL_COLOR = {"kMate": "#54a24b", "hapFIRE": "#4c78a8", "vg-giraffe": "#e45756"}

GREY = "#4d4d4d"
plt.rcParams.update({
    "text.color": GREY, "axes.labelcolor": GREY,
    "xtick.color": GREY, "ytick.color": GREY, "font.family": "sans-serif",
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.spines.left": False, "axes.spines.bottom": False,
    "axes.grid": True, "grid.color": "#dddddd", "grid.linewidth": 0.8,
    "axes.axisbelow": True, "xtick.bottom": False, "ytick.left": False,
})
JITTER_RNG = np.random.RandomState(0)


def load_long():
    """Build one long table: columns N, depth, seed, tool, R2, RMSE."""
    # --- hapFIRE arm: wide -> long, kMate + hapFIRE ---
    h = pd.read_csv(HAPFIRE_TAB, sep="\t")
    km_h = (h[["N", "depth", "seed", "kmate_af_R2", "kmate_af_RMSE"]]
            .rename(columns={"kmate_af_R2": "R2", "kmate_af_RMSE": "RMSE"}))
    km_h["tool"] = "kMate"
    hf = (h[["N", "depth", "seed", "hapfire_af_R2", "hapfire_af_RMSE"]]
          .rename(columns={"hapfire_af_R2": "R2", "hapfire_af_RMSE": "RMSE"}))
    hf["tool"] = "hapFIRE"

    # --- vg arm: parse pool string, keep kMate (50x only) + vg-giraffe ---
    v = pd.read_csv(VG_TAB, sep="\t")
    meta = v["pool"].str.extract(
        r"cov(?P<depth>\d+)_n(?P<N>\d+)_g0_s(?P<seed>\d+)").astype(int)
    v = pd.concat([v[["tool", "R2", "RMSE"]], meta], axis=1)
    vg = v[v["tool"] == "vg-giraffe"][["N", "depth", "seed", "tool", "R2", "RMSE"]]
    # kMate only from vg arm at 50x (10x kMate comes from the hapFIRE arm)
    km_v = v[(v["tool"] == "kMate") & (v["depth"] == 50)][
        ["N", "depth", "seed", "tool", "R2", "RMSE"]]

    return pd.concat([km_h, hf, vg, km_v], ignore_index=True)


def box_panel(ax, sub):
    """Grouped boxes for one depth panel: only tools present in this depth,
    centered; one group per pool size."""
    tools = [t for t in TOOL_ORDER if not sub[sub["tool"] == t]["val"].dropna().empty]
    x = np.arange(len(POOL_SIZES))
    T = len(tools)
    w = 0.8 / max(T, 1)
    for ti, tool in enumerate(tools):
        color = TOOL_COLOR[tool]
        vals = [sub[(sub["N"] == n) & (sub["tool"] == tool)]["val"].dropna().values
                for n in POOL_SIZES]
        pos = x + (ti - (T - 1) / 2.0) * w
        ax.boxplot(vals, positions=pos, widths=w * 0.9, patch_artist=True,
                   showfliers=False, medianprops=dict(color="0.3", lw=1.3),
                   boxprops=dict(facecolor="none", edgecolor="0.3"),
                   whiskerprops=dict(color="0.3"), capprops=dict(color="0.3"))
        for p, vv in zip(pos, vals):
            if len(vv) == 0:
                continue
            jit = JITTER_RNG.uniform(-w * 0.22, w * 0.22, size=len(vv))
            ax.scatter(np.full(len(vv), p) + jit, vv, color=color, s=18,
                       alpha=0.85, edgecolor="white", linewidth=0.4, zorder=3)
    ax.set_xticks(x)
    ax.set_xticklabels([str(n) for n in POOL_SIZES])


def main():
    df = load_long()
    rows = [("R2", "R² (SNP AF)"), ("RMSE", "RMSE (SNP AF)")]
    fig, axes = plt.subplots(len(rows), len(DEPTHS),
                             figsize=(3.6 * len(DEPTHS), 3.4 * len(rows)),
                             squeeze=False, sharex="col", sharey="row")
    for ci, depth in enumerate(DEPTHS):
        for ri, (metric, label) in enumerate(rows):
            ax = axes[ri][ci]
            sub = df[df["depth"] == depth].rename(columns={metric: "val"})
            box_panel(ax, sub)
            if ri == 0:
                ax.text(0.5, 1.04, f"{depth}×", transform=ax.transAxes,
                        fontsize=10, color="#999999", ha="center", va="bottom")
            if ci == 0:
                ax.set_ylabel(label, fontsize=10)
            if ri == len(rows) - 1:
                ax.set_xlabel("number of pooled founders")
    handles = [Line2D([0], [0], marker="o", color="none",
                      markerfacecolor=TOOL_COLOR[t], markeredgecolor="white",
                      markersize=7, label=t) for t in TOOL_ORDER]
    fig.tight_layout()
    fig.legend(handles=handles, loc="lower center", ncol=len(TOOL_ORDER),
               fontsize=9, bbox_to_anchor=(0.5, -0.03), frameon=False)
    fig.savefig(OUT, dpi=140, bbox_inches="tight")
    plt.close(fig)
    print("saved", OUT)


if __name__ == "__main__":
    main()
