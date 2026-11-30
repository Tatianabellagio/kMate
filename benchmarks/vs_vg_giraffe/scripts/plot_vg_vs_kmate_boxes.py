#!/usr/bin/env python3
"""vg-vs-kMate accuracy in the same visual language as the speed_vs_hapfire
accuracy figures (transparent boxes + jittered colored points, hue = tool,
faceted by depth, shared y per row).

Two figures, both R² (top) / RMSE (bottom):

  vg_vs_kmate_p231_snp_accuracy.png  -- SNP arm, vg-giraffe (surject+mpileup AF)
      vs kMate. Reads vg_vs_kmate_p231_5seed.tsv: the FULL 5-seed grid
      (cov{10,50} x N{2,5,20,50,150,231} x seeds 42-46), so the boxes carry real
      seed-to-seed spread.

  vg_vs_kmate_p231_sv_accuracy.png   -- SV arm, vg-cov (paired-path pack
      coverage) vs kMate, on the ~18k SVs vg builds as clean bubbles. Reads
      vgpackcov_vs_kmate_p231_grid.tsv. NOTE: seed 42 ONLY, so each box collapses
      to a single point -- the spread is genuinely absent, not hidden.

Run with the `basic` env:
    /global/home/users/tbellg/miniforge3/envs/basic/bin/python \
        benchmarks/accuracy_vs_competitors/scripts/plot_vg_vs_kmate_boxes.py
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

RES = Path("benchmarks/accuracy_vs_competitors/results")
PLOTS = RES / "plots"
PLOTS.mkdir(parents=True, exist_ok=True)

POOL_SIZES = [2, 5, 20, 50, 150, 231]
DEPTHS = [10, 50]

GREY = "#4d4d4d"
plt.rcParams.update({
    "text.color": GREY, "axes.labelcolor": GREY,
    "xtick.color": GREY, "ytick.color": GREY, "font.family": "sans-serif",
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.spines.left": False, "axes.spines.bottom": False,
    "axes.grid": True, "grid.color": "#dddddd", "grid.linewidth": 0.8,
    "axes.axisbelow": True, "xtick.bottom": False, "ytick.left": False,
})
KMATE_COLOR = "#54a24b"
VG_COLOR = "#e45756"
JITTER_RNG = np.random.RandomState(0)


def box_panel(ax, sub, tools):
    """One panel: grouped boxes (one group per pool size, one box per tool)."""
    x = np.arange(len(POOL_SIZES))
    w = 0.32
    for ti, (tool, color) in enumerate(tools):
        vals = [sub[(sub["npool"] == n) & (sub["tool"] == tool)]["val"].dropna().values
                for n in POOL_SIZES]
        pos = x + (ti - 0.5) * w
        ax.boxplot(vals, positions=pos, widths=w * 0.9, patch_artist=True,
                   showfliers=False, medianprops=dict(color="0.3", lw=1.3),
                   boxprops=dict(facecolor="none", edgecolor="0.3"),
                   whiskerprops=dict(color="0.3"), capprops=dict(color="0.3"))
        for p, v in zip(pos, vals):
            if len(v) == 0:
                continue
            jitter = JITTER_RNG.uniform(-w * 0.25, w * 0.25, size=len(v))
            ax.scatter(np.full(len(v), p) + jitter, v, color=color,
                       s=20, alpha=0.85, edgecolor="white", linewidth=0.4, zorder=3)
    ax.set_xticks(x)
    ax.set_xticklabels([str(n) for n in POOL_SIZES])


def make_figure(df, tools, rows, out_path):
    """rows = [(metric_column, y_label), ...]; one figure row per metric."""
    fig, axes = plt.subplots(len(rows), len(DEPTHS),
                             figsize=(4.6 * len(DEPTHS), 3.4 * len(rows)),
                             squeeze=False, sharex="col", sharey="row")
    for ci, depth in enumerate(DEPTHS):
        for ri, (metric, label) in enumerate(rows):
            ax = axes[ri][ci]
            sub = df[df["cov"] == depth].rename(columns={metric: "val"})
            box_panel(ax, sub, tools)
            if ri == 0:
                ax.text(0.5, 1.04, f"{depth}×", transform=ax.transAxes, fontsize=10,
                        color="#999999", ha="center", va="bottom")
            if ci == 0:
                ax.set_ylabel(label, fontsize=10)
            if ri == len(rows) - 1:
                ax.set_xlabel("number of pooled founders")
    handles = [Line2D([0], [0], marker="o", color="none", markerfacecolor=c,
                      markeredgecolor="white", markersize=7, label=t)
               for t, c in tools]
    fig.tight_layout()
    fig.legend(handles=handles, loc="lower center", ncol=len(tools), fontsize=9,
               bbox_to_anchor=(0.5, -0.04), frameon=False)
    fig.savefig(out_path, dpi=140, bbox_inches="tight")
    plt.close(fig)
    print("saved", out_path)


# --- SNP arm: vg-giraffe vs kMate, full 5-seed grid ------------------------
snp = pd.read_csv(RES / "vg_vs_kmate_p231_5seed.tsv", sep="\t")
meta = snp["pool"].str.extract(r"cov(?P<cov>\d+)_n(?P<npool>\d+)_g0_s(?P<seed>\d+)").astype(int)
snp = pd.concat([snp.drop(columns=["n"]), meta], axis=1)  # drop n (=#variants), keep npool
make_figure(snp, [("kMate", KMATE_COLOR), ("vg-giraffe", VG_COLOR)],
            [("R2", "R² (SNP AF)"), ("RMSE", "RMSE (SNP AF)")],
            PLOTS / "vg_vs_kmate_p231_snp_accuracy.png")

# --- SV arm: vg-cov vs kMate, seed 42 only (boxes collapse to one point) ---
sv = pd.read_csv(RES / "vgpackcov_vs_kmate_p231_grid.tsv", sep="\t")
sv = sv.rename(columns={"n": "npool"})
sv = sv[sv["tool"].isin(["kMate_sub", "vg-cov"])]
make_figure(sv, [("kMate_sub", KMATE_COLOR), ("vg-cov", VG_COLOR)],
            [("R2", "R² (SV alt-AF)"), ("RMSE", "RMSE (SV alt-AF)")],
            PLOTS / "vg_vs_kmate_p231_sv_accuracy.png")
