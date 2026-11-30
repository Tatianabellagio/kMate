#!/usr/bin/env python3
"""Aggregate the p231 vg-SV pack-coverage arm across the seed-42 g0 grid
(cov{10,50} x N{2,5,20,50,150,231}). For each pool: build/read SV truth, then score
   - kMate       on ALL 59,501 SVs (its native coverage)
   - kMate_sub   restricted to the vg-cov represented subset (apples-to-apples)
   - vg-cov      on its represented subset (~18k SVs vg builds as clean bubbles)
Writes a tidy metrics TSV and a depth-faceted R²/r-vs-poolsize figure (no titles, per
project convention; panel identity via corner annotation).
"""
import subprocess, sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, "benchmarks/accuracy_vs_competitors/scripts")
from score_sv import load_truth, load_kmate  # noqa: E402

W = Path("benchmarks/accuracy_vs_competitors/work")
RES = Path("benchmarks/accuracy_vs_competitors/results")
D = Path("panel/arch3/chr1")
KDIR = Path("benchmarks/p231/results/kmate_chrom_poolsize_depth")
SEED = 42
COVS = [10, 50]
NS = [2, 5, 20, 50, 150, 231]


def metrics(t, e):
    m = np.isfinite(t) & np.isfinite(e)
    t, e = t[m], e[m]
    if len(t) < 2:
        return dict(npts=int(m.sum()), R2=np.nan, r=np.nan, MAE=np.nan, RMSE=np.nan)
    err = e - t
    ss_tot = ((t - t.mean()) ** 2).sum()
    return dict(npts=len(t), R2=(1 - (err ** 2).sum() / ss_tot) if ss_tot > 0 else np.nan,
                r=float(np.corrcoef(t, e)[0, 1]), MAE=float(np.abs(err).mean()),
                RMSE=float(np.sqrt((err ** 2).mean())))


def build_truth(pool):
    out = W / f"truth_sv_{pool}.tsv"
    if out.exists():
        return out
    subprocess.run([sys.executable, "benchmarks/accuracy_vs_competitors/scripts/build_truth_sv.py",
                    "--var-pa", str(D / "var_pa_231_arch3_chr1.var_pa.npz"),
                    "--var-called", str(D / "var_pa_231_arch3_chr1.var_called.npz"),
                    "--meta", str(D / "var_pa_231_arch3_chr1.meta.npz"),
                    "--weights", f"benchmarks/p231/sims/{pool}/pool_weights.tsv",
                    "--svlen", "50", "--out", str(out)], check=True)
    return out


rows = []
for cov in COVS:
    for n in NS:
        pool = f"cov{cov}_n{n}_g0_s{SEED}_hotspots_p231_chr1"
        vgf = RES / f"vgpackcov_{pool}_sv.tsv"
        kmf = KDIR / f"n{n}_cov{cov}_s{SEED}" / f"p231_chrom_psd_n{n}_cov{cov}_s{SEED}.tsv"
        if not vgf.exists() or not kmf.exists():
            print(f"[skip] {pool} (vg={vgf.exists()} km={kmf.exists()})", file=sys.stderr)
            continue
        tr = build_truth(pool)
        t = load_truth(str(tr), 50)
        km = load_kmate(str(kmf), 50)[["svidx", "est"]].rename(columns={"est": "kest"})
        vc = pd.read_csv(vgf, sep="\t")
        jk = t.merge(km, on="svidx", how="inner")
        jv = t.merge(vc, on="svidx", how="inner")
        sub = set(jv["svidx"])
        km_all = metrics(jk["truth_af"].values, jk["kest"].values)
        km_sub = metrics(jk[jk.svidx.isin(sub)]["truth_af"].values, jk[jk.svidx.isin(sub)]["kest"].values)
        vg = metrics(jv["truth_af"].values, jv["est"].values)
        for tool, mt in [("kMate", km_all), ("kMate_sub", km_sub), ("vg-cov", vg)]:
            rows.append(dict(cov=cov, n=n, tool=tool, **mt))
        print(f"{pool}: kMate R2={km_all['R2']:.3f} | kMate_sub R2={km_sub['R2']:.3f} "
              f"| vg-cov R2={vg['R2']:.3f} r={vg['r']:.3f} (n={vg['npts']})", file=sys.stderr)

df = pd.DataFrame(rows)
df.to_csv(RES / "vgpackcov_vs_kmate_p231_grid.tsv", sep="\t", index=False)
print(df.to_string(index=False))

# --- figure: R2 / RMSE vs poolsize, faceted by depth (matches the
# speed_vs_hapfire accuracy-figure visual language: hue = tool, facet = depth) ---
if not df.empty:
    GREY = "#4d4d4d"
    plt.rcParams.update({
        "text.color": GREY, "axes.labelcolor": GREY,
        "xtick.color": GREY, "ytick.color": GREY, "font.family": "sans-serif",
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.spines.left": False, "axes.spines.bottom": False,
        "axes.grid": True, "grid.color": "#dddddd", "grid.linewidth": 0.8,
        "axes.axisbelow": True, "xtick.bottom": False, "ytick.left": False,
    })
    TOOLS = ["kMate", "kMate_sub", "vg-cov"]
    COLOR = {"kMate": "#54a24b", "kMate_sub": "#4c78a8", "vg-cov": "#e45756"}
    LABEL = {"kMate": "kMate (all SVs)", "kMate_sub": "kMate (vg subset)", "vg-cov": "vg-cov"}
    metrics_rows = [("R2", "R² (SV alt-AF)"), ("RMSE", "RMSE (SV alt-AF)")]

    fig, axes = plt.subplots(len(metrics_rows), len(COVS),
                             figsize=(4.6 * len(COVS), 3.4 * len(metrics_rows)),
                             squeeze=False, sharex="col", sharey="row")
    x = np.arange(len(NS))
    for ci, cov in enumerate(COVS):
        for ri, (metric, label) in enumerate(metrics_rows):
            ax = axes[ri][ci]
            for tool in TOOLS:
                d = df[(df["cov"] == cov) & (df["tool"] == tool)].set_index("n").reindex(NS)
                ax.plot(x, d[metric].values, "-", color=COLOR[tool], lw=1.5, alpha=0.9, zorder=2)
                ax.scatter(x, d[metric].values, color=COLOR[tool], s=34, zorder=3,
                           edgecolor="white", linewidth=0.6)
            ax.set_xticks(x); ax.set_xticklabels([str(n) for n in NS])
            if metric == "R2":
                ax.axhline(0, color="#999999", lw=0.8, ls=":", zorder=1)
            if ri == 0:
                ax.text(0.5, 1.04, f"{cov}×", transform=ax.transAxes, fontsize=10,
                        color="#999999", ha="center", va="bottom")
            if ci == 0:
                ax.set_ylabel(label, fontsize=10)
            if ri == len(metrics_rows) - 1:
                ax.set_xlabel("number of pooled founders")

    from matplotlib.lines import Line2D
    handles = [Line2D([0], [0], marker="o", color="none", markerfacecolor=COLOR[t],
                      markeredgecolor="white", markersize=7, label=LABEL[t]) for t in TOOLS]
    fig.tight_layout()
    fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=9,
               bbox_to_anchor=(0.5, -0.04), frameon=False)
    plots_dir = RES / "plots"
    plots_dir.mkdir(parents=True, exist_ok=True)
    out_png = plots_dir / "vgpackcov_vs_kmate_p231_grid.png"
    fig.savefig(out_png, dpi=140, bbox_inches="tight")
    print(f"\nsaved: {out_png}", file=sys.stderr)
