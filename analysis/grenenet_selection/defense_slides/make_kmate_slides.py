"""Chapter 3 defense slides, kMate benchmarks: slide versions of paper Figure 1 B, C and the speed panels of
kmate_vs_hapfire. Reads the scored benchmark tables the paper builder reads (notebooks/_build_kmate_benchmarks_nb.py,
D = benchmarks/simulations/results_arch3v2), same columns, same summaries (median over seeds). Env basic:
    python defense_slides/make_kmate_slides.py
Frames (defense_slides/kmate/):
  rmse_build_{1,2,3}   founder-frequency error (RMSE over the founders in the pool, kmate_h_RMSE_members; the paper's
                       all-231 RMSE is diluted by the absent founders at ~0) vs founders in the pool, 10x, + 5x, + 1x;
                       points = 5 seeds, line = median, dotted = 1/N (each founder's frequency in the pool)
  af_build_{1,2,3}     true vs estimated allele frequency, 50 founders after 3 generations of 97% selfing, 10x:
                       SNPs, + short variants, + SV alleles (grey hexbins, log count; RMSE per panel)
  speed                wall-clock and CPU time per 50-founder pool, kMate vs hapFIRE, by depth (each run alone on a node)
"""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import slide_style as S  # noqa: E402

TOPIC = "kmate"
D = "/global/scratch/projects/fc_moilab/tbellg/kmate/benchmarks/simulations/results_arch3v2"   # as the paper builder
HS = pd.read_csv(f"{D}/pool_size_depth.tsv", sep="\t")
TM = pd.read_csv(f"{D}/timing.tsv", sep="\t")
ACC = pd.read_csv(f"{D}/af_accuracy.tsv", sep="\t")
SCEN = "n50_g3_self97"
PTS = pd.read_csv(f"{D}/af_points_{SCEN}.tsv.gz", sep="\t")
GREENS = {10: "#1f5a2a", 5: "#4f9a4a", 1: "#9ccf8a"}
KM, HF = "#2f7a3a", "#8a8a8a"


def rmse_frames():
    Ns = sorted(HS.N.unique()); xp = {n: i for i, n in enumerate(Ns)}
    order = [10, 5, 1]
    for k in range(1, 4):
        fig = S.frame(); a = fig.add_axes([0.1, 0.14, 0.58, 0.69])
        a.plot(range(len(Ns)), [1 / n for n in Ns], color=S.GRAY, lw=1.5, ls=":", zorder=2)
        a.annotate("1/N, each founder's frequency in the pool", (xp[20], 1 / 20), (8, 8),
                   textcoords="offset points", ha="left", va="bottom", fontsize=13, color=S.GRAY)
        for j, dp in enumerate(order):
            if j >= k: continue
            d = HS[HS.depth == dp]; off = (j - 1) * 0.12
            a.scatter(d.N.map(xp) + off, d.kmate_h_RMSE_members, s=40, color=GREENS[dp], alpha=0.7, lw=0, zorder=3)
            m = d.groupby("N").kmate_h_RMSE_members.median()
            a.plot([xp[n] + off for n in m.index], m.values, color=GREENS[dp], lw=3, zorder=4)
        a.set_yscale("log"); a.set_ylim(1e-4, 1.6); a.set_xlim(-0.5, len(Ns) - 0.5)
        a.yaxis.set_major_locator(plt.FixedLocator([1e-4, 1e-3, 1e-2, 1e-1, 1]))
        a.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:g}")); a.yaxis.set_minor_locator(plt.NullLocator())
        a.set_xticks(range(len(Ns))); a.set_xticklabels([str(n) for n in Ns])
        a.set_xlabel("Founders in the pool"); a.set_ylabel("Founder frequency error\n(RMSE over the founders in the pool)")
        fig.text(0.73, 0.78, "Sequencing depth", fontsize=16, color=S.GRAY)
        for j, dp in enumerate(order):
            fig.text(0.73, 0.70 - j * 0.07, f"●  {dp}×", fontsize=18,
                     color=GREENS[dp] if j < k else "none")
        S.save(fig, TOPIC, f"rmse_build_{k}")
    med = HS.groupby(["depth", "N"]).kmate_h_RMSE_members.median().unstack(0)
    print("    founder RMSE over the pool members, median over seeds:\n" + med.round(4).to_string())


def af_frames():
    cls = [("SNP", "SNPs"), ("short", "Short variants (< 50 bp)"), ("SV", "SV alleles (≥ 50 bp)")]
    for k in range(1, 4):
        fig = S.frame()
        for j, (c, lab) in enumerate(cls):
            a = fig.add_axes([0.07 + j * 0.31, 0.19, 0.25, 0.25 * S.W / S.H])
            a.set_xlim(-0.02, 1.02); a.set_ylim(-0.02, 1.02); a.set_xticks([0, 0.5, 1]); a.set_yticks([0, 0.5, 1])
            a.set_xlabel("True allele frequency")
            if j == 0: a.set_ylabel("kMate estimate")
            else: a.set_yticklabels([])
            if j >= k:
                a.set_visible(False); continue
            d = PTS[PTS.cls == c]
            a.hexbin(d.truth_af, d.est_af, gridsize=60, extent=(0, 1, 0, 1), bins="log", cmap="Greys", mincnt=1,
                     linewidths=0)
            a.plot([0, 1], [0, 1], color=KM, lw=1.2, ls=(0, (4, 3)), alpha=0.8)
            r = ACC[(ACC.scenario == SCEN) & (ACC.cls == c)].iloc[0]
            a.text(0.0, 1.05, lab, transform=a.transAxes, fontsize=15, va="bottom")
            a.text(0.97, 0.04, f"RMSE {r.RMSE:.4f}\nR² {r.R2:.4f}\n{int(r.n):,} {'alleles' if c == 'SV' else 'variants'}", transform=a.transAxes,
                   ha="right", va="bottom", fontsize=13, color=S.GRAY)
        S.save(fig, TOPIC, f"af_build_{k}")
    print("    allele frequencies, " + SCEN + ":\n" +
          ACC[ACC.scenario == SCEN][["cls", "n", "RMSE", "R2"]].round(5).to_string(index=False))


def speed_frame():
    fig = S.frame()
    rows = [("kmate_elapsed_s", "hapfire_total_elapsed_s", "Wall-clock time per pool,\nchromosome 1 (min)"),
            ("kmate_cpu_s", "hapfire_total_cpu_s", "CPU time per pool,\nchromosome 1 (min)")]
    dps = sorted(TM.depth.unique()); xp = {v: i for i, v in enumerate(dps)}
    out = []
    for j, (kc, hc, ylab) in enumerate(rows):
        a = fig.add_axes([0.08 + j * 0.34, 0.15, 0.26, 0.66])
        for col, lab, colr, off in ((kc, "kMate", KM, -0.12), (hc, "hapFIRE", HF, 0.12)):
            d = TM[TM[kc].notna() & TM[hc].notna()]
            a.scatter(d.depth.map(xp) + off, d[col] / 60, s=40, color=colr, alpha=0.7, lw=0, zorder=3)
            m = d.groupby("depth")[col].median() / 60
            a.plot([xp[v] + off for v in m.index], m.values, color=colr, lw=3, zorder=4, label=lab)
            out.append(m.rename(f"{lab} {ylab.split(' per')[0].replace(chr(10), ' ')}"))
        a.set_yscale("log"); a.set_xticks(range(len(dps))); a.set_xticklabels([f"{int(v)}×" for v in dps])
        a.yaxis.set_major_locator(plt.FixedLocator([1, 2, 5, 10, 20, 50])); a.yaxis.set_minor_locator(plt.NullLocator())
        a.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:g}"))
        a.set_xlim(-0.5, len(dps) - 0.5); a.set_xlabel("Sequencing depth"); a.set_ylabel(ylab)
        if j == 0: a.legend(loc="center left", fontsize=15, handlelength=1.5)
    T = pd.concat(out, axis=1)
    wall = (T.iloc[:, 1] / T.iloc[:, 0]); cpu = (T.iloc[:, 3] / T.iloc[:, 2])
    fig.text(0.79, 0.72, "50 founders, chromosome 1,\n8 threads, each run alone\non one node", fontsize=14, color=S.GRAY, va="top")
    fig.text(0.79, 0.56, f"{wall.min():.1f}–{wall.max():.1f}× faster", fontsize=22, color=KM, va="top")
    fig.text(0.79, 0.47, f"{cpu.min():.1f}–{cpu.max():.1f}× less CPU", fontsize=18, color=KM, va="top")
    S.save(fig, TOPIC, "speed")
    print("    time per pool, median over seeds (min):\n" + T.round(2).to_string())


if __name__ == "__main__":
    print(f"{D} -> {S.HERE}/{TOPIC}/")
    rmse_frames(); af_frames(); speed_frame()
