"""Mean allele-frequency change (gen0 -> gen3) by starting-frequency bin, SNP vs SV.

Data: data/class_matrices/{class}_gen{g}.records.csv from the Drive folder
(GrENE-net PHASE1SV / kMate allele frequencies), class in {snp, sv}.
p_bar in each generation's records.csv = NaN-aware mean AF across that
generation's pools -> gen0.p_bar is the starting frequency (8 seed-mix reps),
gen3.p_bar is the ending frequency (192 surviving field pools).

Join key: `col`, the column index into the *unfiltered* class matrix (constant
across generations per README_allele_frequencies.md), NOT (chrom, pos, ref_len,
alt_len) -- that tuple is still ambiguous within a single generation's table
(8.8% of SV keys and 1% of SNP keys are duplicated, e.g. distinct indels/SVs of
the same length at the same site), which produces many-to-many merge blow-up.
`col` is unique within every records.csv checked here and is the right join key.

Caveat (see log/README): both layers are MAF>=0.05 filtered PER GENERATION, so
a record that drifted to fixation/loss by gen3 can fail gen3's own MAF filter
and disappear from gen3's table -- an inner join on this filtered layer misses
exactly the most extreme drift/selection cases and is expected to understate
|delta p|, especially in the bins closest to 0.05/0.95.

Repo copy (2026-10-23) of the advisor's script from the shared Drive
(GrENE-net_PHASE1SV/scripts/, 2026-09-24). Method unchanged: SVs are panel
RECORDS (alleles) here, not Truvari events (the project rule elsewhere).
Changes from the Drive version: input/output folders are arguments (defaults =
the local copy of the arch3v2 Drive export and the paper-figure folder), and the
chart title is dropped (paper convention: no titles).

Usage (env basic, compute node):
    python plot_delta_af_by_startfreq.py [--data DIR] [--figdir DIR] [--tabdir DIR]
"""
import argparse
import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

G = "/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection"
ap = argparse.ArgumentParser()
ap.add_argument("--data", default=f"{G}/r2_gea_nonsnp/phase1_replication/results/class_matrices_cr50_gen0123_arch3v2",
                help="folder with {snp,sv}_gen{0,3}.records.csv (= Drive data/class_matrices)")
ap.add_argument("--figdir", default=f"{G}/notebooks/paper_figures/delta_af_by_startfreq")
ap.add_argument("--tabdir", default=f"{G}/notebooks/advisor/tables_arch3v2")
args = ap.parse_args()
DATA, FIGDIR, TABDIR = args.data, args.figdir, args.tabdir
os.makedirs(FIGDIR, exist_ok=True)
os.makedirs(TABDIR, exist_ok=True)

KEY = ["col"]

BINS = np.arange(0.0, 1.01, 0.1)
BIN_LABELS = [f"{lo:.1f}-{hi:.1f}" for lo, hi in zip(BINS[:-1], BINS[1:])]

def load_class(cls):
    g0 = pd.read_csv(f"{DATA}/{cls}_gen0.records.csv", usecols=KEY + ["p_bar"])
    g3 = pd.read_csv(f"{DATA}/{cls}_gen3.records.csv", usecols=KEY + ["p_bar"])
    assert g0["col"].is_unique and g3["col"].is_unique
    m = g0.merge(g3, on=KEY, suffixes=("_gen0", "_gen3"), how="inner")
    m["delta_p"] = m["p_bar_gen3"] - m["p_bar_gen0"]
    m["bin"] = pd.cut(m["p_bar_gen0"], bins=BINS, labels=BIN_LABELS, include_lowest=True)
    n0, n3, nj = len(g0), len(g3), len(m)
    print(f"[{cls}] gen0 records={n0:,} gen3 records={n3:,} joined={nj:,} "
          f"({nj/n0*100:.1f}% of gen0 retained in gen3)")
    return m

results = {}
for cls in ["snp", "sv"]:
    m = load_class(cls)
    summary = m.groupby("bin", observed=True).agg(
        mean_delta_p=("delta_p", "mean"),
        se_delta_p=("delta_p", lambda x: x.std(ddof=1) / np.sqrt(len(x))),
        n=("delta_p", "size"),
        mean_p0=("p_bar_gen0", "mean"),
    ).reset_index()
    summary["class"] = cls
    results[cls] = summary
    print(summary.to_string(index=False))

combined = pd.concat(results.values(), ignore_index=True)
combined.to_csv(f"{TABDIR}/delta_af_by_startfreq_snp_vs_sv.csv", index=False)

# --- plot ---
COLOR = {"snp": "#2a78d6", "sv": "#eb6834"}  # dataviz palette slots 1 / 2
LABEL = {"snp": "SNP", "sv": "SV"}

fig, ax = plt.subplots(figsize=(6, 4.2), dpi=200)
for cls in ["snp", "sv"]:
    s = results[cls].sort_values("mean_p0")
    ax.errorbar(
        s["mean_p0"], s["mean_delta_p"], yerr=1.96 * s["se_delta_p"],
        marker="o", markersize=5, linewidth=2, capsize=3,
        color=COLOR[cls], label=f"{LABEL[cls]} (n={s['n'].sum():,} records)",
    )

ax.axhline(0, color="#8a8a86", linewidth=1, linestyle="--", zorder=0)
ax.set_xlabel("Starting allele frequency (gen0, seed mix)")
ax.set_ylabel(r"Mean $\Delta p$ (gen3 $-$ gen0)")
ax.set_xlim(0, 1)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.grid(axis="y", color="#e5e5e0", linewidth=0.8, zorder=-1)
ax.legend(frameon=False, loc="best")
fig.tight_layout()

fig.savefig(f"{FIGDIR}/delta_af_by_startfreq_snp_vs_sv.png")
fig.savefig(f"{FIGDIR}/delta_af_by_startfreq_snp_vs_sv.pdf")
print(f"wrote {FIGDIR}/delta_af_by_startfreq_snp_vs_sv.{{png,pdf}} and {TABDIR}/delta_af_by_startfreq_snp_vs_sv.csv")
