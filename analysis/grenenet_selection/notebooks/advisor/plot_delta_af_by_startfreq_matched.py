"""Mean allele-frequency change (gen0 -> gen3) by starting-frequency bin,
SV vs a starting-frequency-MATCHED SNP control.

Refines scripts/plot_delta_af_by_startfreq.py (2026-09-24): that version
compared ALL SNPs vs ALL SVs per decile, so the two lines mixed different
underlying p0 distributions within each bin. Here, starting frequency is
binned at 0.1% resolution (bin width 0.001), and for EACH SV a single SNP is
drawn at random, without replacement, from the pool of SNPs falling in that
exact same fine bin -- a 1:1 frequency-matched control. Both lines then have
identical n per bin by construction, so any difference is not attributable
to the two classes having different starting-frequency spectra.

Starting frequency is FOLDED: ALT vs REF is an arbitrary label, so each
record's gen0 frequency is expressed as p0_folded = min(p0, 1-p0) (the
allele that was minor at gen0), and delta_p is the change in frequency of
that same allele going forward (sign-flipped from the raw ALT-frequency
delta wherever REF, not ALT, was the gen0-minor allele). x-axis range is
therefore [0, 0.5], not [0, 1].

Data + join-key caveats: see plot_delta_af_by_startfreq.py docstring and
LOG.md 2026-09-24 (join on `col`, not chrom/pos/ref_len/alt_len; gen3 = 192
surviving pools, not true last-generation-per-plot; per-generation MAF>=0.05
filter drops fixed/lost variants from the gen3 side of the join).

Repo copy (2026-10-23) of the advisor's script from the shared Drive
(GrENE-net_PHASE1SV/scripts/, 2026-09-25). Method unchanged: SVs are panel
RECORDS (alleles) here, not Truvari events (the project rule elsewhere).
Changes from the Drive version: input/output folders are arguments (defaults =
the local copy of the arch3v2 Drive export and the paper-figure folder); the
chart titles and the two in-panel explanatory notes are dropped (paper
convention: no titles, no explanations inside panels; the overall paired mean
that the second title carried is printed instead).

Usage (env basic, compute node):
    python plot_delta_af_by_startfreq_matched.py [--data DIR] [--figdir DIR] [--tabdir DIR]
"""
import argparse
import os
from collections import defaultdict

import numpy as np
import pandas as pd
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

BIN_WIDTH = 0.001  # 0.1% categories
SEED = 0


def load_class(cls):
    g0 = pd.read_csv(f"{DATA}/{cls}_gen0.records.csv", usecols=["col", "p_bar"])
    g3 = pd.read_csv(f"{DATA}/{cls}_gen3.records.csv", usecols=["col", "p_bar"])
    assert g0["col"].is_unique and g3["col"].is_unique
    m = g0.merge(g3, on="col", suffixes=("_gen0", "_gen3"), how="inner")

    # Fold on gen0: ALT vs REF is an arbitrary labeling, so track the allele that
    # was the MINOR allele at gen0 (ALT if p0<=0.5, REF if p0>0.5) rather than
    # always tracking ALT. p0_folded = min(p0, 1-p0) = the gen0 `maf` column;
    # delta_p is flipped in sign wherever REF was the minor allele, so it always
    # means "change in frequency of the gen0-minor allele".
    ref_was_minor = m["p_bar_gen0"] > 0.5
    m["p0_folded"] = np.where(ref_was_minor, 1 - m["p_bar_gen0"], m["p_bar_gen0"])
    raw_delta = m["p_bar_gen3"] - m["p_bar_gen0"]
    m["delta_p"] = np.where(ref_was_minor, -raw_delta, raw_delta)
    m["bin"] = np.floor(m["p0_folded"] / BIN_WIDTH).astype(int)
    print(f"[{cls}] gen0={len(g0):,} gen3={len(g3):,} joined={len(m):,}")
    return m


sv = load_class("sv")
snp = load_class("snp")

# --- 1:1 frequency-matched control: for each SV, draw one SNP from its own fine bin ---
rng = np.random.default_rng(SEED)
snp_by_bin = defaultdict(list)
for idx, b in zip(snp.index, snp["bin"].values):
    snp_by_bin[b].append(idx)
for b in snp_by_bin:
    rng.shuffle(snp_by_bin[b])

matched_snp_idx = np.full(len(sv), -1, dtype=int)
for i, b in enumerate(sv["bin"].values):
    pool = snp_by_bin.get(b)
    if pool:
        matched_snp_idx[i] = pool.pop()

matched = matched_snp_idx >= 0
n_unmatched = (~matched).sum()
print(f"SVs matched: {matched.sum():,} / {len(sv):,} ({n_unmatched} had no SNP in their 0.1% bin)")

sv_m = sv.loc[matched].reset_index(drop=True)
snp_m = snp.loc[matched_snp_idx[matched]].reset_index(drop=True)
assert (sv_m["bin"].values == snp_m["bin"].values).all()

# --- per-bin mean/SE, computed explicitly (sum-of-squares formula) rather than
# via a black-box .agg("mean") call, so the arithmetic is visible in the code:
#   mean_b = (sum of value over records in bin b) / n_b
#   var_b  = (sum of value^2 - n_b * mean_b^2) / (n_b - 1)      [sample variance, ddof=1]
#   se_b   = sqrt(var_b / n_b)
def bin_mean_se(df, value_col, p0_col="p0_folded", label=None):
    d = df[["bin", value_col, p0_col]].copy()
    d["value_sq"] = d[value_col] ** 2

    g = d.groupby("bin")
    n = g.size()
    sum_value = g[value_col].sum()
    sum_value_sq = g["value_sq"].sum()
    sum_p0 = g[p0_col].sum()

    mean_value = sum_value / n
    var_value = (sum_value_sq - n * mean_value ** 2) / (n - 1)
    se_value = np.sqrt(var_value / n)
    mean_p0 = sum_p0 / n

    out = pd.DataFrame({
        "bin": n.index,
        "n": n.values,
        f"mean_{value_col}": mean_value.values,
        f"se_{value_col}": se_value.values,
        "mean_p0": mean_p0.values,
    })
    if label is not None:
        out["class"] = label
    return out.reset_index(drop=True)


sv_summary = bin_mean_se(sv_m, "delta_p", label="sv")
snp_summary = bin_mean_se(snp_m, "delta_p", label="snp_matched")
assert (sv_summary["n"].values == snp_summary["n"].values).all()  # matched by construction

combined = pd.concat([sv_summary, snp_summary], ignore_index=True)
combined.to_csv(f"{TABDIR}/delta_af_by_startfreq_matched_snp_vs_sv.csv", index=False)

paired_diff = sv_m["delta_p"].values - snp_m["delta_p"].values
print(f"Paired SV - matched-SNP delta_p: mean={paired_diff.mean():.5f}, "
      f"se={paired_diff.std(ddof=1)/np.sqrt(len(paired_diff)):.5f}, n={len(paired_diff):,}")

# --- plot ---
COLOR = {"sv": "#eb6834", "snp_matched": "#2a78d6"}  # dataviz palette slots 2 / 1
LABEL = {"sv": "SV", "snp_matched": "SNP (freq-matched, 1:1)"}
SMOOTH_BINS = 20  # 20 x 0.1% = 2% rolling window, for a readable trend on top of the raw fine bins

fig, ax = plt.subplots(figsize=(7, 4.6), dpi=200)
for s, cls in [(sv_summary, "sv"), (snp_summary, "snp_matched")]:
    s = s.sort_values("mean_p0")
    smoothed = s["mean_delta_p"].rolling(SMOOTH_BINS, center=True, min_periods=5).mean()
    ax.plot(s["mean_p0"], smoothed, color=COLOR[cls], linewidth=2.2,
            label=f"{LABEL[cls]} (n={s['n'].sum():,} records, {len(s)} bins)")

ax.axhline(0, color="#8a8a86", linewidth=1, linestyle="--", zorder=0)
ax.set_xlabel("Starting allele frequency, folded (gen0 minor-allele freq., 0.1% bins)")
ax.set_ylabel(r"Mean $\Delta p$ of gen0-minor allele (gen3 $-$ gen0)")
ax.set_xlim(0, 0.5)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.grid(axis="y", color="#e5e5e0", linewidth=0.8, zorder=-1)
ax.legend(frameon=False, loc="lower right", fontsize=9)
fig.tight_layout()

fig.savefig(f"{FIGDIR}/delta_af_by_startfreq_matched_snp_vs_sv.png")
fig.savefig(f"{FIGDIR}/delta_af_by_startfreq_matched_snp_vs_sv.pdf")
print(f"wrote {FIGDIR}/delta_af_by_startfreq_matched_snp_vs_sv.{{png,pdf}} and "
      f"{TABDIR}/delta_af_by_startfreq_matched_snp_vs_sv.csv")

# --- paired difference: delta_p(SV) - delta_p(matched SNP), per bin ---
diff_df = pd.DataFrame({
    "bin": sv_m["bin"].values,
    "diff": paired_diff,
    "p0_folded": sv_m["p0_folded"].values,
})
diff_summary = bin_mean_se(diff_df, "diff").sort_values("mean_p0")
diff_summary.to_csv(f"{TABDIR}/delta_af_diff_sv_minus_snp_matched.csv", index=False)

x = diff_summary["mean_p0"].values
y_smooth = diff_summary["mean_diff"].rolling(SMOOTH_BINS, center=True, min_periods=5).mean().values
ci = 1.96 * diff_summary["se_diff"].rolling(SMOOTH_BINS, center=True, min_periods=5).mean().values

fig2, ax2 = plt.subplots(figsize=(7, 4.2), dpi=200)
ax2.fill_between(x, y_smooth - ci, y_smooth + ci, color="#8a8a86", alpha=0.15, linewidth=0)
ax2.fill_between(x, y_smooth, 0, where=(y_smooth >= 0), interpolate=True,
                  color=COLOR["sv"], alpha=0.25, linewidth=0)
ax2.fill_between(x, y_smooth, 0, where=(y_smooth < 0), interpolate=True,
                  color=COLOR["snp_matched"], alpha=0.25, linewidth=0)
ax2.plot(x, y_smooth, color="#2b2b29", linewidth=2.2)

ax2.axhline(0, color="#8a8a86", linewidth=1, linestyle="--", zorder=0)
ax2.set_xlabel("Starting allele frequency, folded (gen0 minor-allele freq., 0.1% bins)")
ax2.set_ylabel(r"$\Delta p_{SV} - \Delta p_{SNP}$ (matched, gen0-minor allele)")
print(f"overall paired mean = {paired_diff.mean():+.5f} +/- "
      f"{1.96*paired_diff.std(ddof=1)/np.sqrt(len(paired_diff)):.5f} [95% CI], n={len(paired_diff):,} pairs")
ax2.set_xlim(0, 0.5)
ax2.spines["top"].set_visible(False)
ax2.spines["right"].set_visible(False)
ax2.grid(axis="y", color="#e5e5e0", linewidth=0.8, zorder=-1)
fig2.tight_layout()

fig2.savefig(f"{FIGDIR}/delta_af_diff_sv_minus_snp_matched.png")
fig2.savefig(f"{FIGDIR}/delta_af_diff_sv_minus_snp_matched.pdf")
print(f"wrote {FIGDIR}/delta_af_diff_sv_minus_snp_matched.{{png,pdf}} and "
      f"{TABDIR}/delta_af_diff_sv_minus_snp_matched.csv")
