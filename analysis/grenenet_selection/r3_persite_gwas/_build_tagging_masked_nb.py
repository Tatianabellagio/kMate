#!/usr/bin/env python
"""Build + execute notebooks/ld/sv_indel_tagging_masked{VSUF}.ipynb (run in the `basic` env, load-only).

Makes the paper figure `paper_figures/sv_indel_tagging_masked/snp_tagging.{pdf,png}` ("Paper figure" cell) and the
working analysis below it. Reads the tagging tables of the panel version (KMATE_PANEL, lib.py) in
`r3_persite_gwas/results/sv_snp_ld_v2{VSUF}/` (`build_tagging_events.py`: SV events; `build_tagging_masked.py`: short
variants; every run in `_submit_tagging.sh`). Under arch3v2 the notebook gets the suffix _arch3v2 and its exploratory
plots go to notebooks/plots_arch3v2/; the paper figure is written to paper_figures/ only for PAPER_PANEL (arch3v2),
otherwise to notebooks/plots/sv_indel_tagging_masked/. Replaces `sv_snp_ld_tagging.ipynb` / `build_sv_snp_ld.py`
(archive/sv_snp_ld_unmasked_superseded/: missing genotypes coded as REF, no MAC floor).

  KMATE_PANEL=arch3v2 /global/home/users/tbellg/miniforge3/envs/basic/bin/python r3_persite_gwas/_build_tagging_masked_nb.py
"""
import os, sys
import nbformat as nbf
from nbconvert.preprocessors import ExecutePreprocessor
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import lib

NBDIR = f"{lib.GEA}/notebooks/ld"   # topic folders (2026-10-14)
OUT = f"{NBDIR}/sv_indel_tagging_masked{lib.VSUF}.ipynb"
PAPER_PANEL = "arch3v2"          # the panel version the paper's figures show
FIG_DIR = "sv_indel_tagging_masked" if lib.PANEL == PAPER_PANEL else "../plots/sv_indel_tagging_masked"   # PS.save folder
import numpy as np
NF = len(np.load(f"{lib.var_pa_prefix('Chr1')}.meta.npz", allow_pickle=True)["founders"])     # founders of the panel
LR78 = f"{lib.GEA}/r3_persite_gwas/results/sv_snp_ld_v2/longread_founders_78.txt"            # panel-independent
NLR = sum(1 for l in open(LR78) if l.strip())
V2 = f"{lib.GEA}/r3_persite_gwas/results/sv_snp_ld_v2{lib.VSUF}"
lib.check_version_dir(V2, "tagging tables")

md_intro = r"""# SV & indel-SNP tagging (corrected) — new panel vs GrENE-net short-read SNPs

**Panel version: @PANEL@** (tables in `r3_persite_gwas/results/sv_snp_ld_v2@VSUF@/`).

**Unit of analysis (project rule since 2026-10-01): SV anchors are Truvari EVENTS, not alleles.** An event's anchor vector is the union over its member alleles (carries any / called at any); data from `r3_persite_gwas/build_tagging_events.py`. Short indels stay one anchor per record. §2-3 cover the whole filter grid: anchor MAF floor (MAC&ge;2, 0.01, 0.05, 0.10) x anchor call rate (none, 50, 70, 90%).

**Replaces** `sv_snp_ld_tagging.ipynb` / `build_sv_snp_ld.py`, which had two bugs
found while reviewing its plots:

1. **Missingness silently coded as REF.** The original loader only used
   `var_pa` (ALT-carrier), never `var_called` (the called mask) -- so a
   missing genotype and a true REF call were indistinguishable, for both the
   anchor (SV/indel) and the candidate SNP. In arch3, panel SV records averaged ~60%
   missing (`panel_stats_arch3.ipynb` &sect;5), and missingness is strongly
   cohort-correlated (long-read vs short-read), so jointly-missing founders
   could inflate apparent agreement.
2. **No MAC floor.** 53.5% of SVs are singletons (MAC=1) -- a singleton
   anchor can register a spurious r&sup2;=1 "tag" against any other marker
   private to the exact same one founder, a small-N coincidence, not real LD.

Confirmed empirically that the GrENE-net short-read VCF has **zero missing
genotypes** (sampled ~2M GT calls), so only the new-panel side needed
masking. Fixed in `analysis/grenenet_selection/r3_persite_gwas/build_tagging_masked.py`: proper
pairwise-complete masked r&sup2; (vectorized via matrix-vector products, not a
per-SNP loop) + a configurable MAC floor (default &ge;2, i.e. drop singletons)
applied to both the anchor and every candidate SNP. Extended to **indels**
(not just SVs), and every anchor's own `ac`/`an`/`maf` is stored, so the
missingness-filter and MAF-filter sensitivity plots below are computed
post-hoc from one set of `--mac-floor 2` runs -- no separate compute per filter.
""".replace("@PANEL@", lib.PANEL).replace("@VSUF@", lib.VSUF)

code_load = r"""
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

V2 = "@V2@"
PLOTDIR = "@GEA@/notebooks/plots@VSUF@"
VSUF = "@VSUF@"
CHROMS = ["Chr1", "Chr2", "Chr3", "Chr4", "Chr5"]
NF = @NF@          # founders in the panel

sns.set_theme(style="whitegrid")
plt.rcParams.update({"figure.dpi": 110})

CLASS_ORDER = ["SV", "indel"]
ACCENT = "#2a78d6"   # arch3 panel SNPs
BASE   = "#7f8da6"   # GrENE-net short-read SNPs
INK_MUTED = "#898781"

frames = []
# SV anchors are Truvari EVENTS (project rule since 2026-10-01; build_tagging_events.py); short indels stay records.
for cls_key, cls_label in [("svevent", "SV"), ("indel", "indel")]:
    for chrom in CHROMS:
        zp = np.load(f"{V2}/tagging_{cls_key}_panel_{chrom}.npz", allow_pickle=True)
        zs = np.load(f"{V2}/tagging_{cls_key}_shortread_{chrom}.npz", allow_pickle=True)
        # panel SNPs restricted to call rate >= 90% (the stringent setting: anchors AND tagging SNPs well called)
        z9 = np.load(f"{V2}/tagging_{cls_key}_panel_snpcr90_{chrom}.npz", allow_pickle=True)
        assert len(zp["pos"]) > 0 and np.array_equal(zp["pos"], zs["pos"]) and np.array_equal(zp["pos"], z9["pos"])   # same anchors, same order
        frames.append(pd.DataFrame({
            "cls": cls_label, "chrom": chrom, "pos": zp["pos"], "size": zp["size"],
            "ac": zp["ac"], "an": zp["an"], "maf": zp["maf"],
            "r2_panel": zp["best_r2"], "r2_shortread": zs["best_r2"], "r2_panel_snpcr90": z9["best_r2"],
        }))
df = pd.concat(frames, ignore_index=True)
df["miss_pct"] = 100 * (1 - df.an / NF)
df["callrate"] = 100 * df.an / NF
df["mac"] = np.minimum(df.ac, df.an - df.ac)

print(f"{len(df):,} anchors genome-wide (MAC>=2): SV EVENTS and indel records")
print(df.cls.value_counts().rename("n"))
print(f"\nmedian anchor missingness: SV {df.loc[df.cls=='SV','miss_pct'].median():.1f}%, "
      f"indel {df.loc[df.cls=='indel','miss_pct'].median():.1f}%")
""".replace("@V2@", V2).replace("@GEA@", lib.GEA).replace("@VSUF@", lib.VSUF).replace("@NF@", str(NF))

code_paper = r"""
# Paper figure, exported to paper_figures/sv_indel_tagging_masked/. Style and rules: paper_style.py, paper_figures/CONVENTIONS.md.
# Two anchor filters: relaxed = MAC >= 2 and call rate >= 50% (testability needs int(0.5 * 231) = 115 jointly called founders,
# so a few anchors called in 115 founders are testable but dropped here); stringent = MAC >= 12 (~ MAF >= 0.05)
# and call rate >= 90%, with the tagging panel SNPs ALSO called in >= 90% of founders (r2_panel_snpcr90): otherwise a well-called
# anchor can reach r2 = 1 against a SNP compared on far fewer founders. Short-read SNPs are fully called.
# The production GEA set (MAC ~12, call rate >= 50%) lies between them (filter panel, section 3b).
# Survival over TESTABLE anchors (best r2 defined), per SNP source; best SNP within +-50 kb.
import sys
sys.path.insert(0, "@GEA@/genes/convergence"); sys.path.insert(0, "@GEA@/notebooks")
import plot_theme as TH, paper_style as PS
from matplotlib.lines import Line2D
SRC = {"r2_panel": ("New panel SNPs", TH.GREENS[2]), "r2_shortread": ("Short-read SNPs", "0.55")}
FILT = {"relaxed": (2, 50, "-", "MAC at least 2, call rate at least 50%"),
        "stringent": (12, 90, (0, (3, 2)), "MAC at least 12, call rate at least 90%")}
PANEL_COL = {"relaxed": "r2_panel", "stringent": "r2_panel_snpcr90"}
YLAB = {"SV": "SV events with best $r^2$ of x or more", "indel": "Short variants with best $r^2$ of x or more"}
xs = np.linspace(0, 1, 2001)
surv = lambda v: (v.size - np.searchsorted(np.sort(v), xs, "left")) / v.size     # exact P(best r2 >= x)
with PS.style():
    fig, axes = plt.subplots(1, 2, figsize=(PS.FULL_W, 2.6), sharey=True, gridspec_kw=dict(wspace=0.3))
    for ax, cl in zip(axes, CLASS_ORDER):
        for name, (mac, cr, ls, _) in FILT.items():
            sub = df[(df.cls == cl) & (df.mac >= mac) & (df.callrate >= cr)]
            for col, (lab, colr) in SRC.items():
                v = sub[PANEL_COL[name] if col == "r2_panel" else col].dropna().values
                ax.plot(xs, surv(v), color=colr, ls=ls, lw=PS.LW, solid_joinstyle="miter")
        ax.set_xlim(0, 1); ax.set_ylim(0, 1.02); ax.set_xlabel("$r^2$ threshold (x)"); ax.set_ylabel(YLAB[cl])
    axes[1].tick_params(labelleft=True)
    axes[0].legend(handles=[Line2D([], [], color=c, lw=PS.LW, label=l) for l, c in SRC.values()] +
                           [Line2D([], [], color="0.3", lw=PS.LW, ls=ls, label=lab) for _, _, ls, lab in FILT.values()],
                   loc="lower left")
    PS.panel(axes[0], "A"); PS.panel(axes[1], "B")
    PS.save(fig, "@FIG_DIR@", "snp_tagging"); plt.show()
print("panel version:", "@PANEL@")
for cl in CLASS_ORDER:
    for name, (mac, cr, _, _) in FILT.items():
        sub = df[(df.cls == cl) & (df.mac >= mac) & (df.callrate >= cr)]
        cc = {"r2_panel": PANEL_COL[name], "r2_shortread": "r2_shortread"}
        print(cl, name, f"n={len(sub):,}", {SRC[c][0]: f"{100*(sub[cc[c]].dropna() >= 0.95).mean():.0f}% at r2>=0.95 "
              f"(r2=1: {100*(sub[cc[c]].dropna() >= 0.9999).mean():.0f}%; testable {sub[cc[c]].notna().sum():,})" for c in SRC})
""".replace("@GEA@", lib.GEA).replace("@PANEL@", lib.PANEL).replace("@FIG_DIR@", FIG_DIR)

code_headline = r"""
# 1. Corrected headline tagging rate, SV vs indel, panel vs shortread
# (compare to the OLD buggy numbers, computed without masking/MAC-floor: SV panel/shortread
#  85.8%/47.4% at r2>0.8 -- see sv_snp_ld_tagging.ipynb, now archived/superseded)
rows = []
for cl in CLASS_ORDER:
    sub = df[df.cls == cl]
    for mode, col in [("panel", "r2_panel"), ("shortread", "r2_shortread")]:
        for t in (0.2, 0.5, 0.8, 0.95):
            rows.append({"cls": cl, "snp_source": mode, "threshold": t, "pct": 100*(sub[col].dropna() > t).mean(),
                         "pct_all": 100*(sub[col] > t).mean()})
headline = pd.DataFrame(rows)
print("% of TESTABLE anchors (best r2 defined: a SNP in the window with >= 50% of founders jointly called) with r2 > t")
print(headline.pivot_table(index=["cls", "snp_source"], columns="threshold", values="pct").round(1))
print("\nsame, but untestable anchors counted as untagged (denominator = all MAC>=2 anchors)")
print(headline.pivot_table(index=["cls", "snp_source"], columns="threshold", values="pct_all").round(1))
print("\nuntestable anchors (%):", {cl: round(100*df[df.cls==cl].r2_panel.isna().mean(), 1) for cl in CLASS_ORDER}, "(panel SNPs)")

fig, axes = plt.subplots(1, 2, figsize=(13, 4.8), sharey=True)
xs = np.linspace(0, 1, 201)
for ax, cl in zip(axes, CLASS_ORDER):
    sub = df[df.cls == cl]
    _p, _s = sub.r2_panel.dropna(), sub.r2_shortread.dropna()          # testable anchors, per SNP source
    surv_panel = np.array([(_p >= x).mean() for x in xs])
    surv_short = np.array([(_s >= x).mean() for x in xs])
    ax.plot(xs, surv_panel, color=ACCENT, lw=2, label="new panel SNPs")
    ax.fill_between(xs, surv_panel, color=ACCENT, alpha=0.10)
    ax.plot(xs, surv_short, color=BASE, lw=2, label="GrENE-net short-read SNPs")
    ax.fill_between(xs, surv_short, color=BASE, alpha=0.10)
    for t in (0.2, 0.5, 0.8, 0.95):
        ax.axvline(t, color=INK_MUTED, lw=0.8, ls=(0, (3, 3)))
        jp = np.argmin(np.abs(xs - t)); js = jp
        ax.annotate(f"{100*surv_panel[jp]:.0f}%", (t, surv_panel[jp]), xytext=(4, 6),
                    textcoords="offset points", fontsize=8, color=ACCENT, fontweight="bold")
        ax.annotate(f"{100*surv_short[js]:.0f}%", (t, surv_short[js]), xytext=(4, -10),
                    textcoords="offset points", fontsize=8, color=BASE, fontweight="bold")
    ax.annotate(cl, xy=(0.05, 0.08), xycoords="axes fraction", fontweight="bold")
    ax.set_xlabel("r² threshold x")
    ax.grid(axis="x", visible=False)
axes[0].set_ylabel("fraction of testable anchors with best r² ≥ x")
axes[0].legend(frameon=False, loc="upper right", fontsize=9)
plt.tight_layout(); plt.savefig(f"{PLOTDIR}/tagging_01_survival_curve.png", dpi=150, bbox_inches="tight"); plt.show()
"""

code_missfilter = r"""
# 2. Call-rate filter on the anchor, one line per MAF floor. SV anchors are EVENTS (call = union of members).
# Base = MAC>=2 (compute-time floor). MAF floor = min(ac, an-ac)/an on the anchor's called founders.
# call rate = % of the 231 founders called at the anchor. A NaN best r2 (no testable SNP / < 50% jointly called)
# is EXCLUDED from the denominator here: anchors with < 50% call rate cannot be tested, so counting them as
# "untagged" would make any call-rate filter look like an improvement by construction.
CALL = [0, 50, 70, 90]                       # min call rate (%)
MAFS = [(0.0, "MAC≥2 only"), (0.01, "MAF≥0.01"), (0.05, "MAF≥0.05"), (0.10, "MAF≥0.10")]
MAFCOL = dict(zip([m for m, _ in MAFS], ["#BFBFBF", "#8CC98C", "#3F9B49", "#1B5E20"]))
rows = []
for cl in CLASS_ORDER:
    for mode, col in [("panel", "r2_panel"), ("shortread", "r2_shortread")]:
        sub = df[df.cls == cl]
        for maf_f, _ in MAFS:
            for cr in CALL:
                keep = sub[(sub.maf >= maf_f) & (sub.callrate >= cr)]
                rows.append({"cls": cl, "snp_source": mode, "maf_floor": maf_f, "min_callrate": cr,
                             "pct_tagged": 100*(keep[col].dropna() > 0.8).mean() if keep[col].notna().any() else np.nan,
                             "n": len(keep), "n_testable": int(keep[col].notna().sum())})
filt = pd.DataFrame(rows)

fig, axes = plt.subplots(2, 2, figsize=(11, 7.6), sharey=True, sharex=True)
for i, mode in enumerate(["panel", "shortread"]):
    for j, cl in enumerate(CLASS_ORDER):
        ax = axes[i, j]
        for maf_f, lab in MAFS:
            sub = filt[(filt.cls == cl) & (filt.snp_source == mode) & (filt.maf_floor == maf_f)].sort_values("min_callrate")
            ax.plot(sub.min_callrate, sub.pct_tagged, "-o", color=MAFCOL[maf_f], lw=2, ms=5, label=lab)
        ax.annotate(f"{cl} ({'events' if cl == 'SV' else 'records'}), {mode} SNPs", xy=(0.03, 0.92), xycoords="axes fraction")
        ax.grid(axis="x", visible=False); ax.set_xticks(CALL)
axes[1, 0].set_xlabel("minimum anchor call rate (%)"); axes[1, 1].set_xlabel("minimum anchor call rate (%)")
axes[0, 0].set_ylabel("% of testable anchors with r² > 0.8"); axes[1, 0].set_ylabel("% of testable anchors with r² > 0.8")
axes[0, 0].legend(frameon=False, loc="lower right", fontsize=9)
plt.tight_layout(); plt.savefig(f"{PLOTDIR}/tagging_02_callrate_by_maf.png", dpi=150, bbox_inches="tight"); plt.show()
print("anchors kept (SV events), rows = MAF floor, columns = min call rate %")
print(filt[(filt.cls == "SV") & (filt.snp_source == "panel")].pivot_table(index="maf_floor", columns="min_callrate", values="n").astype(int))
print("\nof which testable (panel SNPs)")
print(filt[(filt.cls == "SV") & (filt.snp_source == "panel")].pivot_table(index="maf_floor", columns="min_callrate", values="n_testable").astype(int))
print("\n% of testable anchors tagged (r2>0.8), SV events, new panel SNPs")
print(filt[(filt.cls == "SV") & (filt.snp_source == "panel")].pivot_table(index="maf_floor", columns="min_callrate", values="pct_tagged").round(1))
print("\n% of testable anchors tagged (r2>0.8), SV events, short-read SNPs")
print(filt[(filt.cls == "SV") & (filt.snp_source == "shortread")].pivot_table(index="maf_floor", columns="min_callrate", values="pct_tagged").round(1))
"""

code_maffilter = r"""
# 3. The same grid transposed: x = MAF floor on the anchor, one line per call-rate floor.
fig, axes = plt.subplots(2, 2, figsize=(11, 7.6), sharey=True, sharex=True)
CRCOL = dict(zip(CALL, ["#BFBFBF", "#8CC98C", "#3F9B49", "#1B5E20"]))
for i, mode in enumerate(["panel", "shortread"]):
    for j, cl in enumerate(CLASS_ORDER):
        ax = axes[i, j]
        for cr in CALL:
            sub = filt[(filt.cls == cl) & (filt.snp_source == mode) & (filt.min_callrate == cr)].sort_values("maf_floor")
            ax.plot(sub.maf_floor, sub.pct_tagged, "-o", color=CRCOL[cr], lw=2, ms=5, label=("no call-rate filter" if cr == 0 else f"call rate ≥{cr}%"))
        ax.annotate(f"{cl} ({'events' if cl == 'SV' else 'records'}), {mode} SNPs", xy=(0.03, 0.92), xycoords="axes fraction")
        ax.grid(axis="x", visible=False); ax.set_xticks([m for m, _ in MAFS]); ax.set_xticklabels(["MAC≥2", "0.01", "0.05", "0.10"])
axes[1, 0].set_xlabel("minimum anchor MAF"); axes[1, 1].set_xlabel("minimum anchor MAF")
axes[0, 0].set_ylabel("% of testable anchors with r² > 0.8"); axes[1, 0].set_ylabel("% of testable anchors with r² > 0.8")
axes[0, 0].legend(frameon=False, loc="lower right", fontsize=9)
plt.tight_layout(); plt.savefig(f"{PLOTDIR}/tagging_03_maf_by_callrate.png", dpi=150, bbox_inches="tight"); plt.show()
"""

code_filter_panel = r"""
# 3b. Filter panel: does the survival curve change with the anchor filters? Rows = filter, columns = SV events | indels.
# MAC = min(alt count, called count - alt count) of the anchor; call rate = % of the 231 founders called at the anchor.
# Anchors and candidate SNPs were computed with MAC >= 2. Curves are over TESTABLE anchors (best r2 defined), per SNP source;
# n = anchors kept; testable anchors for panel SNPs / short-read SNPs.
FP_ROWS = [("MAC ≥ 2, call rate ≥ 50%", lambda d: d[(d.mac >= 2) & (d.callrate >= 50)]),
           ("MAC ≥ 12, call rate ≥ 50%", lambda d: d[(d.mac >= 12) & (d.callrate >= 50)]),
           ("MAC ≥ 12, call rate ≥ 90%", lambda d: d[(d.mac >= 12) & (d.callrate >= 90)])]
xs = np.linspace(0, 1, 201)
fig, axes = plt.subplots(len(FP_ROWS), 2, figsize=(11.5, 11), sharex=True, sharey=True)
fp_rows = []
for i, (lab, fn) in enumerate(FP_ROWS):
    for j, cl in enumerate(CLASS_ORDER):
        ax = axes[i, j]; sub = fn(df[df.cls == cl])
        _p, _s = sub.r2_panel.dropna(), sub.r2_shortread.dropna()
        sp_ = np.array([(_p >= x).mean() for x in xs]); ss_ = np.array([(_s >= x).mean() for x in xs])
        ax.plot(xs, sp_, color=ACCENT, lw=2, label="new panel SNPs"); ax.fill_between(xs, sp_, color=ACCENT, alpha=0.10)
        ax.plot(xs, ss_, color=BASE, lw=2, label="GrENE-net short-read SNPs"); ax.fill_between(xs, ss_, color=BASE, alpha=0.10)
        for t in (0.2, 0.5, 0.8, 0.95):
            ax.axvline(t, color=INK_MUTED, lw=0.8, ls=(0, (3, 3))); k = np.argmin(np.abs(xs - t))
            ax.annotate(f"{100*sp_[k]:.0f}%", (t, sp_[k]), xytext=(4, 6), textcoords="offset points", fontsize=8, color=ACCENT, fontweight="bold")
            ax.annotate(f"{100*ss_[k]:.0f}%", (t, ss_[k]), xytext=(4, -10), textcoords="offset points", fontsize=8, color=BASE, fontweight="bold")
        ax.set_xlabel(f"r² threshold x  ({cl}{' events' if cl == 'SV' else ' records'}, n={len(sub):,} kept; {len(_p):,} / {len(_s):,} testable)", fontsize=8.5)
        ax.grid(axis="x", visible=False)
        for t, nm in ((0.8, "p80"), (0.95, "p95")): pass
        fp_rows.append({"row": lab.replace("\n", " "), "cls": cl, "n_kept": len(sub), "testable_panel": len(_p), "testable_short": len(_s),
                        "panel>0.5": 100*(_p > 0.5).mean(), "panel>0.8": 100*(_p > 0.8).mean(), "panel>0.95": 100*(_p > 0.95).mean(),
                        "short>0.5": 100*(_s > 0.5).mean(), "short>0.8": 100*(_s > 0.8).mean(), "short>0.95": 100*(_s > 0.95).mean()})
    axes[i, 0].set_ylabel(f"{lab}\n\nfraction of testable anchors with best r² ≥ x", fontsize=9)
handles, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc="upper center", ncol=2, frameon=False, fontsize=10, bbox_to_anchor=(0.5, 1.0))
plt.tight_layout(rect=(0, 0, 1, 0.975)); plt.savefig(f"{PLOTDIR}/tagging_06_filter_panel_events.png", dpi=150, bbox_inches="tight"); plt.show()
pd.DataFrame(fp_rows).set_index(["row", "cls"]).round(1)
"""

code_lr78 = r"""
# 3c. Check: the same tagging comparison within the 78 long-read founders only. Their genotypes come from their own
# assemblies, so panel SNPs and SVs are NOT genotyped jointly through PanGenie path choice. If the new-panel advantage
# (and its excess of r2 = 1) holds here, it is not a product of joint genotyping in the 153 short-read founders.
# Data: build_tagging_{events,masked}.py --founder-list longread_founders_78.txt (MAC, call rate, r2 all within the 78).
# Filters scaled to 78 founders: relaxed MAC >= 2, call rate >= 50%; stringent MAC >= 4 (~ MAF >= 0.05), call rate >= 90%
# with the panel SNPs also called in >= 90%.
NLR = @NLR@          # long-read founders
fr = []
for cls_key, cls_label in [("svevent", "SV"), ("indel", "indel")]:
    for chrom in CHROMS:
        zp = np.load(f"{V2}/tagging_{cls_key}_panel_lr78_{chrom}.npz"); zs = np.load(f"{V2}/tagging_{cls_key}_shortread_lr78_{chrom}.npz")
        z9 = np.load(f"{V2}/tagging_{cls_key}_panel_snpcr90_lr78_{chrom}.npz")
        assert np.array_equal(zp["pos"], zs["pos"]) and np.array_equal(zp["pos"], z9["pos"])
        fr.append(pd.DataFrame({"cls": cls_label, "ac": zp["ac"], "an": zp["an"], "r2_panel": zp["best_r2"],
                                "r2_shortread": zs["best_r2"], "r2_panel_snpcr90": z9["best_r2"]}))
lr = pd.concat(fr, ignore_index=True)
lr["mac"] = np.minimum(lr.ac, lr.an - lr.ac); lr["callrate"] = 100 * lr.an / NLR
FILT_LR = {"relaxed": (2, 50, "-", "MAC ≥ 2, call rate ≥ 50%"), "stringent": (4, 90, (0, (3, 2)), "MAC ≥ 4, call rate ≥ 90%")}
PCOL = {"relaxed": "r2_panel", "stringent": "r2_panel_snpcr90"}
xs = np.linspace(0, 1, 2001); surv = lambda v: (v.size - np.searchsorted(np.sort(v), xs, "left")) / v.size
rows = []
with PS.style():
    fig, axes = plt.subplots(1, 2, figsize=(PS.FULL_W, 2.6), sharey=True, gridspec_kw=dict(wspace=0.3))
    for ax, cl in zip(axes, CLASS_ORDER):
        for name, (mac, cr, ls, _) in FILT_LR.items():
            sub = lr[(lr.cls == cl) & (lr.mac >= mac) & (lr.callrate >= cr)]
            for col, (lab, colr) in SRC.items():
                v = sub[PCOL[name] if col == "r2_panel" else col].dropna().values
                ax.plot(xs, surv(v), color=colr, ls=ls, lw=PS.LW)
                rows.append({"founders": "78 long-read", "cls": cl, "filter": name, "SNPs": lab, "n": v.size,
                             "r2>=0.8 %": 100 * (v >= 0.8).mean(), "r2>=0.95 %": 100 * (v >= 0.95).mean(), "r2=1 %": 100 * (v >= 0.9999).mean()})
        ax.set_xlim(0, 1); ax.set_ylim(0, 1.02); ax.set_xlabel("r² threshold (x)")
        ax.set_ylabel(("SV events" if cl == "SV" else "short variants") + " with best r² ≥ x")
    axes[1].tick_params(labelleft=True)
    axes[0].legend(handles=[Line2D([], [], color=c, lw=PS.LW, label=l) for l, c in SRC.values()] +
                           [Line2D([], [], color="0.3", lw=PS.LW, ls=ls, label=lab) for _, _, ls, lab in FILT_LR.values()], loc="lower left")
    PS.panel(axes[0], "A"); PS.panel(axes[1], "B"); plt.show()
# the same numbers on all 231 founders (paper figure), for comparison
for cl in CLASS_ORDER:
    for name, (mac, cr, _, _) in FILT.items():
        sub = df[(df.cls == cl) & (df.mac >= mac) & (df.callrate >= cr)]
        for col, (lab, _) in SRC.items():
            v = sub[PANEL_COL[name] if col == "r2_panel" else col].dropna().values
            rows.append({"founders": "all 231", "cls": cl, "filter": name, "SNPs": lab, "n": v.size,
                         "r2>=0.8 %": 100 * (v >= 0.8).mean(), "r2>=0.95 %": 100 * (v >= 0.95).mean(), "r2=1 %": 100 * (v >= 0.9999).mean()})
pd.DataFrame(rows).set_index(["cls", "filter", "SNPs", "founders"]).sort_index().round(1)
""".replace("@NLR@", str(NLR))

code_dist = r"""
# 4. Distribution of best r2, SV vs indel, panel vs shortread
fig, axes = plt.subplots(1, 2, figsize=(13, 4.8), sharey=True)
bins = np.linspace(0, 1, 41)
for ax, cl in zip(axes, CLASS_ORDER):
    sub = df[df.cls == cl]
    ax.hist(sub.r2_panel.dropna(), bins=bins, color=ACCENT, alpha=0.85, density=True, label="new panel SNPs")
    ax.hist(sub.r2_shortread.dropna(), bins=bins, color=BASE, alpha=0.55, density=True, label="GrENE-net short-read SNPs")
    ax.annotate(cl, xy=(0.92, 0.92), xycoords="axes fraction", ha="right", fontweight="bold")
    ax.set_xlabel("best r² to nearest SNP (±50kb)")
    ax.grid(axis="x", visible=False)
axes[0].set_ylabel("density")
axes[0].legend(frameon=False, loc="upper right", fontsize=9)
plt.tight_layout(); plt.savefig(f"{PLOTDIR}/tagging_04_r2_distribution.png", dpi=150, bbox_inches="tight"); plt.show()
"""

code_paired = r"""
# 5. Paired per-anchor comparison: same anchor, panel r2 vs shortread r2
fig, axes = plt.subplots(1, 2, figsize=(11.5, 5.6))
for ax, cl in zip(axes, CLASS_ORDER):
    sub = df[df.cls == cl]
    hb = ax.hexbin(sub.r2_shortread, sub.r2_panel, gridsize=45, mincnt=1,
                    cmap="Blues", bins="log", extent=(0, 1, 0, 1))
    ax.plot([0, 1], [0, 1], color=INK_MUTED, lw=1, ls=(0, (3, 3)))
    ax.set_xlabel("best r² vs GrENE-net short-read SNPs")
    ax.annotate(cl, xy=(0.05, 0.92), xycoords="axes fraction", fontweight="bold")
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_aspect("equal")
    ax.grid(visible=False)
    fig.colorbar(hb, ax=ax, label="anchors (log count)", shrink=0.8)
axes[0].set_ylabel("best r² vs new panel SNPs")
plt.tight_layout(); plt.savefig(f"{PLOTDIR}/tagging_05_paired.png", dpi=150, bbox_inches="tight"); plt.show()

for cl in CLASS_ORDER:
    sub = df[df.cls == cl]
    n_gain = int(((sub.r2_panel > 0.8) & (sub.r2_shortread <= 0.8)).sum())
    print(f"{cl}: {n_gain:,} of {len(sub):,} ({100*n_gain/len(sub):.1f}%) cross r²>0.8 with new-panel SNPs "
          f"but NOT with GrENE-net short-read SNPs alone")
"""

md_close = r"""## Takeaways

All numbers are computed in the cells above; the filter-grid tables in &sect;2 give the tagging rate at r&sup2;&gt;0.8 for every combination. SV = events, indel = records.
"""

cells = [
    nbf.v4.new_markdown_cell(md_intro),
    nbf.v4.new_code_cell(code_load.strip()),
    nbf.v4.new_markdown_cell("## Paper figure\n\nThe figure planned for the paper, in the paper style (`paper_style.py`, `paper_figures/CONVENTIONS.md`). "
                             "Exported to `paper_figures/sv_indel_tagging_masked/snp_tagging.{pdf,png}`. Everything after this section is the working analysis.\n\n"
                             "Fraction of anchors (A: SV events, B: short variants ≤ 50 bp) whose best SNP within ±50 kb reaches r² ≥ x, "
                             "for new-panel SNPs vs GrENE-net short-read SNPs. Solid = MAC ≥ 2 and call rate ≥ 50% (all testable anchors); "
                             "dashed = MAC ≥ 12 and call rate ≥ 90%, with the tagging new-panel SNPs also called in ≥ 90% of founders (stringent)."),
    nbf.v4.new_code_cell(code_paper.strip()),
    nbf.v4.new_markdown_cell("## 1. Corrected headline tagging rate (survival curve)"),
    nbf.v4.new_code_cell(code_headline.strip()),
    nbf.v4.new_markdown_cell("## 2. Missingness-filter sensitivity"),
    nbf.v4.new_code_cell(code_missfilter.strip()),
    nbf.v4.new_markdown_cell("## 3. MAF/MAC-filter sensitivity"),
    nbf.v4.new_code_cell(code_maffilter.strip()),
    nbf.v4.new_markdown_cell("## 3b. Filter panel: does the survival curve change?"),
    nbf.v4.new_code_cell(code_filter_panel.strip()),
    nbf.v4.new_markdown_cell("## 3c. Check: tagging within the 78 long-read founders\n\n"
                             "For the 153 short-read founders, PanGenie genotypes the SVs and the new-panel SNPs jointly, from one path "
                             "choice through the graph, so nearby variants can agree because they were genotyped together. The 78 long-read "
                             "founders are genotyped from their own assemblies. Same comparison, restricted to them (MAC, call rate and r² "
                             "all computed within the 78). Not a paper figure."),
    nbf.v4.new_code_cell(code_lr78.strip()),
    nbf.v4.new_markdown_cell("## 4. Distribution of best r²"),
    nbf.v4.new_code_cell(code_dist.strip()),
    nbf.v4.new_markdown_cell("## 5. Paired per-anchor comparison"),
    nbf.v4.new_code_cell(code_paired.strip()),
    nbf.v4.new_markdown_cell(md_close),
]
nb = nbf.v4.new_notebook(cells=cells, metadata={"kernelspec":
        {"name": "python3", "display_name": "Python 3"}})

if __name__ == "__main__":
    os.makedirs(NBDIR, exist_ok=True)
    ep = ExecutePreprocessor(timeout=1800, kernel_name="python3", startup_timeout=180)
    ep.preprocess(nb, {"metadata": {"path": NBDIR}})
    with open(OUT, "w") as f:
        nbf.write(nb, f)
    print("wrote + executed", OUT)
