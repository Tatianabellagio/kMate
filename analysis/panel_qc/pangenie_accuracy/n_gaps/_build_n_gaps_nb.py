#!/usr/bin/env python
"""Build + execute notebooks/panel_description/pangenie_n_gaps_flc.ipynb: assembly gaps (N) in the pangenome, what they do
to the 231-founder panel, FLC as the worked example, and the precision cost of the two panel fixes.

Inputs: results/ of n_gaps_data.py (run.sh builds them). No chart titles (project convention). Env: basic.
Usage: python _build_n_gaps_nb.py
"""
import os
import nbformat as nbf
from nbformat.v4 import new_notebook, new_markdown_cell, new_code_cell
from nbconvert.preprocessors import ExecutePreprocessor

HERE = os.path.dirname(os.path.abspath(__file__))
PROJ = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
NBDIR = f"{PROJ}/analysis/grenenet_selection/notebooks/panel_description"
OUT = f"{NBDIR}/pangenie_n_gaps_flc.ipynb"
C = []
md = lambda s: C.append(new_markdown_cell(s))      # noqa: E731
co = lambda s: C.append(new_code_cell(s))          # noqa: E731

md(r"""# Assembly gaps (N) in the pangenome, the panel, and FLC

The 231-founder panel takes the genotypes of **78 founders from their own long-read assemblies** and of
**153 founders from short reads, genotyped by PanGenie** against the 135-assembly pangenome graph. This notebook
follows one source of missing and wrong genotypes from the assemblies to the panel: **N in the assemblies**.

**What an N is.** The long-read assemblies are scaffolds: contigs placed in order with the unknown gap between two
contigs written as a run of N (most scaffolders write exactly 100). A single N is an ambiguous base. Minigraph-Cactus
keeps each assembly's sequence as it is, so a bubble whose path for one assembly crosses a gap has an allele that
contains N.

**What the N does, three ways.**
1. **PanGenie skips the whole bubble** when any allele contains N (its index log: *alleles contain undefined
   nucleotides*). None of the 153 short-read founders gets a genotype anywhere in that bubble, however many other
   alleles it has. These are the largest, most complex bubbles of the genome. FLC is one of them.
2. **The long-read side records gap alleles as variants.** A handful of panel records contain N in REF or ALT.
3. **A founder whose own allele crosses a gap is recorded as REF** at every other variant of that bubble, although its
   assembly does not resolve that sequence.

**Two fixes were tested on Chr5** (scripts in `analysis/panel_qc/pangenie_accuracy/n_gaps/test_pipeline/`):
- **fix 1**: `panel/arch3/transfer_id_annotation.py` drops every PanGenie record whose REF string differs from the
  catalogue's; for ~2,500 bubbles per chromosome the only difference is a base shared by REF and every ALT that
  `bcftools merge` trimmed, so the panel loses PanGenie's genotypes there. Not N-related, but it is the other half of
  the "no short-read genotype" records and is scored alongside.
- **fix 2**: drop only the N-containing alleles from PanGenie's input (their haplotypes set to missing) and re-genotype,
  so PanGenie genotypes the bubble's other alleles.

**Precision first.** A missing genotype loses power; a wrong one makes spurious results. Each fix is judged by the
**precision** of the genotypes it adds, scored by **true leave-one-out**: a long-read founder's assembly is removed from
the graph, the founder is genotyped by PanGenie from its own short reads, and the calls are compared with its
assembly, in the panel's arch3 atomic-variant space, with production QC (GQ < 20 → missing, het → missing).
**precision** = share of PanGenie's carrier calls the assembly confirms; **recall** = share of the assembly's
variants PanGenie calls.

**N-aware truth (audit).** Where the scored founder's *own* assembly allele contains N, its truth for that bubble is
unknown, not REF; those variants are left out of scoring. Without this, a correct PanGenie call next to a gap in the
truth assembly would count as a false positive. The section "Audit" shows how much this changes.""")

co(r"""import os, glob
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
plt.rcParams.update({"figure.dpi": 110, "font.size": 9, "axes.linewidth": 0.6,
                     "axes.spines.top": False, "axes.spines.right": False})
def _root(d=None):
    d = os.path.abspath(d or os.getcwd())
    while d != os.path.dirname(d):
        if os.path.isdir(os.path.join(d, "panel", "arch3")) and os.path.isdir(os.path.join(d, "analysis")):
            return d
        d = os.path.dirname(d)
    raise RuntimeError("no kmate root above " + os.getcwd())
P = _root()
R = f"{P}/analysis/panel_qc/pangenie_accuracy/n_gaps/results"
PLOTS = f"{P}/analysis/grenenet_selection/notebooks/plots/pangenie_n_gaps_flc"
os.makedirs(PLOTS, exist_ok=True)
# colours (validated categorical slots 1-3; aqua < 3:1 contrast -> every chart that uses it is labelled + tabled)
COL = {"rest": "#2a78d6", "N bubbles": "#eb6834", "fix-1 bubbles": "#1baf7a"}
GREY, INK, MUTED = "#8a8986", "#0b0b0b", "#52514e"
PANEL_COL = {"production": "#b9d3f2", "fix 1": "#6aa3e6", "fix 1 + 2": "#1f5aa6"}      # one hue, light -> dark (ordered states)
CLS = ["SNP", "small", "sv_50_500", "sv_500_5k", "sv_5k"]
CLS_LAB = {"SNP": "SNP", "small": "short\nvariant", "sv_50_500": "SV\n50-500 bp", "sv_500_5k": "SV\n0.5-5 kb", "sv_5k": "SV\n> 5 kb"}
def pr(df, by):
    g = df.groupby(by, sort=False)[["truth", "tp", "fp"]].sum()
    g["precision"] = g.tp / (g.tp + g.fp); g["recall"] = g.tp / g.truth; g["calls"] = g.tp + g.fp
    return g""")

# ---------------------------------------------------------------------------------------------------------------------
md(r"""## 1. What the N are, and where they sit

Every bubble of the pangenome VCF (PanGenie's input) with an N in any allele. "N bubble" below means a bubble PanGenie's
index skipped for it (an ALT with N): on every chromosome that is exactly the set the PanGenie log lists. A few more
bubbles have N in the **REF** (TAIR10 itself has N there); PanGenie genotypes those, and they only matter for the truth
of founders that carry that REF.""")
co(r"""B = pd.read_csv(f"{R}/n_bubbles.csv")
assert ((B.n_alts_with_N > 0) & ~B.ref_has_N).eq(B.pangenie_skipped & ~B.ref_has_N).all(), "N-ALT bubble not skipped by PanGenie"
alt_n = B[B.n_alts_with_N > 0]
T1 = pd.DataFrame({
    "N bubbles (PanGenie skipped)": alt_n.groupby("chrom").size(),
    "atomic variants inside": alt_n.groupby("chrom").n_atomic.sum(),
    "ALT alleles with N": alt_n.groupby("chrom").n_alts_with_N.sum(),
    "of all ALT alleles there": alt_n.groupby("chrom").n_alts.sum(),
    "REF-N bubbles (genotyped)": B[B.ref_has_N & (B.n_alts_with_N == 0)].groupby("chrom").size()}).fillna(0).astype(int)
T1.loc["total"] = T1.sum()
T1["share of ALTs with N"] = (T1["ALT alleles with N"] / T1["of all ALT alleles there"]).map("{:.1%}".format)
display(T1)
runs = alt_n[["runs_1", "runs_100", "runs_other"]].sum()
print(f"N runs in those alleles: {runs.runs_100} of exactly 100 bp (scaffold gaps), {runs.runs_1} of 1 bp (ambiguous base), "
      f"{runs.runs_other} other lengths")
asm = alt_n.assemblies_with_N.str.split(";").explode()
print(f"assemblies with at least one N allele: {asm.nunique()} of 135; most affected: "
      + ", ".join(f"{a} ({n})" for a, n in asm.value_counts().head(5).items()))""")

co(r"""S = pd.concat(pd.read_csv(f) for f in sorted(glob.glob(f"{R}/bubble_sizes_chr*.csv.gz")))
fig, axs = plt.subplots(1, 3, figsize=(11, 3.1), gridspec_kw=dict(width_ratios=[0.8, 1.2, 1.2]))
a = axs[0]; labels = ["100 bp", "1 bp", "other"]
vals = [runs.runs_100, runs.runs_1, runs.runs_other]
a.bar(labels, vals, color=COL["N bubbles"], width=0.6)
for i, v in enumerate(vals): a.text(i, v, f"{v:,}", ha="center", va="bottom", color=INK, fontsize=8)
a.set_ylabel("N runs in N alleles (Chr1-5)"); a.set_xlabel("N-run length\n(100 = scaffold gap, 1 = ambiguous base)")
order = [("other", "other bubbles", COL["rest"]), ("fix-1 bubble", "fix-1 bubbles", COL["fix-1 bubbles"]),
         ("N bubble (PanGenie skipped)", "N bubbles", COL["N bubbles"])]
for ax, col, xl in ((axs[1], "max_allele_len", "longest allele of the bubble (bp)"), (axs[2], "n_alts", "ALT alleles in the bubble")):
    for g, lab, cc in order:
        x = np.sort(S.loc[S.group == g, col].to_numpy())
        ax.plot(x, 1 - np.arange(len(x)) / len(x), color=cc, lw=2, label=f"{lab} (n = {len(x):,})")
    ax.set_xscale("log"); ax.set_xlabel(xl); ax.set_ylabel("share of bubbles at least this large")
axs[1].legend(frameon=False, fontsize=7.5, loc="upper right", bbox_to_anchor=(1.0, 1.0))
fig.tight_layout(); plt.savefig(f"{PLOTS}/n_runs_and_bubble_size.png", dpi=150, bbox_inches="tight"); plt.show()
med = S.groupby("group")[["max_allele_len", "n_alts"]].median()
display(med.rename(columns={"max_allele_len": "median longest allele (bp)", "n_alts": "median ALT alleles"}))""")
md(r"""**Reading it.** The N are almost all 100-bp scaffold gaps, spread over many assemblies, not a few bad ones. The
bubbles they fall in are the extreme tail of the genome: orders of magnitude longer and with many more alleles than an
ordinary bubble, because scaffold gaps fall where assembly is hardest (repeats, TE clusters, large insertions). The
fix-1 bubbles are also larger than average, which matters for their precision below.""")

# ---------------------------------------------------------------------------------------------------------------------
md(r"""## 2. FLC: one N bubble, end to end

FLC (AT5G10140, Chr5:3,173,497-3,179,448, minus strand; exon 1 at the right) lies entirely inside one bubble that
starts at 3,163,568. Every SV of FLC is in intron 1, which is where the known FLC transposon alleles are.""")
co(r"""A = pd.read_csv(f"{R}/flc_bubble_alleles.csv", dtype={"accession": str})
Rec = pd.read_csv(f"{R}/flc_records.csv"); EX = pd.read_csv(f"{R}/flc_exons.csv")
BUB = B[(B.chrom == 5) & (B.pos == 3163568)].iloc[0]
called = A[A.allele.astype(str) != "."]
print(f"FLC bubble: REF {BUB.ref_len:,} bp, {BUB.n_alts} ALT alleles, {BUB.n_atomic:,} atomic variants; "
      f"{len(called)} of 135 assemblies have an allele, {(called.n_runs > 0).sum()} of them contain N:")
display(called[called.n_runs > 0][["assembly", "accession", "grenenet_long_read", "allele_len", "n_run_starts", "n_run_lengths"]]
        .rename(columns={"n_run_starts": "N at allele position", "n_run_lengths": "N run (bp)"}))""")

co(r"""fig, axs = plt.subplots(2, 1, figsize=(10, 4.6), gridspec_kw=dict(height_ratios=[1, 1.5]), sharex=True)
lo, hi = 3_163_000, 3_183_000
a = axs[0]
a.plot([3_173_497, 3_179_448], [0, 0], color=MUTED, lw=1)                                  # FLC intron line
for s, e in EX.itertuples(index=False): a.add_patch(plt.Rectangle((s, -0.25), e - s, 0.5, color=MUTED))
a.annotate("", xy=(3_172_600, 0), xytext=(3_173_400, 0), arrowprops=dict(arrowstyle="->", color=MUTED, lw=1))
a.text(3_176_400, 0.45, "FLC (exon 1 at right, transcribed leftwards)", ha="center", color=INK, fontsize=8)
a.text(3_177_400, -0.6, "intron 1", ha="center", color=MUTED, fontsize=8)
a.plot([BUB.pos, BUB.pos + BUB.ref_len - 1], [1.2, 1.2], color=COL["N bubbles"], lw=5, solid_capstyle="butt")
a.text(lo + 200, 1.45, f"one bubble, {BUB.ref_len/1e3:.1f} kb REF, {BUB.n_alts} alleles, 2 with N -> skipped by PanGenie",
       color=INK, fontsize=8)
a.set_ylim(-1, 1.9); a.set_yticks([]); a.spines["left"].set_visible(False)
# SV records of the fix 1 + 2 panel: stem height = SV length; colour: in production too (blue) or only after fix 2 (orange)
a = axs[1]
sv = Rec[(Rec.length >= 50)]
prod = set(zip(sv[sv.panel == "production"].pos, sv[sv.panel == "production"].length))
s2 = sv[sv.panel == "fix 1 + 2"].drop_duplicates(["pos", "length"])
for r in s2.itertuples():
    cc = COL["rest"] if (r.pos, r.length) in prod else COL["N bubbles"]
    a.plot([r.pos, r.pos], [0, r.length], color=cc, lw=1.2); a.plot(r.pos, r.length, "o", ms=6, color=cc, mec="white", mew=1)
te_lab = (s2[s2.te_family.notna() & s2.in_gene].assign(te=lambda d: d.te_family.str.partition(" (")[0].str.replace("_AT", "", regex=False).str.replace("_I", "", regex=False))
          .groupby("pos").agg(te=("te", lambda x: " / ".join(dict.fromkeys(x))), length=("length", "max")))
for pos, r in te_lab.iterrows():
    a.text(pos, r.length * 1.15, r.te, rotation=60, fontsize=7, color=INK, ha="left", va="bottom")
a.set_yscale("log"); a.set_ylim(30, 3e5); a.set_ylabel("SV length (bp)"); a.set_xlim(lo, hi)
a.set_xlabel("Chr5 position"); a.ticklabel_format(axis="x", style="plain", useOffset=False)
a.plot([], [], "o", color=COL["rest"], label="SV record in the production panel (long-read genotypes only)")
a.plot([], [], "o", color=COL["N bubbles"], label="SV record only after fix 2 (carried by short-read founders only)")
a.legend(frameon=False, fontsize=7.5, loc="upper left")
fig.tight_layout(); plt.savefig(f"{PLOTS}/flc_locus.png", dpi=150, bbox_inches="tight"); plt.show()""")

co(r"""fig, a = plt.subplots(figsize=(10, 2.6))
c2 = called.sort_values("allele_len").reset_index(drop=True)
gap = c2.n_runs > 0
a.scatter(c2.allele_len[~gap] / 1e3, c2.index[~gap], s=10, color=GREY, label="assembly allele, no N")
a.scatter(c2.allele_len[gap] / 1e3, c2.index[gap], s=40, color=COL["N bubbles"], zorder=3, label="assembly allele containing N")
for r in c2[gap].itertuples():
    a.annotate(f"assembly {r.assembly} (founder {r.accession}): {int(float(r.n_run_lengths))} N at {float(r.n_run_starts)/1e3:.1f} kb "
               f"of a {r.allele_len/1e3:.1f} kb allele",
               (r.allele_len / 1e3, r.Index), xytext=(8, -3), textcoords="offset points", fontsize=8, color=INK)
a.set_xlim(0, None); a.set_xlabel("allele length through the FLC bubble (kb)"); a.set_ylabel("assemblies, by allele length")
a.set_yticks([]); a.legend(frameon=False, fontsize=8, loc="upper left")
fig.tight_layout(); plt.savefig(f"{PLOTS}/flc_bubble_alleles.png", dpi=150, bbox_inches="tight"); plt.show()""")
md(r"""**Reading it.** The FLC bubble holds an allele for every assembly (printed above). Two alleles contain N,
and **both belong to GrENE-Net long-read founders**: one has a single ambiguous base in a 46 kb allele, the other a
100-bp scaffold gap. Those two N bases made PanGenie skip the whole bubble, so none of the 153 short-read founders has
any genotype at FLC in the production panel.""")

co(r"""g = Rec[Rec.in_gene].assign(total_called=lambda d: d.short_called + d.long_called)
fig, a = plt.subplots(figsize=(6.5, 3))
for i, p in enumerate(["production", "fix 1", "fix 1 + 2"]):
    d = g[g.panel == p]
    a.scatter(np.full(len(d), i) + np.random.default_rng(0).uniform(-0.18, 0.18, len(d)), d.total_called, s=12, color=PANEL_COL[p])
    a.text(i, d.total_called.median() + 8, f"{len(d)} records\nmedian {d.total_called.median():.0f}", ha="center", fontsize=8, color=INK)
a.axhline(0.5 * 231, color=MUTED, lw=1, ls="--"); a.text(2.45, 0.5 * 231 + 3, "call rate 50%\n(analysis filter)", fontsize=7.5, color=MUTED, ha="right")
a.set_xticks(range(3), ["production", "fix 1", "fix 1 + 2"]); a.set_ylabel("founders genotyped (of 231)\nper FLC gene-body record")
a.set_ylim(0, 231); fig.tight_layout(); plt.savefig(f"{PLOTS}/flc_call_rate.png", dpi=150, bbox_inches="tight"); plt.show()
cols = ["panel", "pos", "length", "te_family", "short_called", "long_called", "short_carriers", "long_carriers"]
display(Rec[Rec.in_gene & (Rec.length >= 50)][cols].sort_values(["pos", "length", "panel"]).fillna(""))""")
md(r"""**Down the line.** With no short-read genotype, every FLC record is genotyped in only the 78 long-read founders,
under the 50% call-rate filter every analysis applies: **FLC's variants were never tested** in the GEA or anywhere
else. Fix 1 does not change this (the FLC bubble was not one of the trimmed ones). Fix 2 genotypes the short-read
founders at FLC and lifts every record over the filter. Whether those genotypes are right is the next question.

One of the SVs is the **Ler-1 allele**: a 1,234-bp Mutator-like insertion (MuDR-N8, 96% over its length) in intron 1,
matching the known ~1.2 kb Mutator-like element of the Ler FLC allele. After fix 2 PanGenie calls five more carriers.""")

co(r"""RC = pd.read_csv(f"{R}/flc_read_check.csv", dtype={"founder": str})
RC["who"] = RC.founder + " " + RC.name
order = {"carrier": 0, "non-carrier": 1, "uncalled": 2}
RC = RC.sort_values(["call_3175907", "long_read"], key=lambda s: s.map(order) if s.name == "call_3175907" else ~s).reset_index(drop=True)
fig, a = plt.subplots(figsize=(10, 3.2))
x = np.arange(len(RC)); w = 0.38
a.bar(x - w / 2, RC.reads_3175907_junction, w, color=COL["N bubbles"], label="reads across an insertion junction (FLC | TE)")
a.bar(x + w / 2, RC.reads_3175907_empty, w, color=GREY, label="reads across the empty site (no insertion)")
for i, r in RC.iterrows():
    ok = (r.reads_3175907_junction > 0) == (r.call_3175907 == "carrier") if r.call_3175907 != "uncalled" else None
    a.text(i, max(r.reads_3175907_junction, r.reads_3175907_empty) + 2, {True: "right", False: "WRONG", None: ""}[ok],
           ha="center", fontsize=7.5, color=INK if ok else "#b3261e", fontweight="normal" if ok else "bold")
a.set_xticks(x, [f"{w_}\n({c})" for w_, c in zip(RC.who, RC.call_3175907)], rotation=60, ha="right", fontsize=7.5)
a.set_ylabel("reads (founder's own short reads)"); a.legend(frameon=False, fontsize=8, loc="upper right")
fig.tight_layout(); plt.savefig(f"{PLOTS}/flc_ler_te_read_check.png", dpi=150, bbox_inches="tight"); plt.show()
new = RC[(RC.call_3175907 == "carrier") & ~RC.long_read]
print(f"Ler-type insertion: {len(new)} new short-read carrier calls after fix 2, "
      f"{(new.reads_3175907_junction > 0).sum()} supported by the founder's reads ({', '.join(new[new.reads_3175907_junction > 0].who)}); "
      f"the other {(new.reads_3175907_junction == 0).sum()} show only the empty site")
bu = RC[RC.call_3178857 == "carrier"]
print("second MuDR-N8 insertion (3,178,857), called carrier:", ", ".join(bu.who),
      f"-> junction reads {bu.reads_3178857_junction.sum()}, empty-site reads {bu.reads_3178857_empty.sum()} (no evidence either way)")""")
md(r"""**Reading it.** Each founder's own short reads are checked for 31-mers spanning the insertion's two junctions
(insertion present) against 31-mers of the empty site (insertion absent). Ler-1, whose genotype comes from its
assembly, shows only junction reads. Of PanGenie's new carrier calls, **one is real (No-0) and the rest are wrong**:
their reads show the empty site. Called non-carriers and uncalled founders show no junction reads.""")

# ---------------------------------------------------------------------------------------------------------------------
md(r"""## 3. What the two fixes change in the panel (Chr5)

The whole Chr5 panel rebuilt three times with the production pipeline: as it is (reproduces the production panel
exactly), with fix 1, and with fix 1 + 2. "Pass" = the analysis filter: ≥ 2 carriers (minor-allele count) and the
given call rate over the 231 founders.""")
co(r"""PN = pd.read_csv(f"{R}/chr5_panels.csv")
fig, axs = plt.subplots(1, 2, figsize=(10, 3))
for ax, col, yl in ((axs[0], "no_short_call", "records with no short-read genotype"), (axs[1], "pass_cr50", "records passing the filter (call rate 50%)")):
    for j, p in enumerate(["production", "fix 1", "fix 1 + 2"]):
        d = PN[PN.panel == p].set_index("cls").loc[["SNP", "short", "SV"]]
        base = PN[PN.panel == "production"].set_index("cls").loc[["SNP", "short", "SV"]][col]
        y = d[col] / base                                  # relative to production, one axis for three classes
        ax.bar(np.arange(3) + (j - 1) * 0.27, y, 0.25, color=PANEL_COL[p], label=p)
        for i, (v, b) in enumerate(zip(d[col], y)): ax.text(i + (j - 1) * 0.27, b, f"{v:,}", ha="center", va="bottom", fontsize=6.5, rotation=90)
    ax.set_xticks(range(3), ["SNP", "short variant", "SV"]); ax.set_ylabel(yl + "\n(relative to production)")
axs[0].legend(frameon=False, fontsize=8); axs[1].set_ylim(0, 1.6); axs[0].set_ylim(0, 1.35)
fig.tight_layout(); plt.savefig(f"{PLOTS}/chr5_panels.png", dpi=150, bbox_inches="tight"); plt.show()
display(PN.set_index(["cls", "panel"]).style.format({"short_call_rate": "{:.3f}"}, thousands=","))""")
md(r"""**Reading it.** Fix 1 removes most of the records with no short-read genotype, fix 2 nearly all the rest. Both add
records at the 50% filter, SVs most. Neither moves the 90% / 100% counts much: there the limit is ordinary PanGenie
missingness. More records is only good if their genotypes are right, which is section 4.""")

# ---------------------------------------------------------------------------------------------------------------------
md(r"""## 4. The precision each fix would cost

**Fix 2 (N bubbles)** can only be scored with new PanGenie runs: 6 long-read founders, true leave-one-out on Chr5
(Chr5-only index), each without (the production graph) and with the N mask. **Fix 1 (trimmed bubbles)** needs no new
runs: PanGenie genotyped those bubbles in production, so the existing genome-wide leave-one-out calls of all 73 scored
founders are exactly what fix 1 would put in the panel. N-aware truth; filter = the analysis filter judged on the fixed
panel (≥ 2 carriers, call rate ≥ 50%).""")
co(r"""L5 = pd.read_csv(f"{R}/loo_nmask_chr5.csv", dtype={"ecotype": str})
LT = pd.concat(pd.read_csv(f, dtype={"ecotype": str}) for f in sorted(glob.glob(f"{R}/loo_trimmed_chr*.csv")))
q = L5[(L5.truth_mode == "N-aware") & (L5["filter"] == "baseline") & (L5.gq_min == 20)]
same6 = pd.concat([pr(q[(q.arm == "masked")], ["region", "size_class"]).assign(source="6 founders, Chr5, N-masked graph")])
t73 = pr(LT[(LT.chrom == 5) & (LT["filter"] == "baseline") & (LT.gq_min == 20)], ["region", "size_class"])
fig, axs = plt.subplots(1, 2, figsize=(11, 3.4))
x = np.arange(len(CLS))
for ax, met in ((axs[0], "precision"), (axs[1], "recall")):
    for k, reg in enumerate(["rest", "fix-1 bubbles", "N bubbles"]):
        v = same6.loc[reg].reindex(CLS)[met]
        ax.plot(x + (k - 1) * 0.18, v, "o", ms=8, color=COL[reg], label={"rest": "rest of the panel", "fix-1 bubbles": "fix-1 bubbles",
                "N bubbles": "N bubbles (fix 2)"}[reg])
        for i, val in enumerate(v): ax.text(i + (k - 1) * 0.18 + 0.06, val, f"{val:.2f}", fontsize=6.5, color=INK, va="center")
    ax.set_xticks(x, [CLS_LAB[c] for c in CLS]); ax.set_ylim(0, 1.02); ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.set_ylabel(met + " (6 founders, Chr5)")
axs[0].legend(frameon=False, fontsize=8, loc="lower left")
fig.tight_layout(); plt.savefig(f"{PLOTS}/precision_recall_by_region.png", dpi=150, bbox_inches="tight"); plt.show()
out = same6[["truth", "calls", "precision", "recall"]].unstack("region")
display(out.reindex(CLS).style.format("{:.3f}", subset=[c for c in out.columns if c[0] in ("precision", "recall")]).format("{:,.0f}", subset=[c for c in out.columns if c[0] in ("truth", "calls")]))
print("fix 1 with all 73 founders (Chr5, analysis filter):")
display(t73[["truth", "calls", "precision", "recall"]].unstack("region").reindex(CLS).round(3))""")
co(r"""gw = pr(LT[(LT["filter"] == "none") & (LT.gq_min == 20)], ["region", "size_class"])
per = pr(LT[(LT["filter"] == "none") & (LT.gq_min == 20)], ["ecotype", "region"])["precision"].unstack("region")
gap = (per["fix-1 bubbles"] - per["rest"])
fig, axs = plt.subplots(1, 2, figsize=(10, 3), gridspec_kw=dict(width_ratios=[1.3, 1]))
a = axs[0]
for k, reg in enumerate(["rest", "fix-1 bubbles"]):
    v = gw.loc[reg].reindex(CLS).precision
    a.plot(x + (k - 0.5) * 0.2, v, "o", ms=8, color=COL[reg], label={"rest": "rest of the panel", "fix-1 bubbles": "fix-1 bubbles"}[reg])
    for i, val in enumerate(v): a.text(i + (k - 0.5) * 0.2 + 0.06, val, f"{val:.2f}", fontsize=6.5, va="center")
a.set_xticks(x, [CLS_LAB[c] for c in CLS]); a.set_ylim(0, 1.02); a.yaxis.set_major_formatter(PercentFormatter(1))
a.set_ylabel("precision (73 founders, Chr1-5,\nno filter)"); a.legend(frameon=False, fontsize=8, loc="lower left")
a = axs[1]
a.hist(gap * 100, bins=25, color=COL["fix-1 bubbles"]); a.axvline(0, color=MUTED, lw=1)
a.set_xlabel("precision in fix-1 bubbles minus rest\n(percentage points, per founder)"); a.set_ylabel("founders")
fig.tight_layout(); plt.savefig(f"{PLOTS}/fix1_precision_genome_wide.png", dpi=150, bbox_inches="tight"); plt.show()
print(f"per founder (73): median {gap.median()*100:+.1f} points, range {gap.min()*100:+.1f} to {gap.max()*100:+.1f}")""")
md(r"""**Can a stricter genotype quality rescue the N bubbles?** Precision and recall of the N bubbles (fix 2) against
the rest of the panel, over PanGenie GQ thresholds (each point one threshold; production uses GQ ≥ 20).""")
co(r"""qq = L5[(L5.truth_mode == "N-aware") & (L5["filter"] == "baseline") & (L5.arm == "masked")]
cur = pr(qq, ["region", "size_class", "gq_min"])
fig, axs = plt.subplots(1, 5, figsize=(13, 2.9), sharey=True)
for ax, c in zip(axs, CLS):
    for reg in ("rest", "fix-1 bubbles", "N bubbles"):
        d = cur.loc[(reg, c)]; d = d[d.calls >= 20]
        ax.plot(d.recall, d.precision, "-o", ms=4, lw=2, color=COL[reg])
        if reg == "N bubbles":
            for gq, r in d.iterrows():
                if gq in (20, 100, 150): ax.annotate(f"GQ {gq}", (r.recall, r.precision), xytext=(3, -9), textcoords="offset points", fontsize=6.5)
    ax.annotate(CLS_LAB[c].replace("\n", " "), (0.97, 0.05), xycoords="axes fraction", ha="right", fontsize=8.5, color=INK)
    ax.set_xlim(0, 1); ax.set_ylim(0, 1.02); ax.xaxis.set_major_formatter(PercentFormatter(1)); ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.set_xlabel("recall")
axs[0].set_ylabel("precision")
for reg, lab in (("rest", "rest of the panel"), ("fix-1 bubbles", "fix-1 bubbles"), ("N bubbles", "N bubbles (fix 2)")):
    axs[0].plot([], [], "-o", color=COL[reg], label=lab)
axs[0].legend(frameon=False, fontsize=7.5, loc="lower left", bbox_to_anchor=(0, 0.12))
fig.tight_layout(); plt.savefig(f"{PLOTS}/gq_threshold_curves.png", dpi=150, bbox_inches="tight"); plt.show()
tgt = cur.loc["rest"].xs(20, level="gq_min").precision
rows = []
for c in CLS:
    d = cur.loc[("N bubbles", c)]; d = d[(d.calls >= 20) & (d.precision >= tgt[c])]
    rows.append(dict(size_class=c, target_precision=tgt[c], lowest_gq_reaching_it=d.index.min() if len(d) else None,
                     recall_kept=d.recall.max() if len(d) else None))
display(pd.DataFrame(rows).round(3))""")
md(r"""**Reading it.**
- **Fix 2 is not acceptable.** In the N bubbles PanGenie's carrier calls are much less precise than in the rest of the
  panel, worst for SVs. A GQ threshold does not rescue them: for SVs no threshold reaches the panel's precision at all;
  for SNPs and short variants one does (table above), but only by keeping a small fraction of the calls, at which point
  there is little left to add. The FLC read check is one locus of this.
- **Fix 1 costs a few points.** The trimmed bubbles are also harder than average; their calls are a few points less
  precise than the rest, consistently across founders. They are PanGenie's production calls, the same calls the
  PanGenie accuracy figure already scores.""")

# ---------------------------------------------------------------------------------------------------------------------
md(r"""## 5. Audit: what the N-aware truth changes

Precision computed both ways on the same calls: **naive** (the decomposition's REF for a founder whose own allele has
a gap) and **N-aware** (those variants unknown, left out). Same 6 founders, N-masked arm, analysis filter.""")
co(r"""a_ = L5[(L5["filter"] == "baseline") & (L5.arm == "masked") & (L5.gq_min == 20)]
cmp_ = pr(a_, ["region", "size_class", "truth_mode"])[["truth", "calls", "precision"]].unstack("truth_mode")
cmp_[("precision", "change")] = cmp_[("precision", "N-aware")] - cmp_[("precision", "naive")]
display(cmp_.round(4))""")
md(r"""**Reading it.** Only founders whose own assembly has a gap allele are affected, and only inside those bubbles, so
the correction touches the N bubbles and leaves the fix-1 bubbles and the rest unchanged. Inside the N bubbles it moves
precision by a few points either way (a call next to a gap can be right or wrong; the naive truth only knows "REF"). It
is applied everywhere above and changes no conclusion.""")

md(r"""## 6. The long-read side: gap alleles in the panel itself

The N also reach the panel through the long-read founders, independent of PanGenie: (a) records whose REF or ALT
contains N (their sequence is partly a placeholder), and (b) long-read genotypes recorded as REF at the variants of a
bubble where the founder's own allele crosses a gap.""")
co(r"""NR = pd.read_csv(f"{R}/n_panel_records.csv")
t = NR.assign(passes_mac2=NR.n_carriers >= 2, sv=np.maximum(NR.ref_len, NR.alt_len) >= 50).groupby("chrom").agg(
    records_with_N=("pos", "size"), of_which_100N_gap=("gap100", "sum"), SVs=("sv", "sum"), with_2plus_carriers=("passes_mac2", "sum"))
t.loc["total"] = t.sum(); display(t)
LC = pd.read_csv(f"{R}/lr_gap_cells.csv", dtype={"founder": str}); LC = LC[LC.long_read]
s = LC.groupby("founder")[["panel_records_in_own_gap_bubbles", "called_ref", "called_alt", "missing"]].sum()
n_rec = pd.read_csv(f"{R}/panel_records_per_chrom.csv").panel_records.sum()
print(f"long-read founders with at least one own-gap bubble: {len(s)} of 78; long-read genotypes recorded REF there: "
      f"{s.called_ref.sum():,} = {s.called_ref.sum() / (78 * n_rec):.3%} of all long-read genotypes "
      f"(median {s.called_ref.median():,.0f} per founder = {s.called_ref.median() / n_rec:.3%} of its {n_rec:,} records; max {s.called_ref.max():,})")
fig, a = plt.subplots(figsize=(6, 2.8))
a.hist(s.called_ref, bins=30, color=COL["N bubbles"]); a.set_xlabel("long-read genotypes recorded REF inside the founder's own gap bubbles")
a.set_ylabel("long-read founders"); fig.tight_layout(); plt.savefig(f"{PLOTS}/longread_gap_ref_cells.png", dpi=150, bbox_inches="tight"); plt.show()""")
md(r"""**Reading it.** (a) is small and mostly singletons the analysis filter already removes, but the records that pass
are not real sequence: drop every record with N in REF or ALT. (b) is a genotype the assembly does not support:
these long-read REF calls should be missing.

## Recommendations
1. **Apply fix 1** (keep PanGenie records whose REF differs only by a trimmed shared suffix), knowing its genotypes
   are a few points less precise than the rest of the panel; or, if that is too much, keep the trimmed bubbles out.
2. **Do not apply fix 2.** The N bubbles, FLC included, stay long-read-only: their short-read genotypes would be wrong
   too often, and no genotype-quality threshold fixes that.
3. **Drop panel records with N in REF or ALT**, and **set a long-read founder's genotype to missing** inside bubbles
   where its own allele crosses a gap, instead of REF.""")

nb = new_notebook(); nb["cells"] = C
ep = ExecutePreprocessor(timeout=3600, kernel_name="basic", startup_timeout=180)
ep.preprocess(nb, {"metadata": {"path": NBDIR}})
with open(OUT, "w") as f:
    nbf.write(nb, f)
print(f"[built+executed] {OUT}")
