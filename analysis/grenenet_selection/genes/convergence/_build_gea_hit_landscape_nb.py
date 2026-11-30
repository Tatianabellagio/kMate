#!/usr/bin/env python
"""Build + execute notebooks/lfmm/gea_hit_landscape{VSUF}.ipynb: what the non-SNP GEA hits are and where
they land -- SV hits first, small indels as the comparison -- against everything the GEA tested.

Panel version: KMATE_PANEL (lib.py; arch3v2 by default since 2026-10-22). Every panel-dependent path comes from lib and
is written into the notebook's first code cell: the GEA tables genes/convergence/results{VSUF}/ (class_signal_*,
gea_hit_landscape.csv.gz, gea_sv_unit_cargo.csv, gea_region_{checkA,baseline}.csv, gea_{sv,smallindel}_regulatory_*,
the v2 list's v2_variants_classified.csv; the notebook writes gea_hits_region_enrichment.csv and
gea_sv_hits_by_region.csv there too), the scans r2_gea_nonsnp/phase1_replication/results/multiaxis/tile_cr50{VSUF}/ and
raw_block_significance_lfmm_tile_cr50{VSUF}{,_union}.csv, the event units lib.SV_ADAPTIVE/nonsnp_event_units.npz.
Plots go to notebooks/plots{VSUF}/gea_hit_landscape/. Numbers quoted in the markdown are computed here, at build time,
from those tables. Run after the data steps: _submit_gea_promoter_regulatory.sh (which ends with this builder).
Usage, on a compute node: KMATE_PANEL=arch3v2 python genes/convergence/_build_gea_hit_landscape_nb.py

Section A (first) is what the non-SNP classes add over SNPs -- significant blocks by class, per axis, and why raw
Bonferroni -- moved from the retired class_signal_gain.ipynb (data: class_signal_counts.py). The rest
reads the GEA's own outputs, via results{VSUF}/gea_hit_landscape.csv.gz (gea_hit_landscape_data.py). The TE-content
section (1b) was removed 2026-10-05; the TE cargo of the hits is covered in gea_te_cargo.ipynb. No chart titles (project convention). Env: basic.
"""
import os
import sys
import numpy as _np
import nbformat as nbf
from nbformat.v4 import new_notebook, new_markdown_cell, new_code_cell
from nbconvert.preprocessors import ExecutePreprocessor

HERE = os.path.dirname(os.path.abspath(__file__))
GS = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, GS)
import lib                                                       # noqa: E402  (KMATE_PANEL guard)
NBDIR = f"{GS}/notebooks/lfmm"          # notebooks/ is split into topic folders; plots in notebooks/plots{VSUF}
OUT = f"{NBDIR}/gea_hit_landscape{lib.VSUF}.ipynb"
RES = f"{HERE}/results{lib.VSUF}"                                                          # the panel version's GEA tables
GEAR = f"{GS}/r2_gea_nonsnp/phase1_replication/results/multiaxis"
TILE = f"{GEAR}/tile_cr50{lib.VSUF}"
RAWSIG = f"{GEAR}/raw_block_significance_lfmm_tile_cr50{lib.VSUF}"                          # + .csv, _union.csv
PLOTS = f"{GS}/notebooks/plots{lib.VSUF}/gea_hit_landscape"
EVENT_UNITS = f"{lib.SV_ADAPTIVE}/nonsnp_event_units.npz"
V2 = f"{RES}/candidate_list_v2_events_cr50"
for _d, _w in ((RES, "GEA tables"), (TILE, "GEA scans"), (os.path.dirname(PLOTS), "notebook plots")):
    lib.check_version_dir(_d, _w)

# ---- numbers quoted in the markdown (sections 2b, 2e, 3), from the tables the notebook reads ------------------------
import pandas as _pd0                                            # noqa: E402
_B = _pd0.read_csv(f"{RES}/gea_region_baseline.csv")
_pr = _B[_B.region == "promoter"].set_index(["cls", "kind"]).tested_share
_gb = _B[_B.region == "gene body"].ratio
_po = _B[_B.region == "promoter"].set_index(["cls", "kind"]).ratio_outside_genes
_CA = _pd0.read_csv(f"{RES}/gea_region_checkA.csv").set_index("set").share_0_1kb_upstream
_LABC = {"sv": "SVs", "smallindel": "small indels"}
_T = {c: _pd0.read_csv(f"{RES}/gea_{c}_regulatory_tests.csv") for c in _LABC}
_any = {c: float(_pd0.read_csv(f"{RES}/gea_{c}_regulatory_units.csv", usecols=["tfbs_any"]).tfbs_any.dropna().mean())
        for c in _LABC}


def _prom(c):
    """(promoter hits, which read-outs' CI excludes 1, lowest lower CI, highest upper CI) of the promoter test."""
    t = _T[c][_T[c].set == f"promoter {_LABC[c]}"]
    sig = t[(t.lo > 1) | (t.hi < 1)].feature.tolist()
    txt = "no read-out's CI excludes 1" if not sig else "the CI excludes 1 for " + ", ".join(sig)
    return int(t.hits.max()), txt, float(t.lo.min()), float(t.hi.max())


_ps, _pi = _prom("sv"), _prom("smallindel")
_H = _pd0.read_csv(f"{RES}/gea_hit_landscape.csv.gz", usecols=["cls", "kind", "hit"])
_H = _H[_H.hit & _H.kind.isin(["deletion", "insertion"])].cls.value_counts()

C = []
md = lambda s: C.append(new_markdown_cell(s))     # noqa: E731
co = lambda s: C.append(new_code_cell(s))         # noqa: E731

md(rf"""# Where the non-SNP GEA hits land — SV hits, and small indels for comparison

**Panel {lib.PANEL}.** Built by `genes/convergence/_build_gea_hit_landscape_nb.py` (edit the builder, not this
notebook); every input is the panel version's (`results{lib.VSUF}/`, `tile_cr50{lib.VSUF}/`, `{os.path.basename(lib.SV_ADAPTIVE)}/`),
gardens without site 33. `{{VSUF}}` in a path below stands for `{lib.VSUF}`. The arch3 version is `gea_hit_landscape.ipynb`.

**What this is.** A description of the GEA's own hits: what kind of variant they are, and where
in the genome they sit, each set against **everything the GEA tested** (the right background:
only variants common enough to test can become hits).

**Rebuilt 2026-09-30 on the re-run GEA.** Two things changed, and both move the numbers here:
a **founder call-rate floor of ≥ 0.50** on top of MAF ≥ 0.05 (a variant called in only the 78
long-read founders is a different estimand, not a noisier one — see `notebooks/flc_case.ipynb`),
and **SVs are now tested as truvari events**, not as arch3 allele records. The previous version
of this notebook, with neither change, is at `notebooks/old_lfmm/gea_hit_landscape.ipynb`.
**2026-10-10:** effect direction (section 2c) is read for the **founder-minor allele** (the burden
models' rule) instead of the non-Col-0 allele. The MAF filter was already a minor-allele frequency.

**Hits.** The GEA's own call: raw LFMM p-values (gen 9, 22 climate axes = bio1–19 + pc1–3), per
class × axis MAF > 0.05 and call rate ≥ 0.50, Bonferroni at 0.05 / units tested; a unit is a hit
if it clears that bar on **any** axis in any of the three class scans (SV, small indel, and the
two pooled). Nothing is re-estimated here.

**Classes and types.** *SV* = the unit is an SV event (|Δlen| > 50 bp); *small indel* otherwise.
*Deletion* = REF longer than ALT, *insertion* = ALT longer, both relative to Col-0 (not to the
ancestral state). Equal-length MNPs are neither and are set aside, counted in section 0.

**Regions.** The same classifier the candidate pool uses
(`genes/dissection/screen_sig_blocks.classify`), run on every tested record
(`annotate_gea_universe.py`, on the event's representative record). An SV (REF or ALT longer than 50 bp) is placed
by its two flanking bases, the reference bases next to its variable segment (`lib.flanks`, read from the SV
catalogue), so a deletion that spans a gene without touching it with either flank is not called in that gene; a
short variant is placed by its REF span. First match wins, gene body before promoter:
CDS > UTR / non-coding exon > intron > **promoter (≤ 1 kb upstream of a TSS, strand-aware, outside
any gene body)** > reference TE > intergenic (proximal) > gene desert.

**Unit.** One row per **GEA unit**: a truvari event for SVs, a record for short indels and MNPs
(which are one unit per record either way). That is the unit the burden and purging work already
used (`sv_purging_fixed.ipynb`), and the unit the SV literature uses. Units carry an integer
`unit` id, so the scans are matched on that id and never on coordinates — 2.14% of arch3
positions carry more than one record, and a coordinate join there pairs the wrong allele.

**Enrichment.** For a region *R*: the odds that a variant in *R* is a hit, over the odds for a
variant outside *R*, Mantel–Haenszel over size-bin × MAF-bin strata (hits skew common and
towards particular sizes, so an unadjusted share would mislead), with 95% CIs from resampling
the GEA's LD blocks — hits cluster in blocks, so records are not independent.""")

# ---- section A: what the non-SNP classes add over SNPs (moved from class_signal_gain.ipynb, 2026-10-05) ----
import pandas as _pd
_UN = _pd.read_csv(f"{RAWSIG}_union.csv").set_index("cls")
_LAM = _pd.read_csv(f"{RAWSIG}.csv").query("model == 'lfmm'").lam
_PATHS = (f"PANEL = {lib.PANEL!r}\nRES = {RES!r}  # the panel version's GEA tables\nTILE = {TILE!r}\n"
          f"RAWSIG = {RAWSIG!r}  # + .csv / _union.csv\nPLOTS = {PLOTS!r}\nEVENT_UNITS = {EVENT_UNITS!r}\nV2 = {V2!r}\n"
          f"GEA_POOL_N = {len(_pd.read_csv(f'{V2}/gea_pool.csv'))}  # units in the v2 candidate pool\n")
_u = lambda c, k: _UN.loc[c, k]                                        # noqa: E731

md(r"""## A · What non-SNP variants add over SNPs — significant blocks by class

*(Moved here from `class_signal_gain.ipynb` on 2026-10-05; numbers from
`genes/convergence/class_signal_counts.py`.)*

**Unit:** the unmerged clq r² = 0.9 tiling block, assigned identically for every class.
**Significant for a class:** the class's lead (min-p) unit in the block clears that class's own
Bonferroni 0.05 / n on ≥ 1 of the 22 climate axes. **non-SNP** = small indels + SV events tested as
one pool (one Bonferroni); **SV** = SV events alone.

**Status of a non-SNP / SV block** relative to SNPs:
- *shared with SNP* — the block is also SNP-significant
- *new, SNP near-miss* — not SNP-significant, but its best SNP is within 2 orders of magnitude of the
  SNP bar. Largely a threshold effect: the SV bar is far easier than the SNP bar simply because
  there are far fewer SV events.
- *new, SNP-blind* — the best SNP in the block is > 2 orders below the SNP bar""")

co("# written by _build_gea_hit_landscape_nb.py from lib.py (KMATE_PANEL)\n" + _PATHS + r"""import os, sys
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib_venn import venn3
CONV = """ + repr(HERE) + r"""; sys.path.insert(0, CONV)
import plot_theme as TH
TH.apply()
os.makedirs(PLOTS, exist_ok=True)
print(f"panel {PANEL}; tables {RES}; plots {PLOTS}")
TAB = pd.read_csv(f"{RES}/class_signal_counts.csv")
CELLS = pd.read_csv(f"{RES}/class_signal_cells.csv", dtype={"unit": str})
BLK = pd.read_csv(f"{RES}/class_signal_blocks.csv")
AXES = [f"bio{i}" for i in range(1, 20)] + ["pc1", "pc2", "pc3"]
BIONAME = {"bio1": "annual mean temp", "bio2": "mean diurnal range", "bio3": "isothermality",
           "bio4": "temp seasonality", "bio5": "max temp warmest month", "bio6": "min temp coldest month",
           "bio7": "temp annual range", "bio8": "temp wettest quarter", "bio9": "temp driest quarter",
           "bio10": "temp warmest quarter", "bio11": "temp coldest quarter", "bio12": "annual precip",
           "bio13": "precip wettest month", "bio14": "precip driest month", "bio15": "precip seasonality",
           "bio16": "precip wettest quarter", "bio17": "precip driest quarter", "bio18": "precip warmest quarter",
           "bio19": "precip coldest quarter", "pc1": "climate PC1", "pc2": "climate PC2", "pc3": "climate PC3"}
COL = {"snp": "#A6A6A6", "nonsnp": TH.GREENS[1], "smallindel": TH.GREENS[0], "sv": TH.GREENS[2]}
LAB = {"snp": "SNP", "nonsnp": "non-SNP", "smallindel": "small indel", "sv": "SV"}
OVERLAP = "#6E8B74"                     # one fixed colour for every overlap lobe
STATUS = ["shared_with_snp", "new_snp_near_miss", "new_snp_blind"]
SCOL = {"shared_with_snp": "#CFCFCF", "new_snp_near_miss": TH.GREENS[0], "new_snp_blind": TH.GREENS[2]}
SLAB = {"shared_with_snp": "shared with SNP", "new_snp_near_miss": "new · SNP near-miss",
        "new_snp_blind": "new · SNP-blind"}

def blocks(scan, cls):
    return set(BLK.loc[(BLK.scan == scan) & (BLK.variant_class == cls), "block"])

TESTED = TAB.set_index(["scan", "variant_class"]).tested_blocks.to_dict()

def tlab(name, scan, cls, n=None):
    # one denominator line: significant / tested blocks of that class and scan
    n = len(blocks(scan, cls)) if n is None else n
    t = TESTED[(scan, cls)]
    return f"{name}: {n:,} of {t:,} tested blocks ({100 * n / t:.1f}%)"

def under(ax, lines, y=-0.02):
    # denominators as an in-panel text block below the diagram (not in the circle labels, which collide)
    ax.annotate("\n".join(lines), (0.5, y), xycoords="axes fraction", ha="center", va="top",
                fontsize=8.5, color=TH.TICK, linespacing=1.5)

show = TAB.set_index(["scan", "variant_class"])[
    ["tested_blocks", "sig_blocks", "shared_with_snp_any_unit", "class_only_any_unit",
     "pct_class_only_any_unit", "class_only_snp_near_miss", "pct_gain_over_snp"]]
show.columns = ["tested", "significant", "shared w/ SNP", "new", "% new", "new: SNP near-miss", "% gain over SNP"]
show.fillna("").astype(str).replace(r"\.0$", "", regex=True)""")

md(r"""### A1 · SNP / small indel / SV

The three primary classes separately (non-SNP is tested jointly, so it is not exactly the union of the
two green circles). Small indels carry most of the non-SNP signal.""")

co(r"""A, B, Cc = blocks("GEA", "snp"), blocks("GEA", "smallindel"), blocks("GEA", "sv")
fig, ax = plt.subplots(figsize=(7, 6.3))
v = venn3([A, B, Cc], set_labels=("SNP", "small indel", "SV"), ax=ax)
for pid, c in [("100", COL["snp"]), ("010", COL["smallindel"]), ("001", COL["sv"])]:
    p = v.get_patch_by_id(pid)
    if p: p.set_color(c); p.set_alpha(0.6)
for pid in ["110", "101", "011", "111"]:
    p = v.get_patch_by_id(pid)
    if p: p.set_color(OVERLAP); p.set_alpha(0.55 + 0.1 * pid.count("1"))
for pid in ["100", "010", "001", "110", "101", "011", "111"]:
    p = v.get_patch_by_id(pid)
    if p: p.set_edgecolor("white"); p.set_linewidth(1.5)
under(ax, [tlab("SNP", "GEA", "snp"), tlab("small indel", "GEA", "smallindel"), tlab("SV", "GEA", "sv"),
           f"any class: {len(A|B|Cc):,} blocks · not SNP-significant: {len((B|Cc)-A):,}"])
plt.savefig(f"{PLOTS}/class_signal_venn3_gea.png", dpi=150, bbox_inches="tight")
plt.show()""")

md(r"""### A2 · Across climate axes

Per axis, significant blocks per class. Here "shared" is judged **within the axis**: a non-SNP/SV block
is shared if the SNP lead of the same block clears the SNP bar *for that axis*; near-miss / SNP-blind
likewise use the same-axis SNP lead. Rows grouped temperature (bio1-11), precipitation (bio12-19),
climate PCs.""")

co(r"""def unit_status(df):
    m = df.snp_margin_same_unit
    return np.where(m > 0, "shared_with_snp", np.where(m > -2, "new_snp_near_miss", "new_snp_blind"))

def per_unit_panel(scan, units, labels, classes, fname, row_h=0.28):
    d = CELLS[CELLS.scan == scan].copy()
    d["st"] = unit_status(d)
    fig, axes = plt.subplots(1, len(classes), figsize=(3.4 * len(classes), row_h * len(units) + 1.4),
                             sharey=True, gridspec_kw=dict(wspace=0.12))
    ys = np.arange(len(units))[::-1]
    for ax, cls in zip(axes, classes):
        dc = d[d.variant_class == cls]
        if cls == "snp":
            n = dc.groupby("unit").size().reindex(units, fill_value=0).to_numpy()
            ax.barh(ys, n, color=COL["snp"], height=0.72, edgecolor="white", linewidth=1)
        else:
            tab = dc.groupby(["unit", "st"]).size().unstack(fill_value=0).reindex(
                index=units, columns=STATUS, fill_value=0)
            left = np.zeros(len(units))
            for st in STATUS:
                ax.barh(ys, tab[st].to_numpy(), left=left, color=SCOL[st], height=0.72,
                        edgecolor="white", linewidth=1)
                left += tab[st].to_numpy()
        ax.set_xlabel(f"{LAB[cls]} significant blocks"); TH.grid_only(ax, "x")
        ax.margins(y=0.01)
    axes[0].set_yticks(ys); axes[0].set_yticklabels(labels, fontsize=8)
    axes[-1].legend(handles=[Patch(color=COL["snp"], label="SNP")] +
                    [Patch(color=SCOL[s], label=SLAB[s]) for s in STATUS],
                    loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=4)
    plt.savefig(f"{PLOTS}/{fname}", dpi=150, bbox_inches="tight")
    plt.show()
    return d

d_gea = per_unit_panel("GEA", AXES, [f"{a} · {BIONAME[a]}" for a in AXES],
                       ["snp", "smallindel", "sv"], "class_signal_per_axis_gea.png")""")

co(r"""# per-axis table: new (not SNP-significant in the same axis) as % of that class' hits
g = d_gea[d_gea.variant_class != "snp"].groupby(["unit", "variant_class"]).st.agg(
    n="size", new=lambda s: (s != "shared_with_snp").sum(), blind=lambda s: (s == "new_snp_blind").sum())
g["% new"] = (100 * g.new / g.n).round(0)
snp_n = d_gea[d_gea.variant_class == "snp"].groupby("unit").size().rename("snp")
t = g.unstack("variant_class").reindex(AXES)
t.columns = [f"{c}_{a}" for a, c in t.columns]
t = t.join(snp_n).fillna(0)
t[["snp", "nonsnp_n", "nonsnp_new", "nonsnp_blind", "nonsnp_% new", "sv_n", "sv_new", "sv_blind", "sv_% new"]].astype(int)""")

md(r"""### A3 · Why Bonferroni on raw p

Significant blocks per class, union over the 22 axes, at **raw** Bonferroni and at raw BH (q < 0.05).
λ is recorded per class × axis and **never divided out** (project decision): these counts are a
candidate net, and candidates are ranked on independent evidence rather than on p. Source:
`r2_gea_nonsnp/phase1_replication/results/multiaxis/raw_block_significance_lfmm_tile_cr50{VSUF}{,_union}.csv`
(same 22 axes, same tiling, same lead-unit rule; its tested denominators use the block column stored
in the LFMM tables, so they differ slightly from A1).""")

co(r"""UNION = pd.read_csv(f"{RAWSIG}_union.csv").set_index("cls").loc[["snp", "nonsnp", "smallindel", "sv"]]
PERAX = pd.read_csv(f"{RAWSIG}.csv").query("model == 'lfmm'")
REG = [("raw_bonf_blk", "raw · Bonferroni"), ("raw_bh_blk", "raw · BH q<0.05")]
tbl = UNION[["blocks_tested", "raw_bonf_blk", "raw_bh_blk", "raw_bonf_pctgen", "raw_bh_pctgen"]].rename(columns={
    "blocks_tested": "tested", "raw_bonf_blk": "Bonferroni", "raw_bh_blk": "BH", "raw_bonf_pctgen": "Bonf % genome",
    "raw_bh_pctgen": "BH % genome"})
tbl["Bonf % tested"] = (100 * tbl.Bonferroni / tbl.tested).round(2); tbl["BH % tested"] = (100 * tbl.BH / tbl.tested).round(1)
print(tbl.to_string())
print("\nlambda per class across the 22 axes (stated, not applied):")
print(PERAX.groupby("cls").lam.describe()[["min", "50%", "max"]].round(2).to_string())

fig, ax = plt.subplots(figsize=(7.2, 3.6))
cls_order = ["snp", "nonsnp", "smallindel", "sv"]
w = 0.36
hatch = {"raw_bonf_blk": None, "raw_bh_blk": "//"}
for i, (col, lab) in enumerate(REG):
    v = [int(UNION.loc[c, col]) for c in cls_order]
    xs = np.arange(len(cls_order)) + (i - 0.5) * w
    ax.bar(xs, v, width=w, color=[COL[c] for c in cls_order], hatch=hatch[col], edgecolor="white", linewidth=0.6)
    for x, n in zip(xs, v):
        ax.annotate(f"{n:,}", (x, n), ha="center", va="bottom", fontsize=7.5, rotation=90,
                    xytext=(0, 2), textcoords="offset points")
ax.set_yscale("log"); ax.set_ylim(50, 2e5)
ax.set_xticks(range(len(cls_order))); ax.set_xticklabels([LAB[c] for c in cls_order])
ax.set_ylabel("significant blocks (log)")
TH.grid_only(ax, "y")
ax.legend(handles=[Patch(facecolor=TH.MUTED, hatch=hatch[c], label=l) for c, l in REG], loc="upper left",
          bbox_to_anchor=(1.01, 1.0), fontsize=8, frameon=False)
plt.savefig(f"{PLOTS}/class_signal_raw_thresholds.png", dpi=150, bbox_inches="tight")
plt.show()""")

md(f"""**Reading it.** BH on raw p is not a usable threshold here: it calls {_u('snp','raw_bh_blk'):,} of
{_u('snp','blocks_tested'):,} SNP blocks ({100*_u('snp','raw_bh_blk')/_u('snp','blocks_tested'):.0f}%) and {_u('nonsnp','raw_bh_blk'):,} of {_u('nonsnp','blocks_tested'):,}
non-SNP blocks ({100*_u('nonsnp','raw_bh_blk')/_u('nonsnp','blocks_tested'):.0f}%) — {_u('snp','raw_bh_pctgen'):.0f}% and {_u('nonsnp','raw_bh_pctgen'):.0f}% of the genome's bases. Raw Bonferroni keeps
**{_u('snp','raw_bonf_blk'):,} SNP / {_u('nonsnp','raw_bonf_blk'):,} non-SNP / {_u('smallindel','raw_bonf_blk'):,} small-indel / {_u('sv','raw_bonf_blk'):,} SV blocks** — an explicit candidate net, quoted
with its λ (median {_LAM.median():.2f} across class × axis, up to {_LAM.max():.2f}). λ here is not pure confounding:
the trait *is* climate, and real polygenic climate adaptation is correlated with the leading structure
of the response, so dividing by λ would remove signal with the artifact. Candidates are therefore ranked
on independent lines of evidence (`genes/convergence/README.md`), not on p.""")

md(r"""## Where the hits land — setup for sections 0–6""")

co(r"""import os, sys
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
sys.path.insert(0, CONV)
import plot_theme as TH
import gea_region_by_axis as GR          # or_with_ci (MH + block bootstrap), size / MAF bins
TH.apply()
os.makedirs(PLOTS, exist_ok=True)
pd.set_option("display.width", 200); pd.set_option("display.max_rows", 400)

U = pd.read_csv(f"{RES}/gea_hit_landscape.csv.gz")
# One row per GEA unit, no collapsing. (Until 2026-10-11 rows sharing chrom/pos/ref_len/alt_len were collapsed as
# "split records"; on the event-unit table those are different alleles at one multiallelic site -- 15,327 units,
# 0% with identical pool-frequency vectors, median r = -0.23 -- so the collapse dropped real tested variants.)
assert U.unit.is_unique
REGION = {"1_CDS": "CDS", "2_UTR": "UTR / ncRNA exon", "4_exon_noncoding": "UTR / ncRNA exon",
          "5_intron": "intron", "3_promoter": "promoter (≤1 kb)", "6_TE": "TE",
          "7_proximal_intergenic": "intergenic", "8_gene_desert": "gene desert"}
RORDER = ["CDS", "UTR / ncRNA exon", "intron", "promoter (≤1 kb)", "TE", "intergenic", "gene desert"]
U["region"] = U.tier_1kb.map(REGION)
# founder-minor allele, the burden models' rule (`_sv_burden_build.counted`): per unit, the allele at frequency <= 0.5
# among the called founders -- the non-Col-0 allele, else Col-0's (ties -> non-Col-0). Carriers / called are the
# union over an event's members, as `nonsnp_event_units.npz` stores them. Direction (2c) is read for this allele.
_EU = np.load(EVENT_UNITS)
_n, _k = _EU["n"][U.unit.to_numpy()], _EU["ncal"][U.unit.to_numpy()]
U["col0_minor"] = _n > _k / 2
U["founder_maf"] = np.where(U.col0_minor, _k - _n, _n) / _k
U["minor_sign"] = np.where(U.col0_minor, -1, 1)               # z of the non-Col-0 allele -> z of the minor allele
U["stratum"] = (pd.cut(U["size"], GR.SIZE_BINS, labels=False).astype(str) + "|"
                + pd.cut(U.MAF, GR.MAF_BINS, labels=False, include_lowest=True).astype(str))
# SV colour convention of notebooks/sv_burden_final_models.ipynb: insertions forest green,
# deletions orange, and NO blue or red for variant classes -- those are the garden-temperature
# scale, used for direction in section 2c. (sv_main_fig1.ipynb swaps green and orange; the
# final-models convention is the one followed here.)
KIND = {"deletion": "#F07A2E", "insertion": "#4E6B3A"}
REF = TH.MUTED                                           # "all tested" is context, drawn grey
rng = np.random.default_rng(1)
print(f"{len(U):,} tested units; {int(U.hit.sum()):,} GEA hits (the v2 candidate pool has {GEA_POOL_N:,})")
print("share of units whose founder-minor allele is Col-0's (tested / hits):")
print(U.groupby(["cls", "hit"]).col0_minor.mean().unstack().round(3).to_string())""")

md(r"""## 0 · The numbers

Tested records and GEA hits by class and type; *per 10k* is the hit rate, *blocks* the number of
distinct LD blocks the hits fall in (hits cluster, so blocks are the conservative count).""")

co(r"""T = U.groupby(["cls", "kind"]).agg(tested=("hit", "size"), hits=("hit", "sum"))
T["hits per 10k tested"] = (1e4 * T.hits / T.tested).round(1)
T["hit blocks"] = U[U.hit].groupby(["cls", "kind"]).block.nunique()
T["share of class hits"] = (T.hits / T.groupby(level=0).hits.transform("sum")).round(3)
print(T.fillna(0).astype({"hit blocks": int}).to_string())
sv = U[(U.cls == "sv") & U.kind.isin(["deletion", "insertion"])].copy()
si = U[(U.cls == "smallindel") & U.kind.isin(["deletion", "insertion"])].copy()
print(f"\nSV hits: {int(sv.hit.sum())} ({int(sv[sv.hit].kind.eq('deletion').sum())} deletions, "
      f"{int(sv[sv.hit].kind.eq('insertion').sum())} insertions) in {sv[sv.hit].block.nunique()} blocks")""")

md(r"""## 1 · What the SV hits are — size and frequency

**A–B** size of SV deletions and insertions: GEA hits (bars) against every SV of that type the
GEA tested (grey line), each as a share of its own set so the shapes compare. **C** minor allele
frequency: hits by type against all tested SVs. The enrichment tests below stratify on
frequency and size anyway, so a difference in either cannot masquerade as a regional one.""")

co(r"""fig, axs = plt.subplots(1, 3, figsize=(14, 3.7), gridspec_kw=dict(wspace=0.32))
bins = np.linspace(np.log10(50), np.log10(sv["size"].max()) + 0.01, 30)
tick = [50, 100, 300, 1000, 3000, 10000, 30000]
for ax, k, L in zip(axs[:2], ["deletion", "insertion"], "AB"):
    t = sv[sv.kind == k]; h = t[t.hit]
    ax.hist(np.log10(t["size"]), bins=bins, weights=np.full(len(t), 1 / len(t)), histtype="step",
            color=REF, lw=1.3, label=f"all tested ({len(t):,})")
    ax.hist(np.log10(h["size"]), bins=bins, weights=np.full(len(h), 1 / len(h)), color=KIND[k],
            alpha=0.85, rwidth=0.88, label=f"GEA hits ({len(h):,})")
    ax.set_xticks(np.log10(tick)); ax.set_xticklabels([f"{v:,}" for v in tick])
    ax.set_xlim(bins[0], min(bins[-1], np.log10(40000)))
    ax.set_xlabel(f"{k} size (bp)"); ax.set_ylabel("share of variants")
    TH.grid_only(ax, "y"); TH.panel(ax, L, f"SV {k}s", y=1.12); ax.legend(loc="upper right")
ax = axs[2]; mb = np.linspace(0.05, 0.5, 19)
ax.hist(sv.MAF, bins=mb, weights=np.full(len(sv), 1 / len(sv)), histtype="step", color=REF, lw=1.3,
        label=f"all tested SVs ({len(sv):,})")
for k in KIND:
    h = sv[sv.hit & (sv.kind == k)]
    ax.hist(h.MAF, bins=mb, weights=np.full(len(h), 1 / len(h)), histtype="step", color=KIND[k],
            lw=2, label=f"hits, {k}s ({len(h)})")
ax.set_xlabel("minor allele frequency"); ax.set_ylabel("share of variants")
TH.grid_only(ax, "y"); TH.panel(ax, "C", "frequency", y=1.12); ax.legend(loc="upper right")
plt.savefig(f"{PLOTS}/sv_hits_size_maf.png", dpi=170, bbox_inches="tight"); plt.show()
for k in KIND:
    t = sv[sv.kind == k]
    print(f"{k:9s} median size: hits {t[t.hit]['size'].median():,.0f} bp, tested {t['size'].median():,.0f} bp | "
          f"median MAF: hits {t[t.hit].MAF.median():.3f}, tested {t.MAF.median():.3f}")""")

md(r"""## 2 · Where the SV hits land

Insertions and deletions **pooled**, as elsewhere in the project. **A** share of SV hits in each region (bars, stacked into the
deletions and insertions that make it up) with the share among **all tested SVs** as a grey tick — a bar past its tick means that region holds more of the hits than
of the tested variants. *n* in each label is the hit count, split into deletions · insertions. **B** the same
comparison as an enrichment: Mantel–Haenszel odds ratio over size × MAF × type strata (type = insertion / deletion,
so a different ins/del mix between regions cannot masquerade as a regional effect), 95% block-bootstrap CI, log
scale; filled = CI excludes 1.""")

co(r"""POOLC = "#55606E"                      # one colour for pooled insertions + deletions


def region_stats(D):
    D = D.assign(stratum=D.stratum + "|" + D.kind)          # pooled over type, stratified on it
    rows = []
    for r in RORDER:
        e = D.assign(_x=D.region.eq(r))
        if e._x.sum() == 0:
            continue
        o, lo, hi, p = GR.or_with_ci(e, "hit", "_x", rng)
        h = e.hit & e._x
        rows.append(dict(region=r, hits=int(h.sum()), hits_del=int((h & e.kind.eq("deletion")).sum()),
                         hits_ins=int((h & e.kind.eq("insertion")).sum()), tested=int(e._x.sum()),
                         hit_share=e[e.hit]._x.mean(), tested_share=e._x.mean(), OR=o, lo=lo, hi=hi, p=p))
    return pd.DataFrame(rows)


XL = (0.25, 4.0)                      # odds-ratio axis; a CI past it is drawn to the edge


def region_figure(D, S, cls_label, fname):
    fig = plt.figure(figsize=(11.5, 4.3)); gs = fig.add_gridspec(1, 2, width_ratios=[1, 1], wspace=0.95)
    y = np.arange(len(RORDER)); s = S.set_index("region").reindex(RORDER)
    ax = fig.add_subplot(gs[0, 0])
    nh = S.hits.sum()                                       # bar = share of all hits, stacked by type
    ax.barh(y, s.hits_del.fillna(0) / nh, color=KIND["deletion"], height=0.62, alpha=0.9, label="deletions")
    ax.barh(y, s.hits_ins.fillna(0) / nh, left=s.hits_del.fillna(0) / nh, color=KIND["insertion"], height=0.62,
            alpha=0.9, label="insertions")
    ax.scatter(s.tested_share, y, marker="|", s=260, color=REF, lw=2, zorder=3, label="share among all tested")
    lab = lambda r: (f"{r.name}   n={int(r.hits)} ({int(r.hits_del)} · {int(r.hits_ins)})" if r.hits == r.hits
                     else f"{r.name}   n=0")
    ax.set_yticks(y); ax.set_yticklabels([lab(r) for _, r in s.iterrows()])
    ax.invert_yaxis(); ax.set_xlabel(f"share of {cls_label} hits")
    ax.set_xlim(0, 1.12 * np.nanmax([s.hit_share.max(), s.tested_share.max()]))
    TH.grid_only(ax, "x"); TH.panel(ax, "A", f"{cls_label} · deletions + insertions", y=1.13)
    ax.legend(loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=3)
    ax = fig.add_subplot(gs[0, 1])
    ok = s.OR.notna() & (s.OR > 0); ss = s[ok].copy(); yy = y[ok.values]
    sig = (ss.lo > 1) | (ss.hi < 1)
    ss["OR"] = ss.OR.clip(*XL)                                # an OR past the axis is drawn at its edge (table: true value)
    ss["lo"] = np.minimum(ss.lo.clip(lower=XL[0]), ss.OR); ss["hi"] = np.maximum(ss.hi.clip(upper=XL[1]), ss.OR)   # CIs run to the edge
    ax.errorbar(ss.OR, yy, xerr=[ss.OR - ss.lo, ss.hi - ss.OR], fmt="none", ecolor=POOLC, lw=1.4)
    ax.scatter(ss.OR[sig], yy[sig.values], color=POOLC, s=46, zorder=3)
    ax.scatter(ss.OR[~sig], yy[~sig.values], facecolor="white", edgecolor=POOLC, s=46, lw=1.4, zorder=3)
    ax.axvline(1, color=TH.MUTED, lw=1)
    ax.set_xscale("log"); ax.set_xlim(*XL); ax.minorticks_off()
    ax.set_xticks([0.25, 0.5, 1, 2, 4]); ax.set_xticklabels(["0.25", "0.5", "1", "2", "4"])
    ax.set_yticks(y); ax.set_yticklabels(RORDER); ax.invert_yaxis()
    ax.set_xlabel("odds ratio, hit vs not")
    TH.grid_only(ax, "x"); TH.panel(ax, "B", "enrichment", y=1.13)
    plt.savefig(f"{PLOTS}/{fname}", dpi=170, bbox_inches="tight"); plt.show()


def show_stats(S):
    print(S.assign(hit_share=S.hit_share.round(3), tested_share=S.tested_share.round(3), OR=S.OR.round(2),
                   lo=S.lo.round(2), hi=S.hi.round(2), p=S.p.round(3)).to_string(index=False))


S_sv = region_stats(sv)
region_figure(sv, S_sv, "SV", "sv_hits_by_region.png")
show_stats(S_sv)""")

md(rf"""## 2b · Why promoters are already common among the tested variants

The grey ticks in section 2 are the share among **tested** variants, not the genome's share —
and promoters are a large share of them ({100 * _pr[("sv", "insertion")]:.0f}% of tested SV insertions,
{100 * _pr[("sv", "deletion")]:.0f}% of SV deletions, {100 * _pr[("smallindel", "insertion")]:.0f}% and
{100 * _pr[("smallindel", "deletion")]:.0f}% of small-indel insertions and deletions; the full table is printed under
the figure). Two checks on where that comes from.

**A — is the promoter call right?** Every variant the classifier calls promoter is checked against
an *independent* signed distance to the nearest TSS (a different gene loader): a promoter call
should sit 0–1 kb upstream of a TSS, and a non-genic variant *not* called promoter should not.

**B — what would chance give?** The classifier places an SV by its two flanking bases (`lib.flanks`), so an SV
counts as two located bases (either flank in a gene body puts it there), not as a single base and not as its whole
interval; a short variant counts by its REF span. A per-base genome share is therefore not the right yardstick. The
baseline here is random positions with the **same size distribution** as the tested variants of each class × type,
placed the same way (an SV-sized random interval gets the flanks a deletion of that span would have) and run through
the **same classifier** (`gea_region_baseline.py`). **Left:** tested share ÷ that random share, per
region. **Right:** the same among variants *outside* gene bodies only, which removes the gene-body
effect and asks whether promoters hold more than their share of the non-genic variants.
Uniform placement includes sequence where nothing can be called (centromeric repeats, gaps),
which mainly moves the TE comparison.""")

co(r"""CA = pd.read_csv(f"{RES}/gea_region_checkA.csv")
print("A  share of variants sitting 0-1 kb upstream of the nearest TSS (independent gene loader):")
print(CA.assign(share_0_1kb_upstream=CA.share_0_1kb_upstream.round(3)).to_string(index=False))
B = pd.read_csv(f"{RES}/gea_region_baseline.csv")
SER = [("sv", "deletion"), ("sv", "insertion"), ("smallindel", "deletion"), ("smallindel", "insertion")]
MK = {"sv": "o", "smallindel": "s"}; LAB = {"sv": "SV", "smallindel": "small-indel"}
fig, axs = plt.subplots(1, 2, figsize=(12.5, 3.8), gridspec_kw=dict(wspace=0.45))
for ax, col, regs, L, txt in [(axs[0], "ratio", ["gene body", "promoter", "TE", "intergenic"], "A", "all tested variants"),
                              (axs[1], "ratio_outside_genes", ["promoter", "TE", "intergenic"], "B", "outside gene bodies")]:
    y = np.arange(len(regs))
    for j, (c, k) in enumerate(SER):
        d = B[(B.cls == c) & (B.kind == k)].set_index("region").reindex(regs)
        ax.scatter(np.log2(d[col]), y + (j - 1.5) * 0.14, marker=MK[c], s=52, color=KIND[k],
                   edgecolor="white", linewidth=0.6, zorder=3, label=f"{LAB[c]} {k}s")
    ax.axvline(0, color=TH.MUTED, lw=1)
    ax.set_yticks(y); ax.set_yticklabels(regs); ax.invert_yaxis()
    ax.set_xticks([-2, -1, 0, 1, 2]); ax.set_xticklabels(["¼×", "½×", "1×", "2×", "4×"]); ax.set_xlim(-2, 2)
    ax.set_xlabel("tested share ÷ size-matched random share")
    TH.grid_only(ax, "x"); TH.panel(ax, L, txt, y=1.13)
axs[1].legend(loc="center right")          # the 2x-4x band is empty in both panels
plt.savefig(f"{PLOTS}/tested_vs_size_matched_random.png", dpi=170, bbox_inches="tight"); plt.show()
print(B.assign(**{c: B[c].round(3) for c in ["random_share", "tested_share", "ratio", "ratio_outside_genes"]}).to_string(index=False))
gb = B[B.region == "gene body"]; po = B[B.region == "promoter"]
print(f"\ngene bodies hold {gb.ratio.min():.2f}-{gb.ratio.max():.2f}x their size-matched share; "
      f"outside genes, promoters hold {po.ratio_outside_genes.min():.2f}-{po.ratio_outside_genes.max():.2f}x theirs")""")

md(rf"""**Reading it.** The promoter calls (A): {100 * _CA["called promoter"]:.0f}% of the variants called
promoter sit 0–1 kb upstream of the nearest TSS by the independent loader, against {100 * _CA["non-genic, not called promoter"]:.0f}% of the
other non-genic variants. The large "promoter excess" among tested variants is mostly a **gene-body deficit**: gene bodies hold
{_gb.min():.2f}–{_gb.max():.2f}× their size-matched share of the tested variants — purifying selection keeps variants in
genes from reaching the 5% frequency the GEA needs — so every region outside genes is inflated against the genome.
Outside gene bodies (B), promoters hold {_po[("sv", "deletion")]:.2f}× their share for SV deletions,
{_po[("sv", "insertion")]:.2f}× for SV insertions, and {_po[("smallindel", "deletion")]:.2f}× / {_po[("smallindel", "insertion")]:.2f}×
for small-indel deletions / insertions (AT-rich poly-A/T runs typical of Arabidopsis promoters are a plausible mutational
source of small indels, not tested here). None of this enters the climate test in section 2, which compares hits
against these same tested variants and so holds all of it fixed.""")

md(r"""## 2c · Where the SV hits land, by direction — grouped by climate axis

Section 2 pools the hits of all 22 axes. Here they are split by the **sign of the effect**, in three
groups of axes — **temperature** (bio1–bio11), **precipitation** (bio12–bio19), **climate PCs** — one
panel each, **insertions and deletions pooled** (the table below keeps them apart). A unit counts on an axis if it is a GEA hit **on that
axis**; its direction is the sign of its z-score on that axis in the SV scan
(`tile_cr50{VSUF}/lfmm_sv_gen9_<axis>.csv`), **re-expressed for the founder-minor allele**: the allele at
frequency ≤ 0.5 among the called founders (the burden models' rule). The scan's z is for the non-Col-0
allele; where Col-0's allele is the minor one (the share of SV hits is printed in the setup cell) its sign
is flipped. Bars run right for z > 0 (the **minor allele rose** more where the axis is **higher**) and left
for z < 0; each bar is **stacked by axis** (one colour per axis), so a variant significant on three
temperature axes contributes three segments. The label gives the unit × axis hits, the number of distinct
SVs behind them, and the share with z > 0. *Insertion* / *deletion* stay defined against Col-0, so for an
insertion whose minor allele is Col-0's, "the minor allele rose" means the **empty** allele became more common.

**Read the sign per axis, not per group.** "Higher" means *warmer* for bio1, bio5, bio6, bio8–bio11 and
pc1/pc3, but a larger diurnal range (bio2), more isothermal (bio3), more seasonal (bio4) or a larger
annual range (bio7) for the other temperature axes; *wetter* for most precipitation axes but more
seasonal for bio15; more continental for pc2. The axes within a group are strongly correlated, so their
segments are not independent replicates. The table below keeps every axis × type × region with the
share of hits with z > 0 against the same share among **all tested** SVs, and a binomial p.""")

co(r"""from scipy.stats import binomtest
BIONAME = {"bio1": "annual mean temp", "bio2": "mean diurnal range", "bio3": "isothermality",
           "bio4": "temp seasonality", "bio5": "max temp warmest month", "bio6": "min temp coldest month",
           "bio7": "temp annual range", "bio8": "temp wettest quarter", "bio9": "temp driest quarter",
           "bio10": "temp warmest quarter", "bio11": "temp coldest quarter", "bio12": "annual precip",
           "bio13": "precip wettest month", "bio14": "precip driest month", "bio15": "precip seasonality",
           "bio16": "precip wettest quarter", "bio17": "precip driest quarter", "bio18": "precip warmest quarter",
           "bio19": "precip coldest quarter", "pc1": "climate PC1 (→ warmer)", "pc2": "climate PC2 (→ continental)",
           "pc3": "climate PC3 (→ warmer summers)"}
GROUPS = [("temperature axes", [f"bio{i}" for i in range(1, 12)], None),
          ("precipitation axes", [f"bio{i}" for i in range(12, 20)], None),
          ("climate PCs", ["pc1", "pc2", "pc3"], None)]
HI, LO = "#B2182B", "#2166AC"                  # z > 0 / z < 0, the notebook's direction pair
Z = {}
for ax_ in GR.AXES:
    z = pd.read_csv(f"{TILE}/lfmm_sv_gen9_{ax_}.csv", usecols=["unit", "z"]).drop_duplicates("unit").set_index("unit").z
    Z[ax_] = sv.unit.map(z) * sv.minor_sign                # z of the founder-minor allele
rows = []
for ax_ in GR.AXES:
    pos = Z[ax_] > 0
    hit_ax = sv.hit_axes.fillna("").str.split(",").map(lambda a: ax_ in a)
    for k in KIND:
        for r in RORDER:
            m = (sv.kind == k) & (sv.region == r)
            h = m & hit_ax
            n, npos = int(h.sum()), int((h & pos).sum())
            base = pos[m].mean() if m.any() else np.nan
            rows.append(dict(axis=ax_, kind=k, region=r, hits=n, z_pos=npos, z_neg=n - npos,
                             pos_share=npos / n if n else np.nan, tested_pos_share=base,
                             p=binomtest(npos, n, base).pvalue if n and 0 < base < 1 else np.nan))
DA = pd.DataFrame(rows)


HITAX = {ax_: sv.hit_axes.fillna("").str.split(",").map(lambda a, ax_=ax_: ax_ in a) for ax_ in GR.AXES}


DP = DA.groupby(["axis", "region"], as_index=False)[["z_pos", "z_neg"]].sum()       # insertions + deletions pooled
fig, axs = plt.subplots(1, len(GROUPS), figsize=(18.5, 5.2), gridspec_kw=dict(wspace=0.18))
y = np.arange(len(RORDER))
for a, (title, axes_, _), L in zip(axs, GROUPS, "ABC"):
    lim = max(DP[DP.axis.isin(axes_)].groupby("region")[["z_pos", "z_neg"]].sum().max().max(), 1) * 2.4 + 1   # own scale; room for the labels
    cols = plt.get_cmap("tab20" if len(axes_) > 10 else "tab10")(np.linspace(0, 1, 20 if len(axes_) > 10 else 10))[:len(axes_)]
    right = np.zeros(len(RORDER)); left = np.zeros(len(RORDER))
    for c, ax_ in zip(cols, axes_):
        w = DP[DP.axis == ax_].set_index("region").reindex(RORDER).fillna(0)
        a.barh(y, w.z_pos, left=right, color=c, height=0.66, edgecolor="white", linewidth=0.4, label=f"{ax_} · {BIONAME[ax_]}")
        a.barh(y, -w.z_neg, left=-left, color=c, height=0.66, edgecolor="white", linewidth=0.4)
        right += w.z_pos.to_numpy(); left += w.z_neg.to_numpy()
    a.axvline(0, color=TH.LABEL, lw=1)
    anyhit = np.logical_or.reduce([HITAX[x] for x in axes_])
    for yy, r in enumerate(RORDER):
        nu = int(((sv.region == r) & anyhit).sum()); n = right[yy] + left[yy]
        if n:
            a.annotate(f"{int(n)} ({nu} SVs) · {right[yy] / n:.0%} +", xy=(lim * 0.98, yy), ha="right", va="center",
                       fontsize=7, color=TH.MUTED)
    a.set_yticks(y); a.set_yticklabels(RORDER if L == "A" else []); a.invert_yaxis(); a.set_xlim(-lim, lim)
    t = np.array([t for t in a.get_xticks() if abs(t) <= lim]); a.set_xticks(t); a.set_xticklabels([f"{abs(int(v))}" for v in t])
    a.set_xlabel("SV hits, unit × axis  (← z < 0 · z > 0 →)")
    TH.grid_only(a, "x"); TH.panel(a, L, f"{title} · insertions + deletions", y=1.03)
    a.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2, fontsize=7.2, frameon=False)
plt.savefig(f"{PLOTS}/sv_hits_direction_by_axis_group.png", dpi=150, bbox_inches="tight"); plt.show()""")

co(r"""t = DA[DA.hits > 0].assign(**{c: lambda x, c=c: x[c].round(3) for c in ["pos_share", "tested_pos_share", "p"]})
print("hits per axis x type x region with the share of z > 0 among hits and among all tested (binomial p, no correction)")
print(t.to_string(index=False))""")

md(r"""## 2d · What the SV hits carry — the burden analysis's 8 content classes, and content × location

Section 2 asks where an SV hit sits; this asks **what its sequence is**, grouped **exactly as the burden
analysis groups SVs**: every GEA SV event takes its class straight from the burden's per-event tables
(`r1_sv_negative_selection/results/sv_adaptive{VSUF}/sv_event_gcargo.csv`, `_sv_gcargo_classes.py`; joined on the
event key, never on coordinates — `gea_sv_cargo_data.py`). Nothing is re-derived here. Insertions and deletions
are **pooled**, as in the burden models.

**The 8 classes, insertions and deletions alike** — TE × gene content of what the event adds (an insertion's
inserted sequence) or removes (a deletion's deleted Col-0 sequence): *TE* (no gene, ≥ 50% TE), *partial TE*
(no gene, 10–50% TE), *known gene + TE* / *known gene, no TE* (a TAIR10 gene: carried by the insertion in a
carrier assembly, or ≥ 50% of a Col-0 gene's CDS inside a deletion), *unannotated gene + TE* / *unannotated gene,
no TE* (insertions only: a Helixer-only gene whose protein matches a non-TE Col-0 gene), *simple repeat* (no gene,
≥ 50% simple repeat), *nothing identified*. "+ TE" means ≥ 10% TE; a TE's own genes never count. An insertion
that could not be placed in any carrier assembly is classed by its TE content alone, as in the burden.

**A** share of hits per class (bars, stacked into deletions and insertions; *n* = hits, deletions · insertions) against the share among all tested
SVs (grey tick). Every metric — shares, odds ratios, CIs — is for SVs as one set; the stacking only shows the
composition. **B** enrichment, Mantel–Haenszel odds ratio over size × MAF × type strata with 95%
block-bootstrap CI, as in section 2; filled = CI excludes 1. **C** content × **location** among the hits, with the
burden models' location (`sv_event_classes.csv`, `loc`: CDS > UTR > intron > promoter ≤ 1 kb > intergenic, from
the two bases flanking the variable segment — it has no TE or gene-desert tier, so it differs from the GEA region
of sections 2–2c). Each cell is the hit count over the tested count, coloured by observed ÷ expected (the cell's
share of hits over its share of tested variants, log scale; cells with < 20 tested variants are left blank). There
is no test per cell — at these counts it is a map of where the hits sit, not a result.

The burden models restrict events to ≥ 90% founder call rate; the GEA keeps its own ≥ 50% floor, so the tested set
here is the GEA's, classified by the burden's rules.""")

co(r"""CG = pd.read_csv(f"{RES}/gea_sv_unit_cargo.csv").set_index("unit")
# the burden's class order (`_sv_gcargo_classes.CLS8`)
IC = ["TE", "partial TE", "known gene + TE", "unannotated gene + TE", "known gene, no TE", "unannotated gene, no TE",
      "simple repeat", "nothing identified"]
LOCS = ["cds", "utr", "intron", "promoter", "intergenic"]
LOCN = {"cds": "CDS", "utr": "UTR", "intron": "intron", "promoter": "promoter", "intergenic": "intergenic"}
sv["cls8"] = sv.unit.map(CG.cls8); sv["loc"] = sv.unit.map(CG["loc"])
assert sv.cls8.notna().all() and sv["loc"].notna().all()
ORD = [c for c in IC if sv.cls8.eq(c).any()]


def cat_stats(D, order):
    D = D.assign(stratum=D.stratum + "|" + D.kind)          # pooled over type, stratified on it
    out = []
    for c in order:
        e = D.assign(_x=D.cls8.eq(c))
        h = e.hit & e._x
        o, lo, hi, p = GR.or_with_ci(e, "hit", "_x", rng) if h.any() else (np.nan,) * 4
        out.append(dict(cls=c, hits=int(h.sum()), hits_del=int((h & e.kind.eq("deletion")).sum()),
                        hits_ins=int((h & e.kind.eq("insertion")).sum()), tested=int(e._x.sum()),
                        hit_share=e[e.hit]._x.mean(), tested_share=e._x.mean(), OR=o, lo=lo, hi=hi, p=p))
    return pd.DataFrame(out).set_index("cls").reindex(order)


s = cat_stats(sv, ORD); y = np.arange(len(ORD))
fig = plt.figure(figsize=(12.5, 4.4)); gs = fig.add_gridspec(1, 2, width_ratios=[1, 1], wspace=0.75)
a = fig.add_subplot(gs[0, 0])
nh = s.hits.sum()                                           # bar = share of all hits, stacked by type
a.barh(y, s.hits_del / nh, color=KIND["deletion"], height=0.62, alpha=0.9, label="deletions")
a.barh(y, s.hits_ins / nh, left=s.hits_del / nh, color=KIND["insertion"], height=0.62, alpha=0.9, label="insertions")
a.scatter(s.tested_share, y, marker="|", s=240, color=REF, lw=2, zorder=3, label="share among all tested")
a.set_yticks(y); a.set_yticklabels([f"{c}   n={int(r.hits)} ({int(r.hits_del)} · {int(r.hits_ins)})" for c, r in s.iterrows()], fontsize=8)
a.invert_yaxis(); a.set_xlabel("share of SV hits"); TH.grid_only(a, "x")
TH.panel(a, "A", "SV deletions + insertions — 8 content classes", y=1.13)
a.legend(loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=3, fontsize=7.5)
b = fig.add_subplot(gs[0, 1]); ok = s.OR.notna() & (s.OR > 0); ss = s[ok].copy(); yy = y[ok.values]
sig = (ss.lo > 1) | (ss.hi < 1)
ss["OR"] = ss.OR.clip(*XL)                                    # an OR past the axis is drawn at its edge (table: true value)
ss["lo"] = np.minimum(ss.lo.clip(lower=XL[0]), ss.OR); ss["hi"] = np.maximum(ss.hi.clip(upper=XL[1]), ss.OR)
b.errorbar(ss.OR, yy, xerr=[ss.OR - ss.lo, ss.hi - ss.OR], fmt="none", ecolor=POOLC, lw=1.4)
b.scatter(ss.OR[sig], yy[sig.values], color=POOLC, s=46, zorder=3)
b.scatter(ss.OR[~sig], yy[~sig.values], facecolor="white", edgecolor=POOLC, s=46, lw=1.4, zorder=3)
b.axvline(1, color=TH.MUTED, lw=1); b.set_xscale("log"); b.set_xlim(*XL); b.minorticks_off()
b.set_xticks([0.25, 0.5, 1, 2, 4]); b.set_xticklabels(["0.25", "0.5", "1", "2", "4"])
b.set_yticks(y); b.set_yticklabels(ORD, fontsize=8); b.invert_yaxis(); b.set_ylim(len(ORD) - 0.5, -0.5)
b.set_xlabel("odds ratio, hit vs not"); TH.grid_only(b, "x"); TH.panel(b, "B", "enrichment", y=1.13)
plt.savefig(f"{PLOTS}/sv_hits_cargo.png", dpi=160, bbox_inches="tight"); plt.show()
print(s.assign(**{c: s[c].round(3) for c in ["hit_share", "tested_share", "OR", "lo", "hi", "p"]}).to_string())
ins = sv[sv.kind == "insertion"]
print(f"\ninsertions classed by TE content alone (not placed in a carrier assembly): "
      f"{int((~CG.loc[ins.unit, 'gene_called'].astype(bool)).sum()):,} tested, "
      f"{int((~CG.loc[ins[ins.hit].unit, 'gene_called'].astype(bool)).sum())} hits")""")

co(r"""from matplotlib.colors import TwoSlopeNorm
fig, a = plt.subplots(figsize=(10.5, 4.2))
cm = LinearSegmentedColormap.from_list("oe", ["#6A4C93", "#F2F2F2", "#1B5E20"])
tested = pd.crosstab(sv["loc"], sv.cls8).reindex(index=LOCS, columns=ORD).fillna(0)
hits = pd.crosstab(sv[sv.hit]["loc"], sv[sv.hit].cls8).reindex(index=LOCS, columns=ORD).fillna(0)
oe = (hits / hits.values.sum()) / (tested / tested.values.sum())
oe = oe.where(tested >= 20)
lg = np.log2(oe.replace(0, np.nan).clip(lower=1 / 8, upper=8))
im = a.imshow(lg.values, cmap=cm, norm=TwoSlopeNorm(0, -3, 3), aspect="auto")
for i_ in range(len(LOCS)):
    for j_ in range(len(ORD)):
        n = int(hits.values[i_, j_]); t_ = int(tested.values[i_, j_])
        if t_:
            a.text(j_, i_, f"{n}\n/{t_:,}", ha="center", va="center", fontsize=6.4,
                   color=TH.LABEL if t_ >= 20 else TH.MUTED)
a.set_xticks(range(len(ORD))); a.set_xticklabels(ORD, rotation=30, ha="right", fontsize=7.6)
a.set_yticks(range(len(LOCS))); a.set_yticklabels([LOCN[l] for l in LOCS], fontsize=8); a.grid(False)
TH.panel(a, "C", "SV hits, deletions + insertions: content × location (hits / tested)", y=1.04)
cb = fig.colorbar(im, ax=a, fraction=0.025, pad=0.01); cb.set_ticks([-3, -2, -1, 0, 1, 2, 3])
cb.set_ticklabels(["⅛", "¼", "½", "1", "2", "4", "8"]); cb.set_label("observed ÷ expected share of hits")
plt.savefig(f"{PLOTS}/sv_hits_cargo_by_region.png", dpi=160, bbox_inches="tight"); plt.show()""")

md(r"""## 2e · Promoter variants, open chromatin and TF binding — SVs and small indels

Two questions about the regulatory context of the hits, for SV events and for small indels, from
`gea_promoter_regulatory.py` (writes `results{VSUF}/gea_{sv,smallindel}_regulatory_{units,tests}.csv`):

* **ATAC** — does the event's REF footprint touch a peak of the multi-tissue ATAC union (flower / leaf / root / shoot),
  and is the peak called in ≥ 2 tissues. This is the *reference* chromatin map: it says whether an SV lands in open
  chromatin, not whether carriers' chromatin differs.
* **TFBS** — REF vs ALT motif turnover around the event (FIMO, PlantTFDB, ± 400 bp, p < 1e-4, q < 0.005,
  low-complexity and repeat-tract matches dropped), on each unit's EXACT representative allele (read from the panel
  record, never looked up by position + length). *Lost* / *gained* are read for the **founder-minor allele** (swapped
  where Col-0's allele is the minor one). SVs: every event. Small indels: every promoter indel, every hit, and a random
  25,000 of the other non-hits (an odds ratio is unbiased under sampling on hit status).

Top row SVs, bottom row small indels. **A / D** — promoter (≤ 1 kb upstream of a TSS, outside gene bodies) vs every
other tested unit, no hit split. **B / E** — within promoter units only: the share of **GEA hits** (red) vs the share of **tested non-hits** (grey) with each
feature, counts in brackets. **C / F** — the same comparison as an enrichment: Mantel–Haenszel odds ratio, hit vs
non-hit, over size (SVs 50 / 100 / 250 / 500 / 1k / 3k bp; small indels 1 / 2 / 4 / 10 / 25 bp) × MAF × type strata, 95% LD-block bootstrap CI; filled = CI excludes 1,
1 = no enrichment. The same test on non-promoter and on all SVs is in the printed table. Raw p, no correction.""")

co(r"""FEAT = [("atac_any", "touches an ATAC peak"), ("atac_2plus", "ATAC peak in ≥ 2 tissues"),
        ("tfbs_any", "any motif change"), ("tfbs_lost_any", "motif lost (minor allele)"),
        ("tfbs_gained_any", "motif gained (minor allele)")]
HITC = "#B2182B"                                   # GEA hits; non-hits stay grey
y = np.arange(len(FEAT)); h = 0.36
CLS_LAB = {"sv": "SVs", "smallindel": "small indels"}
fig, AXS = plt.subplots(2, 3, figsize=(19, 8.6), gridspec_kw=dict(wspace=0.95, hspace=0.62, width_ratios=[1, 1, 0.9]))


def pairbars(a, v1, v0, c1, c0, l1, l0):
    a.barh(y - h / 2, v1, height=h, color=c1, label=l1)
    a.barh(y + h / 2, v0, height=h, color=c0, label=l0)
    for i, (x1, x0) in enumerate(zip(v1, v0)):                     # hits text first, then non-hits (relabelled below)
        a.annotate(f"{x1:.0%}", (x1, y[i] - h / 2), xytext=(3, 0), textcoords="offset points", va="center", fontsize=7.5)
        a.annotate(f"{x0:.0%}", (x0, y[i] + h / 2), xytext=(3, 0), textcoords="offset points", va="center", fontsize=7.5,
                   color=TH.MUTED)
    a.set_yticks(y); a.set_yticklabels([l for _, l in FEAT]); a.invert_yaxis(); a.set_xlim(0, 1.0)
    a.set_xticks([0, 0.2, 0.4, 0.6, 0.8])
    TH.grid_only(a, "x"); a.legend(loc="center left", bbox_to_anchor=(1.0, 0.5), fontsize=8)   # in the gap, clear of the labels          # inside: above the axes it hits the panel label


REG = {}
for row, cls in enumerate(["sv", "smallindel"]):
    RU = pd.read_csv(f"{RES}/gea_{cls}_regulatory_units.csv")
    RT = pd.read_csv(f"{RES}/gea_{cls}_regulatory_tests.csv"); REG[cls] = RT
    lab = CLS_LAB[cls]
    # context: motif columns are NaN where a unit was not scanned (small indels: the non-promoter non-hits are a random
    # sample), so each share is over the units that carry the read-out
    ctx = RU.groupby("promoter")[[f for f, _ in FEAT]].mean().T
    n_pr, n_np = int(RU.promoter.sum()), int((~RU.promoter).sum())
    PR = RT[RT.set == f"promoter {lab}"].set_index("feature").reindex([f for f, _ in FEAT])
    a = AXS[row, 0]
    pairbars(a, ctx[True], ctx[False], POOLC, REF, f"promoter ({n_pr:,})", f"other ({n_np:,})")
    a.set_xlabel(f"share of tested {lab}"); TH.panel(a, "AD"[row], f"{lab}: promoter vs not", y=1.13)
    a = AXS[row, 1]
    pairbars(a, PR.share_hits, PR.share_tested, HITC, REF, "GEA hits", "tested non-hits")
    # per-feature denominators differ only where a read-out was not scanned; print them in the labels
    for t, (k, n) in zip(a.texts[0::2], zip(PR.hits_with.astype(int), PR.hits.astype(int))):
        t.set_text(f"{k / n:.0%}  ({k:,}/{n:,})")
    for t, (k, n) in zip(a.texts[1::2], zip(PR.tested_with.astype(int), PR.tested.astype(int))):
        t.set_text(f"{k / n:.0%}  ({k:,}/{n:,})")
    a.set_xlabel(f"share of promoter {lab}"); TH.panel(a, "BE"[row], f"promoter {lab}: GEA hits vs non-hits", y=1.13)
    b = AXS[row, 2]
    lo = PR.lo.clip(lower=XL[0]); hi = PR.hi.clip(upper=XL[1]); sig = (PR.lo > 1) | (PR.hi < 1)
    b.errorbar(PR.OR, y, xerr=[PR.OR - lo, hi - PR.OR], fmt="none", ecolor=HITC, lw=1.6)
    b.scatter(PR.OR[sig], y[sig.values], color=HITC, s=50, zorder=3)
    b.scatter(PR.OR[~sig], y[~sig.values], facecolor="white", edgecolor=HITC, s=50, lw=1.5, zorder=3)
    for i, (o, p) in enumerate(zip(PR.OR, PR.p)):
        b.annotate(f"OR {o:.2f} · p {p:.2f}", (XL[1], y[i]), xytext=(-2, 7), textcoords="offset points", ha="right",
                   fontsize=7.2, color=TH.MUTED)
    b.axvline(1, color=TH.MUTED, lw=1); b.set_xscale("log"); b.set_xlim(*XL); b.minorticks_off()
    b.set_xticks([0.25, 0.5, 1, 2, 4]); b.set_xticklabels(["0.25", "0.5", "1", "2", "4"])
    b.set_yticks(y); b.set_yticklabels([]); b.set_ylim(AXS[row, 1].get_ylim())      # rows line up with the share panel
    b.set_xlabel("odds ratio, hit vs non-hit\n(1 = no enrichment)"); TH.grid_only(b, "x")
    TH.panel(b, "CF"[row], "enrichment, adjusted", y=1.13)
    print(f"{lab}: context (share of tested, promoter vs other)"); print(ctx.rename(columns={True: "promoter", False: "other"}).round(3).to_string())
plt.savefig(f"{PLOTS}/sv_promoter_atac_tfbs.png", dpi=160, bbox_inches="tight"); plt.show()
for cls, RT in REG.items():
    print(f"\n{CLS_LAB[cls]}: GEA hits vs tested non-hits (promoter; non-promoter and all for comparison)")
    print(RT.assign(**{c: RT[c].round(3) for c in ["share_hits", "share_tested", "OR", "lo", "hi", "p"]})
          [["set", "feature", "hits", "hits_with", "share_hits", "tested", "tested_with", "share_tested", "OR", "lo", "hi", "p"]]
          .to_string(index=False))""")

md(rf"""**Reading it.** A promoter variant touches open chromatin far more often than any other (A / D; the shares
are printed above), close to circular since promoters *are* the open chromatin of a gene. "Any motif change" holds for
{100 * _any["sv"]:.0f}% of scanned SVs and {100 * _any["smallindel"]:.0f}% of scanned small indels. **Within promoters**
(B / E, C / F): SVs, {_ps[0]} promoter hits, {_ps[1]} (CIs {_ps[2]:.2f}× to {_ps[3]:.2f}×, a weak test);
small indels, {_pi[0]} promoter hits, {_pi[1]} (CIs {_pi[2]:.2f}× to {_pi[3]:.2f}×). The ATAC map is
reference chromatin: it says whether a variant lands in open chromatin, not whether carriers' chromatin differs.""")

md(rf"""## 3 · The same for small indels

Small indels are {_H["smallindel"] / _H["sv"]:.0f}× more numerous among the hits ({_H["smallindel"]:,} against {_H["sv"]:,}
SV events, insertions and deletions), so this is where the estimates are tight.
Same layout and the same statistic as section 2.""")

co(r"""S_si = region_stats(si)
region_figure(si, S_si, "small-indel", "smallindel_hits_by_region.png")
show_stats(S_si)
pd.concat([S_sv.assign(cls="sv"), S_si.assign(cls="smallindel")]).to_csv(
    f"{RES}/gea_hits_region_enrichment.csv", index=False)""")

md(r"""## 4 · Across the climate axes

For every axis with at least 20 hits (SVs and small indels together, deletions and insertions
together — split further, most cells are empty): each region's share of **that axis's** hits
divided by its share among all tested variants, on a log₂ scale. Green = more hits than the
region's size predicts, purple = fewer, grey = as expected. Cells where fewer than 3 hits are
expected are left blank: a ratio there is noise. The count after each axis name is its number
of hits. The axes are correlated with each other, so rows are not independent.""")

co(r"""A = U[U.kind.isin(["deletion", "insertion"])]
exp_share = A.region.value_counts(normalize=True).reindex(RORDER)
rows, counts = [], {}
for ax_ in GR.AXES:
    h = A[A.hit_axes.fillna("").str.split(",").map(lambda s: ax_ in s)]
    if len(h) < 20:
        continue
    counts[ax_] = len(h)
    obs = h.region.value_counts().reindex(RORDER).fillna(0); exp = exp_share * len(h)
    rows.append(np.where(exp >= 3, np.log2((obs + 0.5) / (exp + 0.5)), np.nan))
M = np.array(rows); names = list(counts)
cmap = LinearSegmentedColormap.from_list("enr", ["#6A4C93", "#E6E6E6", "#1B5E20"])
fig, ax = plt.subplots(figsize=(8.8, 0.34 * len(names) + 1.6))
im = ax.imshow(M, cmap=cmap, vmin=-2, vmax=2, aspect="auto")
ax.set_xticks(range(len(RORDER))); ax.set_xticklabels(RORDER, rotation=30, ha="right")
ax.set_yticks(range(len(names))); ax.set_yticklabels([f"{a}  ({counts[a]})" for a in names])
ax.grid(False)
cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02); cb.set_label("hits ÷ expected (log₂)", color=TH.LABEL)
cb.outline.set_visible(False)
plt.savefig(f"{PLOTS}/hits_by_region_by_axis.png", dpi=170, bbox_inches="tight"); plt.show()
print("regions consistently above expectation (log2 > 0 on most axes):")
print(pd.Series((M > 0).mean(0), index=RORDER).round(2).to_string())""")

md(r"""## 5 · Distance to the nearest transcription start site

Signed distance from each variant to the nearest TSS, in the gene's orientation (negative =
upstream). Only the ±3 kb window is drawn, but each bar is a share of the set's **total**, so the
curves also show how much of each set lies near a TSS at all (variants farther away are in no
bar). SV hits by type against all tested SVs.""")

co(r"""fig, axs = plt.subplots(1, 2, figsize=(13, 3.6), gridspec_kw=dict(wspace=0.25), sharey=True)
b = np.arange(-3000, 3001, 200)
for ax, k, L in zip(axs, ["deletion", "insertion"], "AB"):
    t = sv[sv.kind == k]; h = t[t.hit]
    tw, hw = t[t.dist_tss.abs() <= 3000], h[h.dist_tss.abs() <= 3000]
    ax.hist(tw.dist_tss, bins=b, weights=np.full(len(tw), 1 / len(t)), histtype="step",
            color=REF, lw=1.3, label=f"all tested ({len(t):,})")
    ax.hist(hw.dist_tss, bins=b, weights=np.full(len(hw), 1 / len(h)), histtype="step",
            color=KIND[k], lw=2.2, label=f"GEA hits ({len(h)})")
    ax.axvline(0, color=TH.MUTED, lw=1)
    ax.set_xlabel("distance to nearest TSS (bp; negative = upstream)")
    TH.grid_only(ax, "y"); TH.panel(ax, L, f"SV {k}s", y=1.12); ax.legend(loc="upper right")
axs[0].set_ylabel("share of all variants in the set")
plt.savefig(f"{PLOTS}/sv_hits_tss_distance.png", dpi=170, bbox_inches="tight"); plt.show()
for k in KIND:
    t = sv[sv.kind == k]; near = lambda d: (d.dist_tss.abs() <= 1000).mean()
    print(f"{k:9s} within 1 kb of a TSS: hits {near(t[t.hit]):.3f}, tested {near(t):.3f}")""")

md(r"""## 6 · The SV hits, by region

Every SV hit with its region and the gene the region call is about (`gene` from the candidate
pool's classification — for a promoter, the gene whose promoter it is; for intergenic / TE /
gene desert, no host gene). *MAF* is the pool minor-allele frequency the GEA filtered on;
*minor_allele* / *founder_maf* are which allele is minor among the called founders and its frequency
there (the allele section 2c reads direction for). Sorted by region, then by p. Also written to
`genes/convergence/results{VSUF}/gea_sv_hits_by_region.csv`.""")

co(r"""# gene names from the v2 list's classification, joined on the event id (never on coordinates: SV units are events)
V = pd.read_csv(f"{V2}/v2_variants_classified.csv", low_memory=False, usecols=["unit", "gene", "nearest_gene"])
H = sv[sv.hit].merge(V.drop_duplicates("unit"), on="unit", how="left")
H["host_gene"] = np.where(H.region.isin(["CDS", "UTR / ncRNA exon", "intron", "promoter (≤1 kb)"]), H.gene, "")
H["region"] = pd.Categorical(H.region, RORDER, ordered=True)
H = H.sort_values(["region", "min_p"])
H["minor_allele"] = np.where(H.col0_minor, "Col-0", "non-Col-0")       # which allele is minor among the founders
cols = ["region", "kind", "size", "chrom", "pos", "host_gene", "nearest_gene", "MAF", "minor_allele", "founder_maf",
        "n_hit_axes", "hit_axes", "min_p"]
H[cols].to_csv(f"{RES}/gea_sv_hits_by_region.csv", index=False)
print(H.groupby(["region", "kind"], observed=True).size().unstack(fill_value=0).to_string())
H[cols].assign(MAF=H.MAF.round(3), founder_maf=H.founder_maf.round(3),
               min_p=H.min_p.map(lambda v: f"{v:.1e}")).reset_index(drop=True)""")

nb = new_notebook(); nb["cells"] = C
# history off: the shared ~/.ipython history.sqlite is often locked by another open kernel, which
# made a build die at startup and made IPython move the user's history file aside
ep = ExecutePreprocessor(timeout=3600, kernel_name="basic", startup_timeout=180,
                         extra_arguments=["--HistoryManager.enabled=False"])
ep.preprocess(nb, {"metadata": {"path": NBDIR}})
with open(OUT, "w") as f:
    nbf.write(nb, f)
print(f"[built+executed] {OUT}")
