#!/usr/bin/env python
"""Build + execute notebooks/ld/ld_decay_panels{VSUF}.ipynb: LD decay in the new panel vs the GrENE-net 231 SNP catalog.

Makes the paper figure `paper_figures/ld_decay_panels/ld_decay.{pdf,png}` ("Paper figure" cell). Load-only: reads
qc/results{VSUF}/ld_decay_panels_chr{1..5}.csv written by _compute_ld_decay_panels.py (panel version KMATE_PANEL,
lib.py; run order in _submit_ld_decay.sh). Under arch3v2 the notebook gets the suffix _arch3v2 and its exploratory
plots go to notebooks/plots_arch3v2/;
the paper figure is written to paper_figures/ only for PAPER_PANEL (arch3v2), otherwise to notebooks/plots/ld_decay_panels/.
Env: basic.
  KMATE_PANEL=arch3v2 /global/home/users/tbellg/miniforge3/envs/basic/bin/python qc/_build_ld_decay_panels_nb.py
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import nbformat as nbf
from nbformat.v4 import new_notebook, new_markdown_cell, new_code_cell
from nbconvert.preprocessors import ExecutePreprocessor
import lib

PAPER_PANEL = "arch3v2"          # the panel version the paper's figures show
FIG_DIR = "ld_decay_panels" if lib.PANEL == PAPER_PANEL else "../plots/ld_decay_panels"   # PS.save folder (in paper_figures/)
OUT = f"{lib.GEA}/notebooks/ld/ld_decay_panels{lib.VSUF}.ipynb"   # notebooks/ split into topic folders (2026-10-14)
RES = f"{lib.GEA}/qc/results{lib.VSUF}"
lib.check_version_dir(RES, "LD decay tables")
os.makedirs(os.path.dirname(OUT), exist_ok=True)

md_title = """# LD decay — new panel vs the old GrENE-net 231 SNP catalog

**Panel version: %s** (tables in `qc/results%s/`).

**Question**: does the new panel have the same LD structure as the GrENE-net phase-1 panel,
and if not, is the difference about *which sites* each panel contains or about *how genotypes are called*?

**Tracks** (same 231 founders, same filters):
Track names in the CSVs: `arch3_*` = the new panel, `grenenet_*` = the old GrENE-net panel.
- `arch3_q`, `grenenet_q` — each panel's SNPs passing the quality filters.
- `arch3_maf10`, `grenenet_maf10` — MAF >= 0.1, call rate >= 0.9. Kim et al. 2007 used 'non-singleton' SNPs in 19 accessions, which is MAF >= 2/19 ~ 10%%; with 231 founders the equivalent is a MAF floor, not a count of 2.
- `arch3_ns`, `grenenet_ns` (in the CSVs, not plotted) — non-singleton SNPs (minor-allele count >= 2, no MAF floor, call rate >= 0.9), the filter of Kim et al. 2007.
- `arch3_shared`, `grenenet_shared` — exact (pos, ref, alt) sites passing the filters in **both** panels,
  each evaluated with its **own** genotypes. `q` vs `q` mixes ascertainment and calling;
  `shared` vs `shared` isolates calling.

**Design**
- `q` and `shared` tracks: identical MAF >= 0.05 and call rate >= 0.9 in both panels (r² is bounded by the MAF difference of two
  sites, so unequal floors would make the curves incomparable). new-panel missingness is structured by
  founder (153/231 founders are PanGenie-genotyped from short reads).
- No positional thinning (it would destroy the <10 kb resolution). 5,000 random focal SNPs per chromosome and track
  (one random stream per track), every quality partner within 100 kb kept; distance bins 1-499 bp, then 1 kb to 25 kb.
  `n_pairs` counts focal-partner pairs (a pair of two focal SNPs counts twice).
- Founders are inbred: haploid 0/1 genotypes, pairwise-complete r² (pairs need >= 100 jointly called founders).
  Distance-0 pairs (multi-allelic decomposed records) excluded. Raw r², no small-sample correction
  (random baseline ~ 1/231).

SNPs only (ref and alt length 1); SVs/indels are excluded because their genotype calls are less reliable.

**Code**: `qc/_compute_ld_decay_panels.py`.""" % (lib.PANEL, lib.VSUF)

code_load = r"""
import os
import numpy as np, pandas as pd, matplotlib.pyplot as plt
plt.rcParams.update({'figure.dpi':110,'font.size':9,'axes.linewidth':0.6})
G = "%s"; RES = "%s"; VSUF = "%s"      # exploratory plots of the panel version go to notebooks/plots{VSUF}/
PLOTS = f"{G}/notebooks/plots{VSUF}"; os.makedirs(PLOTS, exist_ok=True)
MAXD = 25000                                     # plotted distance range (bp)
df = pd.concat([pd.read_csv(f"{RES}/ld_decay_panels_chr{c}.csv") for c in range(1, 6)], ignore_index=True)
df['mid'] = (df.bin_lo + df.bin_hi) / 2          # bp, bin centre
df.loc[df.bin_lo == 1, 'mid'] = 250                    # first bin spans 1-500 bp
print(sorted(df.chrom.unique()))
# genome-wide: pair-weighted mean across chromosomes
df['sum_r2'] = df.mean_r2.fillna(0) * df.n_pairs
gw = df.groupby(['track','bin_lo','bin_hi','mid'], as_index=False)[['sum_r2','n_pairs']].sum()
gw['mean_r2'] = gw.sum_r2 / gw.n_pairs
gw.pivot(index='bin_lo', columns='track', values='mean_r2').round(3).loc[lambda x: x.index < MAXD]
""" % (lib.GEA, RES, lib.VSUF)

code_paper = r"""
# Paper figure, exported to paper_figures/ld_decay_panels/ Style and rules: paper_style.py, paper_figures/CONVENTIONS.md.
# New-panel SNPs only (track arch3_maf10, the panel version run): MAF >= 0.1, call rate >= 0.9 (Kim et al. 2007 equivalent);
# pair-weighted genome-wide mean r2 per distance bin (0.5 kb first bin, then 1 kb) to 25 kb.
import sys
sys.path.insert(0, f"{G}/genes/convergence"); sys.path.insert(0, f"{G}/notebooks")
import plot_theme as TH, paper_style as PS
d = gw[(gw.track == 'arch3_maf10') & (gw.bin_hi <= MAXD)].sort_values('mid')
with PS.style():
    fig, ax = plt.subplots(figsize=(PS.HALF_W, 2.4))
    ax.plot(d.mid / 1000, d.mean_r2, color=TH.GREENS[2], lw=PS.LW)
    ax.set_xlim(0, 25); ax.set_ylim(0, None); ax.set_xlabel('Distance (kb)'); ax.set_ylabel('Mean $r^2$')
    PS.save(fig, '@FIG_DIR@', 'ld_decay'); plt.show()
print(d[['bin_lo', 'bin_hi', 'n_pairs', 'mean_r2']].round(3).to_string(index=False))
print("pairs:", f"{int(d.n_pairs.sum()):,}", "| r2 in the 24-25 kb bin:", round(float(d.mean_r2.iloc[-1]), 3))
""".replace("@FIG_DIR@", FIG_DIR)

code_plot = r"""
DISPLAY = {'arch3_q':'new panel', 'grenenet_q':'GrENE-net panel', 'arch3_maf10':'new panel', 'grenenet_maf10':'GrENE-net panel',
           'arch3_ns':'new panel', 'grenenet_ns':'GrENE-net panel', 'arch3_shared':'new panel (shared sites)', 'grenenet_shared':'GrENE-net panel (shared sites)'}
STYLE = {'arch3_q':('#1f77b4','-'), 'grenenet_q':('#d95f02','-'),
         'arch3_ns':('#1f77b4','-'), 'grenenet_ns':('#d95f02','-'),
         'arch3_maf10':('#1f77b4','-'), 'grenenet_maf10':('#d95f02','-'),
         'arch3_shared':('#1f77b4','--'), 'grenenet_shared':('#d95f02','--')}
fig, axes = plt.subplots(1, 3, figsize=(13, 3.6), sharey=True)
for ax, tracks, note in ((axes[0], ['arch3_q','grenenet_q'], 'MAF>=0.05, call rate>=0.9'),
                         (axes[2], ['arch3_maf10','grenenet_maf10'], 'MAF>=0.1 (Kim 2007 equivalent)'),
                         (axes[1], ['arch3_shared','grenenet_shared'], 'shared exact sites, MAF>=0.05')):
    for t in tracks:
        d = gw[gw.track == t]
        d = d[d.bin_hi <= MAXD]; ax.plot(d.mid/1000, d.mean_r2, color=STYLE[t][0], ls=STYLE[t][1], lw=1.6, label=DISPLAY[t])
    ax.set_xlim(0, 25); ax.set_xlabel('distance (kb)')
    ax.annotate(note, (0.97, 0.95), xycoords='axes fraction', ha='right', va='top')
    ax.legend(frameon=False, loc='upper right', bbox_to_anchor=(1, 0.88)); ax.grid(color='#e6e6e6', lw=0.5)
    for s in ('top','right'): ax.spines[s].set_visible(False)
axes[0].set_ylabel('mean r²'); axes[0].set_ylim(0, None)
fig.tight_layout(); fig.savefig(f"{PLOTS}/ld_decay_panels_genomewide.png", dpi=200); plt.show()
"""

code_chrom = r"""
fig, axes = plt.subplots(1, 5, figsize=(14, 3), sharey=True)
for ax, (c, d) in zip(axes, df.groupby('chrom')):
    for t in ['arch3_q','grenenet_q']:
        e = d[(d.track == t) & (d.bin_hi <= MAXD)]; ax.plot(e.mid/1000, e.mean_r2, color=STYLE[t][0], lw=1.4, label=DISPLAY[t])
    ax.set_xlim(0, 25); ax.annotate(c, (0.95, 0.95), xycoords='axes fraction', ha='right', va='top')
    ax.set_xlabel('distance (kb)'); ax.grid(color='#e6e6e6', lw=0.5)
    for s in ('top','right'): ax.spines[s].set_visible(False)
axes[0].set_ylabel('mean r²'); axes[0].legend(frameon=False)
fig.tight_layout(); fig.savefig(f"{PLOTS}/ld_decay_panels_by_chrom.png", dpi=200); plt.show()
"""

code_half = r"""
# distance at which mean r2 first falls to half of the mean r2 of the shortest bin (1-499 bp), log-linear interpolation
# between bin centres. Not corrected for background LD (r2 is still ~0.07 at 25 kb), so it depends on the first bin's
# width and on the MAF floor; it is also subject to focal-sampling noise (about +-50 bp).
def d_half(d):
    d = d.sort_values('mid'); target = d.mean_r2.iloc[0] / 2
    below = d[d.mean_r2 <= target]
    if below.empty: return np.nan
    j = d.index.get_loc(below.index[0])
    if j == 0: return d.mid.iloc[0]
    x0, x1 = np.log(d.mid.iloc[j-1]), np.log(d.mid.iloc[j]); y0, y1 = d.mean_r2.iloc[j-1], d.mean_r2.iloc[j]
    return float(np.exp(x0 + (target - y0) * (x1 - x0) / (y1 - y0)))
gw.groupby('track').apply(d_half).rename('distance_to_half_of_shortest_bin_r2_bp').round(0)
"""

nb = new_notebook(cells=[new_markdown_cell(md_title), new_code_cell(code_load),
                         new_markdown_cell("## Paper figure\n\nThe figure planned for the paper, in the paper style (`paper_style.py`, "
                                           "`paper_figures/CONVENTIONS.md`). Exported to `paper_figures/ld_decay_panels/ld_decay.{pdf,png}`. Mean r\u00b2 between new-panel SNPs "
                                           "(MAF \u2265 0.1, call rate \u2265 90%) by distance, genome-wide. Everything after this is the working analysis."),
                         new_code_cell(code_paper),
                         new_markdown_cell("## Genome-wide LD decay"), new_code_cell(code_plot),
                         new_markdown_cell("## Per chromosome"), new_code_cell(code_chrom),
                         new_markdown_cell("## Half-decay distance"), new_code_cell(code_half)])
ExecutePreprocessor(timeout=600, kernel_name="python3").preprocess(nb, {"metadata": {"path": os.path.dirname(OUT)}})
nbf.write(nb, OUT)
print("[saved]", OUT)
