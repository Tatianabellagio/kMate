#!/usr/bin/env python
"""Build and execute the Truvari event-collapse sensitivity notebook, and its paper figure.

Load-only. Reads, in the panel version's SV layer (lib.SV_ADAPTIVE, KMATE_PANEL):
  truvari_sweep_Chr{1..5}.csv        truvari_sweep.py (events per collapse setting)
  sv_sfs_alleles_vs_events.csv       sv_sfs_alleles_vs_events.py (carrier counts, alleles vs events)
  truvari_bubble_pos_range.csv       truvari_pos_range.py (POS spread inside a bubble; working analysis only)
Writes notebooks/panel_description/truvari_event_collapse_sensitivity{VSUF}.ipynb, its working plots in
notebooks/plots{VSUF}/, and the paper figure truvari_event_collapse.{pdf,png}: to
paper_figures/truvari_event_collapse_sensitivity/ for the panel the paper shows (PAPER_PANEL), otherwise to
notebooks/plots{VSUF}/paper_figures/truvari_event_collapse_sensitivity/, so a run on another panel never overwrites the
paper's file (the same rule as _build_insertion_cargo_rm_nb.py).
Env: basic. Usage: python _build_truvari_sweep_nb.py (driver: _submit_truvari_sweep.sh, last step).
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import nbformat as nbf
from nbformat.v4 import new_notebook, new_markdown_cell, new_code_cell
from nbconvert.preprocessors import ExecutePreprocessor
import lib

PAPER_PANEL = "arch3v2"          # the panel version the paper's figures show
SA = lib.SV_ADAPTIVE
lib.check_version_dir(SA, "SV layer dir")
OUT = f"{lib.GEA}/notebooks/panel_description/truvari_event_collapse_sensitivity{lib.VSUF}.ipynb"
PLOTS = f"{lib.GEA}/notebooks/plots{lib.VSUF}"
FIG_DIR = ("truvari_event_collapse_sensitivity" if lib.PANEL == PAPER_PANEL      # PS.save folder, relative to paper_figures/
           else f"../plots{lib.VSUF}/paper_figures/truvari_event_collapse_sensitivity")

md = f"""# How much do we collapse? Sensitivity of the Truvari event definition

Panel **{lib.PANEL}**. The panel stores one record per assembly path through a pangenome bubble, so one insertion can be
several records. We merge records into **events** with `truvari collapse` matching, *inside each bubble,
per type (insertion / deletion)*: two alleles merge if

- size similarity `min/max` >= **pctsize** (default 0.95),
- sequence similarity `(lenA + lenB - editdist) / (lenA + lenB)` >= **pctseq** (default 0.95; edlib on the
  inserted/deleted sequence, second sequence rotated by the position offset),
- `|POS_A - POS_B|` <= **refdist** (default 500 bp),

greedy, no chaining, representative = earliest position (`keep=first`). Code: `_build_event_map.py`;
this notebook reads the same functions re-run over a parameter grid (`truvari_sweep.py`, which asserts that the
default setting reproduces the saved `arch3_event_map.npz` exactly).

SV = |ref length - alt length| > 50 bp, all five chromosomes. Data: `{os.path.relpath(SA, lib.GEA)}/`."""

code_load = r"""
import glob, os, sys, numpy as np, pandas as pd, matplotlib.pyplot as plt
G = "%s"; SA = "%s"; PLOTS = "%s"; FIG_DIR = "%s"
os.makedirs(PLOTS, exist_ok=True)
sys.path.insert(0, f"{G}/genes/convergence"); sys.path.insert(0, f"{G}/notebooks")     # plot_theme, paper_style
import plot_theme as TH
TH.apply(); plt.rcParams['figure.dpi'] = 120
from matplotlib.colors import LinearSegmentedColormap
GREENRAMP = LinearSegmentedColormap.from_list('g', ['#CFE8CF', '#8CC98C', '#3F9B49', '#1B5E20'])
sw = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(f"{SA}/truvari_sweep_Chr*.csv"))], ignore_index=True)
assert sorted(sw.chrom.unique()) == ['Chr1', 'Chr2', 'Chr3', 'Chr4', 'Chr5']
key = ['factor','pctseq','pctsize','refdist','keep']
tot = sw.groupby(key, as_index=False).agg(n_events=('n_events','sum'), n_ins=('n_ins','sum'), n_del=('n_del','sum'),
        n_records=('n_records','sum'), n_bubbles=('n_bubbles','sum'), seconds=('seconds','sum'),
        max_members=('max_members','max'))
tot['_o'] = (tot.factor != 'default').astype(int)   # the default setting is also a grid / refdist point: keep one copy
tot = tot.sort_values('_o').drop_duplicates(['pctseq','pctsize','refdist','keep']).drop(columns='_o').reset_index(drop=True)
N_REC, N_BUB = int(tot.n_records.iloc[0]), int(tot.n_bubbles.iloc[0])
tot['records_per_event'] = N_REC / tot.n_events
print(f"{N_REC:,} SV records -> {N_BUB:,} bubbles (upper bound on collapse); records = no collapse")
dflt = tot[(tot.pctseq==0.95)&(tot.pctsize==0.95)&(tot.refdist==500)&(tot.keep=='first')].iloc[0]
print(f"DEFAULT (0.95/0.95/500/first): {int(dflt.n_events):,} events ({int(dflt.n_ins):,} insertions, {int(dflt.n_del):,} deletions) "
      f"= {dflt.records_per_event:.2f} records per event; collapsed {100*(1-dflt.n_events/N_REC):.1f}%% of records; "
      f"{dflt.n_events/N_BUB:.2f} events per bubble")
""" % (lib.GEA, SA, PLOTS, FIG_DIR)

code_grid = r"""
# P (events per pctseq x pctsize, refdist 500, keep first) comes from the paper-figure cell
sizes = list(P.columns); cm = GREENRAMP(np.linspace(0.0, 1.0, len(sizes)))
fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.9), sharex=True)
for c, z in zip(cm, sizes):
    axes[0].plot(P.index, P[z]/1000, marker='o', ms=5, lw=1.3, color=c, label=f"pctsize {z}")
    axes[1].plot(P.index, 100*(1 - P[z]/N_REC), marker='o', ms=5, lw=1.3, color=c)
axes[0].axhline(N_REC/1000, color=TH.FAINT, ls=':', lw=1); TH.note(axes[0], 'records (no collapse)', y=0.93, x=0.30)
axes[0].axhline(N_BUB/1000, color=TH.FAINT, ls=':', lw=1); TH.note(axes[0], 'bubbles (everything merged)', y=0.11, x=0.30)
for ax in axes:
    ax.axvline(0.95, color=TH.ACCENT, lw=0.9, ls='--', alpha=0.8)
    ax.set_xlabel('pctseq (sequence similarity), strict to loose')
axes[0].invert_xaxis()                       # shared x: strict (0.99) left, loose (0.5) right
axes[0].set_ylabel('events (thousands)'); axes[1].set_ylabel('SV records merged into another (%)')
axes[0].legend(loc='upper right', bbox_to_anchor=(1.0, 0.86), title=None)
TH.note(axes[1], 'default (pctseq 0.95)', y=0.50, x=0.17, color=TH.ACCENT)
TH.panel(axes[0], 'A'); TH.panel(axes[1], 'B')
fig.tight_layout(); fig.savefig(f"{PLOTS}/truvari_sweep_grid.png", dpi=200); plt.show()
P.astype(int)
"""

code_one = r"""
fig, axes = plt.subplots(1, 3, figsize=(13, 3.6))
a = tot[(tot.factor.isin(['grid','default'])) & (tot.pctseq==tot.pctsize) & (tot.refdist==500) & (tot.keep=='first')].sort_values('pctseq')
axes[0].plot(a.pctseq, a.n_events/1000, marker='o', ms=5, lw=1.3, color=TH.GREENS[1])
axes[0].plot(0.95, float(a[a.pctseq==0.95].n_events.iloc[0])/1000, 'o', ms=8, color=TH.ACCENT)
axes[0].axhline(N_REC/1000, color=TH.FAINT, ls=':', lw=1); TH.note(axes[0], 'records', y=0.97, x=0.02)
axes[0].axhline(N_BUB/1000, color=TH.FAINT, ls=':', lw=1); TH.note(axes[0], 'bubbles', y=0.12, x=0.02)
axes[0].set_xlabel('pctseq = pctsize'); axes[0].set_ylabel('events (thousands)'); axes[0].invert_xaxis()
r = tot[tot.factor.isin(['refdist','default'])].sort_values('refdist')
axes[1].plot(r.refdist, r.n_events/1000, marker='o', ms=5, lw=1.3, color=TH.GREENS[1])
axes[1].plot(500, float(r[r.refdist==500].n_events.iloc[0])/1000, 'o', ms=8, color=TH.ACCENT)
axes[1].set_xscale('log'); axes[1].set_xlabel('refdist (bp), pctseq = pctsize = 0.95'); axes[1].set_ylabel('events (thousands)')
d = tot[tot.factor=='default'].iloc[0]
axes[2].scatter(tot.n_events/1000, tot.seconds, s=22, color=TH.FAINT, edgecolor='none')
axes[2].scatter(d.n_events/1000, d.seconds, s=46, color=TH.ACCENT, edgecolor='none'); TH.note(axes[2], 'default', y=0.2, x=0.45, color=TH.ACCENT)
axes[2].set_xlabel('events (thousands)'); axes[2].set_ylabel('run time, five chromosomes summed (s)')
for ax, l in zip(axes, 'ABC'): TH.panel(ax, l)
fig.tight_layout(); fig.savefig(f"{PLOTS}/truvari_sweep_one_factor.png", dpi=200); plt.show()
tot[tot.factor.isin(['refdist','keep','default'])][['factor','pctseq','pctsize','refdist','keep','n_events','n_ins','n_del','records_per_event','seconds']].round(2)
"""

code_range = r"""
pr = pd.read_csv(f"{SA}/truvari_bubble_pos_range.csv")
print(f"{len(pr):,} (bubble, type) groups with >= 2 alleles")
print(pr.pos_range_bp.describe(percentiles=[.5,.75,.9,.99]).round(0).to_string())
for t in (0, 50, 500, 5000): print(f"  groups whose alleles span > {t} bp: {100*(pr.pos_range_bp > t).mean():.1f}%")
fig, ax = plt.subplots(figsize=(5.2, 3.5))
ax.hist(np.log10(pr.pos_range_bp.clip(lower=1)), bins=40, color=TH.GREENS[0], edgecolor='white', linewidth=0.4)
ax.axvline(np.log10(500), color=TH.ACCENT, lw=0.9, ls='--'); TH.note(ax, 'refdist = 500 bp', y=0.95, x=0.62, color=TH.ACCENT)
ax.set_xlabel('POS spread of alleles in one bubble and type, log10 (bp)'); ax.set_ylabel('groups')
fig.tight_layout(); fig.savefig(f"{PLOTS}/truvari_bubble_pos_range.png", dpi=200); plt.show()
"""

code_sfs = r"""
NAMES = {'alleles': 'alleles (panel records)', 'truvari_default': 'events, Truvari 0.95 / 0.95'}
COL = {'alleles': TH.MUTED, 'truvari_default': TH.GREENS[2]}
pairs = sf.groupby('unit').carriers.sum()
print(f"founder-allele carrier pairs {pairs['alleles']:,} vs founder-event carrier pairs {pairs['truvari_default']:,}: "
      f"{100*(pairs['alleles']/pairs['truvari_default'] - 1):.2f}% extra allele-carrier pairs (founders carrying more than one allele of an event)")
fig, axes = plt.subplots(1, 2, figsize=(11.5, 3.9))
w = 0.38; x = np.arange(len(LAB))
for u, off in (('alleles', -w/2), ('truvari_default', w/2)):
    axes[0].bar(x + off, frac[u].values, w*0.94, color=COL[u], label=NAMES[u], linewidth=0)
    axes[1].plot(x, frac[u].values, marker='o', ms=4.5, lw=1.4, color=COL[u], label=NAMES[u])
TH.grid_only(axes[0], 'y')
for ax in axes:
    ax.set_xticks(x); ax.set_xticklabels(LAB); ax.set_xlabel('founders carrying the unit (of 231)'); ax.legend(loc='upper right')
axes[0].set_ylabel('fraction of units'); axes[1].set_yscale('log'); axes[1].set_ylabel('fraction of units (log)')
TH.panel(axes[0], 'A'); TH.panel(axes[1], 'B')
fig.tight_layout(); fig.savefig(f"{PLOTS}/truvari_sfs_alleles_vs_events.png", dpi=200); plt.show()
summ = sf.groupby('unit').agg(n_units=('carriers','size'), singleton_frac=('carriers', lambda v: (v==1).mean()),
        median_carriers=('carriers','median'), mean_carriers=('carriers','mean'), common_ge_10pct=('carriers', lambda v: (v>=round(0.1*NF)).mean())).round(3)
summ
"""

code_sfs_type = r"""
t = sf.groupby(['unit','type']).agg(n=('carriers','size'),
        singleton_frac=('carriers', lambda v: (v==1).mean()), median_carriers=('carriers','median')).round(3)
t
"""

md_paper = r"""## Paper figure

The figure exported as `truvari_event_collapse.{pdf,png}` (to `paper_figures/truvari_event_collapse_sensitivity/` for
the panel the paper shows; style and rules: `paper_style.py`, `paper_figures/CONVENTIONS.md`). Everything below it is
the working analysis and is not exported.

- **A**: SV events as the Truvari thresholds are relaxed (refdist 500 bp, keep = first). Dotted lines: decomposed
  alleles (no merging) and pangenome bubbles (every allele in a bubble merged). Red dashed: the default, pctseq 0.95.
- **B**: carrier-count spectrum of SV alleles vs SV events (Truvari 0.95 / 0.95)."""

code_paper = r"""
import paper_style as PS
g = tot[tot.factor.isin(['grid','default']) & (tot.refdist==500) & (tot.keep=='first')]
P = g.pivot(index='pctseq', columns='pctsize', values='n_events').sort_index(ascending=False).sort_index(axis=1)
sf = pd.read_csv(f"{SA}/sv_sfs_alleles_vs_events.csv")
assert set(sf.unit) == {'alleles', 'truvari_default'}, "stale sv_sfs_alleles_vs_events.csv: rerun sv_sfs_alleles_vs_events.py"
NF = 231                                         # founders
EDGES = [1, 2, 3, 4, 6, 11, 21, 51, 101, NF + 1]
LAB = ['1', '2', '3', '4–5', '6–10', '11–20', '21–50', '51–100', f'101–{NF}']   # en dash ranges
frac = sf.assign(bin=pd.cut(sf.carriers, EDGES, right=False, labels=LAB)).groupby(['unit','bin'], observed=False).size().unstack(0)
assert int(frac.sum().sum()) == len(sf)          # every unit falls in a bin
frac = frac / frac.sum()

with PS.style():
    fig, (a, b) = plt.subplots(1, 2, figsize=(PS.FULL_W, 2.6), gridspec_kw=dict(wspace=0.3))
    for c, z in zip(GREENRAMP(np.linspace(0.0, 1.0, P.shape[1])), P.columns):
        a.plot(P.index, P[z]/1000, marker='o', color=c, label=f"{z}")
    for yv, lab, va, dy in ((N_REC, 'SV alleles', 'top', -2), (N_BUB, 'pangenome bubbles', 'bottom', 2)):
        a.axhline(yv/1000, color=TH.FAINT, ls=':', lw=PS.REF_LW)
        a.annotate(lab, (0.5, yv/1000), xycoords=('axes fraction', 'data'), xytext=(0, dy), textcoords='offset points',
                   ha='center', va=va, fontsize=PS.LEGEND, color=TH.MUTED)
    a.axvline(0.95, color=TH.ACCENT, lw=PS.REF_LW, ls='--')
    a.invert_xaxis(); a.set_ylim(0, None)
    a.set_xlabel('Sequence similarity threshold (pctseq)'); a.set_ylabel('SV events (thousands)')
    a.legend(title='Size similarity threshold (pctsize)', ncol=3, loc='upper right', bbox_to_anchor=(1.0, 0.86), columnspacing=1.2)
    w = 0.38; x = np.arange(len(LAB))
    for u, off, col, lab in (('alleles', -w/2, TH.MUTED, 'SV alleles'), ('truvari_default', w/2, TH.GREENS[2], 'SV events')):
        b.bar(x + off, frac[u].values, w*0.94, color=col, label=lab, linewidth=0)
    b.grid(False); b.grid(True, axis='y', linewidth=PS.THIN); b.set_axisbelow(True)   # TH.grid_only draws 0.7 pt
    b.set_xticks(x); b.set_xticklabels(LAB, rotation=45, ha='right', rotation_mode='anchor')
    b.set_xlabel(f'Carrier founders (of {NF})'); b.set_ylabel('Fraction of variants')
    b.legend(loc='upper right')
    PS.panel(a, 'A'); PS.panel(b, 'B')
    PS.save(fig, FIG_DIR, 'truvari_event_collapse'); plt.show()
# the numbers drawn
print("A: SV events at each pctseq (rows) x pctsize (columns), refdist 500, keep first"); print(P.astype(int).to_string())
print("B: fraction of units per carrier bin"); print(frac.round(4).to_string())
"""

nb = new_notebook(cells=[new_markdown_cell(md), new_code_cell(code_load.strip()),
    new_markdown_cell(md_paper), new_code_cell(code_paper.strip()),
    new_markdown_cell("## pctseq x pctsize (refdist 500, keep = first): collapse builds up as the thresholds are relaxed"), new_code_cell(code_grid.strip()),
    new_markdown_cell("## One factor at a time, and run time"), new_code_cell(code_one.strip()),
    new_markdown_cell("## Is the 500 bp `refdist` binding? POS spread inside a bubble"), new_code_cell(code_range.strip()),
    new_markdown_cell("## Site-frequency spectrum: alleles vs events\n\nCarrier count = founders (of 231) carrying the unit; an event is carried by a founder if it carries ANY member allele. Few founders carry two alleles of one event (printed below), so an event's count is close to the sum of its members' counts: merging moves units from the rare bins into higher-frequency bins."), new_code_cell(code_sfs.strip()), new_code_cell(code_sfs_type.strip())],
    metadata={"kernelspec": {"name": "python3", "display_name": "Python 3"}})

if __name__ == "__main__":
    ExecutePreprocessor(timeout=900, kernel_name="python3").preprocess(nb, {"metadata": {"path": os.path.dirname(OUT)}})
    nbf.write(nb, OUT)
    print("[saved]", OUT)
