#!/usr/bin/env python
"""One row per GS-AOP haplotype configuration (the genomes of aop_synteny.pdf), each marked by the panel allele that
carries it:
  22 kb event (Ra-0 type)          event unit 1628240 (8 member records at Chr4 1,353,800)
  +23.6 kb allele (Ler-1 type)     unit 1628241, Chr4 1,353,800 +23,562 bp (same haplotype, Truvari kept it apart)
  Caspian rearrangement (Anz-0)    unit 1628228, Chr4 1,341,934 REF 11,867 -> ALT 28,530 bp (Anz-0, Xan-1)
  Col-0 gene order                 none of the three (the reference allele at both positions)
Columns:
  frequency change   pool frequency (GEA layer, pool_gen9, the unit's member records summed) minus the founding
                     frequency, against garden pc3; line and Pearson r on the garden means (30 on arch3v2). Col-0 order = 1 minus
                     the three configurations (so its change mirrors theirs)
  AOP1 / AOP3        1001T expression (CPM, log2(CPM + 1) shown): the configuration's founders vs all other founders
                     with a genotype; Mann-Whitney and the lineage control of carrier_expression_test.py (300 control
                     genes, p_emp), both only when each group has >= 3 founders with expression
  glucosinolates     Katz et al. 2021 (eLife 10:e67784, Supplementary file 1, emmeans): each measured founder's share of
                     alkenyl / hydroxyalkyl / methylsulfinyl among the C3-C5 aliphatic GSLs, one bar per founder
No titles, no bold. Writes 177_AOP1/aop_configurations.{png,pdf} and scripts/out{lib.VSUF}/aop_configurations_summary.csv.
Panel (KMATE_PANEL): the unit ids above are arch3's; on another panel they are mapped by allele sequence
(aop_unit_map.py -> out{VSUF}/aop_unit_map.csv) and every pool / VCF / tile path comes from lib.
Env kmate, compute node."""
import os, sys
import numpy as np, pandas as pd, pysam, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__)); FOLD = os.path.dirname(HERE)
GS = "/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection"
for p in (f"{GS}/genes/convergence", f"{GS}/genes/dissection", GS):
    if p not in sys.path: sys.path.insert(0, p)
import lib                                                  # noqa: E402
import plot_theme as TH                                     # noqa: E402
import plot_variant_garden_grid as GG                       # noqa: E402
OUT = f"{HERE}/out{lib.VSUF}"                               # panel-dependent tables (aop_genotypes.py, aop_unit_map.py)
OUT0 = f"{HERE}/out"                                        # panel-independent (aop_chemotype.csv: Katz et al. 2021)
import plot_variant_garden_ribbon as GR                     # noqa: E402
import carrier_expression_test as CT                        # noqa: E402  (read-only: expression, mw, control_matrix)

AXIS = "pc3"
CONF = [("22 kb event", "Ra-0 type", 1628240), ("+23.6 kb allele", "Ler-1 type", 1628241),
        ("Caspian rearrangement", "Anz-0 type", 1628228), ("Col-0 gene order", "reference at both", None)]
if lib.PANEL != "arch3":                                    # the arch3 unit ids, mapped by allele sequence (aop_unit_map.py)
    _M = pd.read_csv(f"{OUT}/aop_unit_map.csv").set_index("configuration").unit.astype(int).to_dict()
    CONF = [(n, s, (_M[n] if u is not None else None)) for n, s, u in CONF]
CHEMO = {"alkenyl": "#C0392B", "hydroxyalkyl": "#2E7D32", "methylsulfinyl": "#7D3C98"}
# one colour per configuration, used in every column of its row (kept clear of the chemotype colours)
CCOL = {"22 kb event": "#1F5FA8", "+23.6 kb allele": "#17A2B8", "Caspian rearrangement": "#E69F00", "Col-0 gene order": "0.45"}

# ---- founders per configuration (panel genotypes)
G = pd.read_csv(f"{OUT}/aop_founder_genotypes.csv")
vf = pysam.VariantFile(lib.panel_vcf("Chr4"))               # the panel version's VCF
casp, casp_called = set(), set()
for r in vf.fetch("Chr4", 1341933, 1341934):
    if r.pos != 1341934: continue
    for ai, a in enumerate(r.alts, 1):
        if len(r.ref) == 11867 and len(a) == 28530:
            for s in vf.header.samples:
                gt = (r.samples[s].get("GT") or (None,))[0]
                if gt is not None: casp_called.add(int(s))
                if gt == ai: casp.add(int(s))
sets = {"22 kb event": set(G.founder[G.status == "carrier"]), "+23.6 kb allele": set(G.founder[G.status == "other_allele"]),
        "Caspian rearrangement": casp}
called = set(G.founder[G.status != "no_call"])
sets["Col-0 gene order"] = called - sets["22 kb event"] - sets["+23.6 kb allele"] - casp
print({k: len(v) for k, v in sets.items()}, "| Caspian carriers:", sorted(casp))

# ---- pool frequencies (GEA layer) and founding frequencies
PMX = lib.POOL_MATRICES                                     # the GEA pools of the panel version (30 gardens on arch3v2)
M = np.load(f"{PMX}/pool_gen9_nonsnp_af.npy", mmap_mode="r")
meta = pd.read_csv(f"{PMX}/pool_gen9_nonsnp.meta.csv", usecols=["site", "plot", "generation"])
assert not meta.site.isin(lib.EXCLUDED_SITES).any() or lib.PANEL == "arch3", "an excluded site (site 33) is in the pool table"
cl = GR.climate_series(AXIS); meta["clim"] = meta.site.map(cl)
AF, P0 = {}, {}
for name, _, u in CONF[:3]:
    cfg = {"chrom": "Chr4", "unit": u}; rows = GG.unit_rows(cfg)
    AF[name] = np.asarray(M[:, rows], dtype=float).sum(1); P0[name] = GG.plotted_p0(cfg)
AF["Col-0 gene order"] = 1 - sum(AF[k] for k, _, _ in CONF[:3]); P0["Col-0 gene order"] = 1 - sum(P0[k] for k, _, _ in CONF[:3])

# ---- expression (1001T, CPM per accession) and the lineage-control matrix
want = {"AT4G03070": "AOP1", "AT4G03050": "AOP3"}
X = CT.expression(list(want))                               # accession (int) x gene CPM: the project's one expression rule
ctl = CT.control_matrix()
K = pd.read_csv(f"{OUT0}/aop_chemotype.csv").set_index("founder")

def expr_test(gene, inn):
    r = X[gene]; a = [f for f in r.index if f in inn and f in called]; b = [f for f in r.index if f not in inn and f in called]
    out = dict(n_in=len(a), n_out=len(b), med_in=r.reindex(a).median(), med_out=r.reindex(b).median(), p=np.nan, p_lin=np.nan)
    if len(a) >= CT.MIN_N and len(b) >= CT.MIN_N:
        out["p"] = CT.mw(r.reindex(a).values, r.reindex(b).values)
        pc = np.array([CT.mw(ctl[c].reindex(a).values, ctl[c].reindex(b).values) for c in ctl.columns]); pc = pc[np.isfinite(pc)]
        out["p_lin"] = (np.sum(pc <= out["p"]) + 1) / (len(pc) + 1)
    return out, np.log2(r.reindex(a).values + 1), np.log2(r.reindex(b).values + 1)

fmt = lambda p: "n.a." if not np.isfinite(p) else (f"{p:.2g}" if p >= 0.001 else f"{p:.1e}")
norm, cmap = TH.climate_norm(AXIS), TH.climate_cmap(AXIS)
fig = plt.figure(figsize=(10.5, 2.15 * len(CONF) + 1.6))
gs = fig.add_gridspec(len(CONF) + 1, 4, height_ratios=[0.95] + [1] * len(CONF), width_ratios=[1.35, 1.1, 0.95, 0.95], wspace=0.45, hspace=0.6)
at = fig.add_subplot(gs[0, :])                              # haploblock track
ax = np.array([[fig.add_subplot(gs[i + 1, j]) for j in range(2)] for i in range(len(CONF))])   # frequency, glucosinolates
ex = [fig.add_subplot(gs[1:3, 2]), fig.add_subplot(gs[1:3, 3])]                                 # AOP1, AOP3: two rows tall
SUM = []
for i, (name, sub, u) in enumerate(CONF):
    inn = sets[name]; y = AF[name] - P0[name]
    # frequency change against pc3
    a = ax[i, 0]
    cc = CCOL[name]
    a.scatter(meta.clim, y, s=4, color=cc, lw=0, alpha=0.45, zorder=2)
    g = pd.DataFrame(dict(x=meta.clim, y=y, site=meta.site)).groupby("site").agg(x=("x", "first"), y=("y", "mean"))
    r_, p_ = stats.pearsonr(g.x, g.y); b = np.polyfit(g.x, g.y, 1); xx = np.linspace(g.x.min(), g.x.max(), 10)
    a.scatter(g.x, g.y, s=14, color=cc, edgecolor="white", lw=0.4, zorder=4)          # garden means
    a.plot(xx, np.polyval(b, xx), color=cc, lw=1.4, zorder=5); a.axhline(0, color="0.5", lw=0.6, ls=(0, (3, 2)))
    gs_ = g.sort_values("x"); thirds = [gs_.iloc[ix] for ix in np.array_split(np.arange(len(gs_)), 3)]
    a.text(0.0, 1.03, f"$r$ = {r_:+.2f}, $p$ = {fmt(p_)}; high-PC3 third {thirds[2].y.mean():+.3f}, low-PC3 third {thirds[0].y.mean():+.3f}",
           transform=a.transAxes, ha="left", va="bottom", fontsize=6.3, color="0.2")
    a.set_ylabel("frequency change\n(p − p0)", fontsize=7); a.tick_params(labelsize=6.5)
    if i == len(CONF) - 1: a.set_xlabel("climate PC3 (rises with summer temperature, r = 0.55 with bio10)", fontsize=7)
    a.annotate(f"{name}\n{sub}, {len(inn)} founders", xy=(-0.42, 0.5), xycoords="axes fraction", ha="right", va="center",
               fontsize=7.5, color=cc)
    row = dict(configuration=name, founders=len(inn), p0=P0[name], r_pc3=r_, p_pc3=p_, warm_third=thirds[2].y.mean(),
               cool_third=thirds[0].y.mean(), mean_change=g.y.mean())
    # glucosinolate composition, one stacked bar per measured founder
    a = ax[i, 1]; k = K.reindex(sorted(inn)).dropna(subset=["share_hydroxyalkyl"])
    k = k.sort_values(["share_hydroxyalkyl", "share_alkenyl"], ascending=False)
    if len(k):
        x = np.arange(len(k)); bot = np.zeros(len(k))
        for c_, col in CHEMO.items():
            v = k[f"share_{c_}"].to_numpy(); a.bar(x, v, bottom=bot, width=0.9, color=col, lw=0); bot += v
        a.bar(x, -0.06, bottom=0, width=0.9, color=cc, lw=0)          # the configuration's colour under its founders
        a.set_xlim(-0.6, max(len(k), 6) - 0.4); a.set_xticks([])
        a.set_xlabel(f"{len(k)} of {len(inn)} founders measured", fontsize=6.3)
    else:
        a.text(0.5, 0.5, "no founder measured", ha="center", va="center", transform=a.transAxes, fontsize=6.5); a.set_xticks([])
    a.set_ylim(-0.08, 1); a.set_yticks([0, 0.5, 1]); a.set_ylabel("share of aliphatic GSLs", fontsize=7); a.tick_params(axis="y", labelsize=6.5)
    ch = k.chemotype.value_counts() if len(k) else pd.Series(dtype=int)
    row.update({f"n_{c_}": int(ch.get(c_, 0)) for c_ in CHEMO}); SUM.append(row)
    for aa in ax[i]:
        for s_ in ("top", "right"): aa.spines[s_].set_visible(False)
# ---- expression: one panel per gene, the four configurations side by side; each rearranged configuration tested against
# the Col-0 order (the reference haplotype), Mann-Whitney + lineage control, only with >= 3 founders with data in both
REF = sets["Col-0 gene order"]
ORDER = ["Col-0 gene order", "22 kb event", "+23.6 kb allele", "Caspian rearrangement"]
def contrast(gene, inn):
    r = X[gene]; a_ = [f for f in r.index if f in inn]; b_ = [f for f in r.index if f in REF]
    o = dict(n=len(a_), med=r.reindex(a_).median(), p=np.nan, p_lin=np.nan)
    if inn is not REF and len(a_) >= CT.MIN_N and len(b_) >= CT.MIN_N:
        o["p"] = CT.mw(r.reindex(a_).values, r.reindex(b_).values)
        pc = np.array([CT.mw(ctl[c].reindex(a_).values, ctl[c].reindex(b_).values) for c in ctl.columns]); pc = pc[np.isfinite(pc)]
        o["p_lin"] = (np.sum(pc <= o["p"]) + 1) / (len(pc) + 1)
    return o, np.log2(r.reindex(a_).values + 1)
for a, (gene, sym) in zip(ex, want.items()):
    for k, name in enumerate(ORDER):
        o, v = contrast(gene, sets[name]); cc = CCOL[name]
        if len(v) >= 3:
            a.boxplot(v, positions=[k], widths=0.6, showfliers=False, medianprops=dict(color="0.1"), boxprops=dict(color="0.45"),
                      whiskerprops=dict(color="0.45"), capprops=dict(color="0.45"))
        if len(v):
            a.scatter(k + np.random.default_rng(k).uniform(-0.2, 0.2, len(v)), v, s=9, color=cc, lw=0, alpha=0.85, zorder=3)
        if name != ORDER[0]:                              # stacked inside the panel, above the data (ylim raised below)
            lab = (f"{name} vs Col-0 order\n$p$ = {fmt(o['p'])}, lineage $p$ = {fmt(o['p_lin'])}" if np.isfinite(o["p"])
                   else f"{name}\n{'no founder with data' if o['n'] == 0 else str(o['n']) + ' founders, not tested'}")
            a.text(0.03, 0.995 - 0.07 * (k - 1), lab, transform=a.transAxes, ha="left", va="top", fontsize=5.8, color=cc,
                   linespacing=1.1, zorder=6, bbox=dict(boxstyle="square,pad=0.1", fc="white", ec="none", alpha=0.85))
        for row in SUM:
            if row["configuration"] == name:
                row.update({f"{sym}_n_expr": o["n"], f"{sym}_median_cpm": o["med"], f"{sym}_p_vs_col0_order": o["p"],
                            f"{sym}_p_lineage_vs_col0_order": o["p_lin"]})
    lo_, hi_ = a.get_ylim(); a.set_ylim(lo_, hi_ + 0.45 * (hi_ - lo_))      # headroom for the test lines
    a.set_xticks(range(len(ORDER)))
    a.set_xticklabels([f"{n.replace('Caspian rearrangement', 'Caspian').replace('Col-0 gene order', 'Col-0 order')}\n{contrast(gene, sets[n])[0]['n']}"
                       for n in ORDER], fontsize=6.3, rotation=30, ha="right")
    for t, n in zip(a.get_xticklabels(), ORDER): t.set_color(CCOL[n])
    a.set_ylabel(f"{sym} expression, log2(CPM + 1)", fontsize=7); a.tick_params(axis="y", labelsize=6.5)
    for s_ in ("top", "right"): a.spines[s_].set_visible(False)

# ---- haploblock track: genes, the GEA LD-block partition (tile_cr50 block), the configuration alleles and linked SVs
from matplotlib.patches import Patch, FancyArrow
LO, HI = 1_322_000, 1_377_000
TILE = lib.GEA_TILE
BD = pd.concat([pd.read_csv(f"{TILE}/lfmm_{c}_gen9_{AXIS}.csv", usecols=["chrom", "pos", "block"]) for c in ("sv", "smallindel", "snp")])
BD = BD[(BD.chrom == "Chr4") & BD.pos.between(LO, HI)]
BL = BD.groupby("block").agg(start=("pos", "min"), end=("pos", "max"), n=("pos", "size")).sort_values("start")
HB = BD[BD.pos == 1353800].block.iloc[0]; hs_, he_ = BL.loc[HB, "start"], BL.loc[HB, "end"]
SYM = {"AT4G03050": "AOP3", "AT4G03060": "AOP2", "AT4G03070": "AOP1", "AT4G03080": "BSL1"}
GN = pd.read_csv(lib.TAIR10_GENES_TE, sep="\t", header=None, comment="#", usecols=[0, 2, 3, 4, 6, 8], names=["c", "t", "s", "e", "st", "a"])
GN = GN[(GN.c == "Chr4") & GN.t.isin(["gene", "pseudogene"]) & (GN.e > LO) & (GN.s < HI)]
GN = GN[GN.a.str.contains("protein_coding_gene|pseudogene")]
at.axvspan(hs_ / 1e3, he_ / 1e3, color=CCOL["22 kb event"], alpha=0.07, lw=0)
for k_, g_ in enumerate(GN.itertuples()):
    gid = g_.a.split("ID=")[1].split(";")[0]; nm = SYM.get(gid, gid); L_ = (g_.e - g_.s) / 1e3
    x0, w = (g_.s / 1e3, L_) if g_.st == "+" else (g_.e / 1e3, -L_)
    col = {"AOP3": "#2E7D32", "AOP2": "#C0392B", "AOP1": "#E67E22"}.get(nm, "0.6")
    at.add_patch(FancyArrow(x0, 2.75, w, 0, width=0.32, head_width=0.5, head_length=min(0.5, L_ / 3), length_includes_head=True, color=col, lw=0))
    at.text((g_.s + g_.e) / 2e3, 3.12 + 0.38 * (k_ % 2), nm, ha="center", va="bottom", fontsize=6, color=col if col != "0.6" else "0.35")
for k_, (b_, r_) in enumerate(BL.iterrows()):
    at.add_patch(plt.Rectangle((r_.start / 1e3, 1.55), max(r_.end - r_.start, 80) / 1e3, 0.28, color="0.45" if k_ % 2 else "0.78", lw=0))
at.add_patch(plt.Rectangle((hs_ / 1e3, 1.5), (he_ - hs_) / 1e3, 0.38, fill=False, ec=CCOL["22 kb event"], lw=1.2))
at.text(hs_ / 1e3 + 0.2, 2.18, f"haploblock {HB.split('_')[1]} ({hs_ / 1e3:,.1f} to {he_ / 1e3:,.1f} kb, {(he_ - hs_) / 1e3:.1f} kb, {int(BL.loc[HB, 'n'])} variants)",
        ha="left", va="center", fontsize=6.5, color=CCOL["22 kb event"])
at.text(LO / 1e3 - 0.3, 1.69, f"LD blocks ({len(BL)})", ha="right", va="center", fontsize=6.5, color="0.4")
# SVs linked to the 22 kb event: every other SV unit in the window with founder r2 >= 0.8 to it (carrier = any member record,
# founders called at both), from this panel's units (was a hard-coded arch3 list: 6 in the block, r2 0.82-0.87, + 1 next block)
sys.path.insert(0, f"{GS}/genes/convergence/v2")
import units as UN                                          # noqa: E402
_U = UN._units(); _ch = _U["chrom"].astype(str); _ps = _U["pos"].astype(np.int64)
_cand = [int(u) for u in np.flatnonzero((_ch == "Chr4") & (_ps >= LO) & (_ps <= HI) & (np.abs(_U["dlen"]) > 50))
         if u not in {c_[2] for c_ in CONF if c_[2] is not None}]
_fo, _car, _cal = UN.carrier_matrix([CONF[0][2]] + _cand)
def _r2(j):
    m = _cal[:, 0] & _cal[:, j]
    if m.sum() < 20 or _car[m, 0].std() == 0 or _car[m, j].std() == 0: return np.nan
    return float(np.corrcoef(_car[m, 0], _car[m, j])[0, 1] ** 2)
_L = pd.DataFrame(dict(unit=_cand, pos=_ps[_cand], r2=[_r2(j + 1) for j in range(len(_cand))]))
_L = _L[_L.r2 >= 0.8].sort_values("pos")
LINK, LINK_OUT = _L[_L.pos.between(hs_, he_)], _L[~_L.pos.between(hs_, he_)]
print(f"SVs linked to the 22 kb event (r2 >= 0.8): {len(LINK)} in its block, {len(LINK_OUT)} outside:\n{_L.round(3).to_string(index=False)}")
for p_ in LINK.pos: at.plot([p_ / 1e3] * 2, [0.35, 0.75], color="0.35", lw=1.2)
for p_ in LINK_OUT.pos: at.plot([p_ / 1e3] * 2, [0.35, 0.75], color="0.35", lw=1.2, ls=(0, (2, 1)))
at.plot([1353.8] * 2, [0.35, 1.25], color=CCOL["22 kb event"], lw=2.4); at.plot([1353.8 + 0.25] * 2, [0.35, 1.25], color=CCOL["+23.6 kb allele"], lw=2.4)
at.text(1354.4, 0.9, "22 kb event and +23.6 kb allele", fontsize=6, color=CCOL["22 kb event"], va="center")
at.add_patch(plt.Rectangle((1341.934, 1.0), 11.867, 0.16, color=CCOL["Caspian rearrangement"], lw=0))
at.text(1341.8, 1.08, "Caspian replacement allele (REF span)", fontsize=6, color=CCOL["Caspian rearrangement"], va="center", ha="right")
at.text(LO / 1e3 - 0.3, 0.75, "SVs", ha="right", va="center", fontsize=6.5, color="0.4")
for p_ in LINK_OUT.pos:
    at.text(p_ / 1e3 + 0.5, 0.55, "linked SV, " + ("next block" if p_ > he_ else "previous block"), fontsize=6, color="0.35", va="center")
if len(LINK):
    _rr = f"{LINK.r2.min():.2f}" if round(LINK.r2.min(), 2) == round(LINK.r2.max(), 2) else f"{LINK.r2.min():.2f} to {LINK.r2.max():.2f}"
    at.text(1331.2, 0.1, f"{len(LINK)} linked SV{'s' if len(LINK) > 1 else ''}, r2 {_rr} with the event",
            fontsize=6, color="0.35", va="center")
at.set_xlim(LO / 1e3, HI / 1e3); at.set_ylim(-0.15, 3.75); at.set_yticks([])
at.set_xlabel("Chr4 position in Col-0 (kb)", fontsize=7, labelpad=1); at.tick_params(axis="x", labelsize=6.5)
for s_ in ("top", "right", "left"): at.spines[s_].set_visible(False)
lg = fig.add_subplot(gs[3:, 2:]); lg.axis("off")          # the space under the expression panels holds the legend
lg.legend(handles=[Patch(color=c, label=k) for k, c in CHEMO.items()], loc="center", ncol=1,
           frameon=False, fontsize=7, title="glucosinolate class, Katz et al. 2021", title_fontsize=7)
for ext in ("png", "pdf"): lib.save_unlinked(fig, f"{FOLD}/aop_configurations.{ext}", dpi=300, bbox_inches="tight")
pd.DataFrame(SUM).to_csv(f"{OUT}/aop_configurations_summary.csv", index=False)
pd.set_option("display.width", 250); print(pd.DataFrame(SUM).round(4).to_string(index=False))
