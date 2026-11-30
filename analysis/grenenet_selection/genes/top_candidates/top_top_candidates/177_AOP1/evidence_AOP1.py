#!/usr/bin/env python
# arch3v2 VERSION (2026-10-23) of the arch3 script backed up at claude_scratch/arch3_dossiers_backup_20261023/top_candidates/top_top_candidates/177_AOP1/evidence_AOP1.py
# made by make_forks_inplace.py (port E): every panel-dependent path comes from lib (KMATE_PANEL=arch3v2: lib.CONV_RESULTS,
# lib.V2_LIST, lib.GEA_TILE, lib.POOL_MATRICES, lib.SV_ADAPTIVE, lib.panel_vcf, lib.DOSSIER_TOP); pools and gardens are
# counted from the data (site 33 excluded, asserted). The arch3 script is unchanged. Edit THIS file for AOP1's arch3v2 sheet.
"""AOP1 evidence sheet -- this gene's own copy of genes/convergence/candidate_evidence_figure.py, taken
2026-10-13. Edit THIS file for AOP1's nuances (here: AOP3 expression beside AOP1's, motif gains placed inside the insertion,
the Col-0 ATAC / DAP-seq caveat at the insertion point); it draws only this folder, so no other gene's sheet changes with it,
and later edits to the master do not reach it. Run: PY evidence_AOP1.py  (env kmate, compute node / sbatch).

What each panel shows, and the one table it reads (paths under analysis/grenenet_selection/):
  garden change   pool allele-frequency change (p - p0) at each plot's last sequenced generation against the garden's value
                  on the readable axis (the best axis when it is a bioclim variable, else the strongest significant bioclim
                  axis; audit.txt section 5 uses the same axis); line and r on the garden means (30 gardens, site 33 excluded).
                  common/results/pool_matrices_arch3v2/pool_gen9_nonsnp_af.npy (the GEA's own layer; an SV event = its member
                  records summed) and common/results/garden_climate.csv.
  trajectories    every plot per generation (dots), one line per garden, bold = mean of the lowest / highest third of
                  gardens. common/results/gen_matrices_arch3v2 (generations 1-3, flower-weighted per plot).
  locus           GEA -log10 p of every tested SNP and of the candidate on the readable axis
                  (r2_gea_nonsnp/.../tile_cr50_arch3v2 LFMM tables, raw p, each class from its own run; Bonferroni = 0.05 / tests
                  in that run). SNP colour = r2 with the candidate's carrier split (arch3v2 panel VCF, lib.panel_vcf); hollow = no single
                  founder SNP allele to take r2 from. Then the variant against Col-0, TF motifs lost / gained
                  (genes/convergence/results_arch3v2/tfbs/<SYM>_turnover.csv; for an SV event the union over its member alleles),
                  Col-0 ATAC peaks (atac_overlap) and DAP-seq peaks over the reference footprint (dapseq.csv here).
  extra panels    only when they pass adds(): 1001T expression, carriers vs non-carriers (Mann-Whitney + 300-gene lineage
                  control); flowering time (flowering.csv here); AtGenExpress stress response (atlas.csv here); drought
                  compendium (genes/convergence/results/drought_meta.csv: gene-level, panel-independent, shared).
Colours: one scale per climate axis across the project (plot_theme.climate_cmap / climate_norm over the gardens (lib.garden_climate: 30, site 33 excluded)).
Writes evidence.{pdf,png} in this folder. env: kmate, compute node.
"""
import os, sys, json, glob
import numpy as np, pandas as pd, pysam
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcol
from scipy import stats

FOLDER = os.path.dirname(os.path.abspath(__file__))     # this gene's dossier folder
_g = FOLDER
while os.path.basename(_g) != "genes": _g = os.path.dirname(_g)   # survives the folder being moved
HERE = os.path.join(_g, "convergence")
GS = os.path.abspath(os.path.join(HERE, "..", ".."))
for p in (HERE, GS, f"{GS}/notebooks", f"{GS}/genes/dissection"):
    if p not in sys.path: sys.path.insert(0, p)
import lib                                                        # noqa: E402
assert lib.PANEL == "arch3v2", "this is the arch3v2 fork: run with KMATE_PANEL=arch3v2 (the default)"
import paper_style as PS                                          # noqa: E402
import plot_theme as TH                                           # noqa: E402
import carrier_expression_test as CT                              # noqa: E402
import plot_variant_garden_grid as GG                             # noqa: E402
import plot_variant_garden_ribbon as GR                           # noqa: E402
from dapseq_binding import find_folder                            # noqa: E402
import plot_atac as PA        # noqa: E402  gene symbols; imported here, before any figure, because importing it resets rcParams

RES = lib.CONV_RESULTS                                  # results_arch3v2 (KMATE_PANEL)
V2 = lib.V2_LIST
TILE = lib.GEA_TILE                                     # tile_cr50_arch3v2
TOPTOP = f"{lib.DOSSIER_TOP}/top_top_candidates"
AXES = [f"bio{i}" for i in range(1, 12)] + [f"bio{i}" for i in range(12, 20)] + ["pc1", "pc2", "pc3"]

LDCMAP = mcol.LinearSegmentedColormap.from_list("ld", ["#D9D9D9", "#B9A6D3", "#7B5BA8", "#3F007D"])
LDWIN = 20000
C_SHORT, C_SV = TH.CLASS["smallindel"], TH.CLASS["sv"]

SPLIT = {**{a: ("cold", "warm") for a in ("bio1", "bio5", "bio6", "bio8", "bio9", "bio10", "bio11", "pc1", "pc3")},
         **{a: ("low", "high") for a in ("bio2", "bio3", "bio4", "bio7", "bio15", "pc2")},
         **{a: ("dry", "wet") for a in ("bio12", "bio13", "bio14", "bio16", "bio17", "bio18", "bio19")}}
AXLAB = {"bio1": "Annual mean temperature (°C)", "bio3": "Isothermality", "bio4": "Temperature seasonality",
         "bio6": "Min. temperature, coldest month (°C)", "bio8": "Mean temp., wettest quarter (°C)",
         "bio10": "Mean temp., warmest quarter (°C)", "bio11": "Mean temp., coldest quarter (°C)",
         "bio14": "Precipitation, driest month (mm)", "bio15": "Precipitation seasonality",
         "bio17": "Driest-quarter precipitation (mm)", "bio18": "Warmest-quarter precipitation (mm)",
         "pc1": "Climate PC1", "pc2": "Climate PC2", "pc3": "Climate PC3 (summer heat)",
         "bio2": "Mean diurnal range (°C)", "bio5": "Max. temperature, warmest month (°C)", "bio7": "Temperature annual range (°C)",
         "bio9": "Mean temp., driest quarter (°C)", "bio12": "Annual precipitation (mm)", "bio13": "Precipitation, wettest month (mm)",
         "bio16": "Wettest-quarter precipitation (mm)", "bio19": "Coldest-quarter precipitation (mm)"}

FT = {"FT10": f"{lib.PROJ}/data/arapheno_ft/ft_261.csv", "FT16": f"{lib.PROJ}/data/arapheno_ft/ft_262.csv"}
LW, TN = PS.LW, PS.THIN


# ---------------------------------------------------------------- data
def cand_cls(c):
    """the LFMM run a candidate belongs to: SVs the SV-only run, every other non-SNP (short indels, MNPs) the small-indel
    run -- the runs the Bonferroni lines, gea_pool.csv and the audits use. The pooled lfmm_nonsnp run gives other p."""
    return "sv" if c["vclass"] == "sv" else "smallindel"


def axis_cache(units):
    """unit x axis -log10 p from the unit's OWN class run (cand_cls), and the per-class Bonferroni per axis; cached,
    extended when new units are asked for. (candidate_axis_nlp.csv, the earlier cache, held pooled-run p.)"""
    f = f"{RES}/candidate_axis_nlp_byclass.csv"
    C = pd.read_csv(f) if os.path.exists(f) else pd.DataFrame(columns=["unit", "axis", "nlp", "cls"])
    need = sorted(set(units) - set(C.unit))
    if need:
        rows = []
        for ax in AXES:
            for k in ("sv", "smallindel"):
                d = pd.read_csv(f"{TILE}/lfmm_{k}_gen9_{ax}.csv", usecols=["unit", "pval"])
                d = d[d.unit.isin(need)]
                rows.append(pd.DataFrame(dict(unit=d.unit, axis=ax, nlp=-np.log10(d.pval.clip(lower=1e-300)), cls=k)))
            print(f"  axis cache: {ax}", flush=True)
        C = pd.concat([C] + rows, ignore_index=True).groupby(["unit", "axis", "cls"], as_index=False).nlp.max()
        C.to_csv(f, index=False)
    fb = f"{RES}/candidate_axis_bonf.csv"
    if not os.path.exists(fb):
        B = []
        for ax in AXES:
            n = {k: sum(1 for _ in open(f"{TILE}/lfmm_{k}_gen9_{ax}.csv")) - 1 for k in ("smallindel", "sv", "nonsnp")}
            B.append(dict(axis=ax, **{k: -np.log10(0.05 / v) for k, v in n.items()}))
        pd.DataFrame(B).to_csv(fb, index=False)
    return C, pd.read_csv(fb).set_index("axis")


_CPM = {}
def cpm_rows(genes):
    """gene -> CPM per accession (int ids) from the project's one expression rule (`CT.expression` = `lib.expression`:
    batch-corrected, length-normalised CPM, 0 kept, replicates averaged), the same scale as `CT.control_matrix()`;
    None for a gene not in the matrix. Cached: the matrix is read once per gene per run."""
    need = [g for g in genes if g not in _CPM]
    if need:
        X = CT.expression(need)
        _CPM.update({g: X[g] if g in X.columns else None for g in need})
    return {g: _CPM[g] for g in genes}


_VF = {}
def carriers(c):
    ch = c["chrom"]
    vf = _VF.setdefault(ch, pysam.VariantFile(lib.panel_vcf(ch)))
    return CT.carriers_for(vf, ch, c["sym"], int(c["pos"]), int(c["ref_len"]), int(c["alt_len"]))


# ---------------------------------------------------------------- LD at the locus
def uniq_snps(T):
    """SNP rows of ld_table at positions with exactly one SNP ALT allele (see snp_p)"""
    S = T[T.snp]
    return S[~S.pos.duplicated(keep=False)]


_SNPP = {}
def snp_p(axis, chrom, lo, hi):
    if axis not in _SNPP:
        _SNPP[axis] = pd.read_csv(f"{TILE}/lfmm_snp_gen9_{axis}.csv", usecols=["chrom", "pos", "pval"])
    d = _SNPP[axis]; d = d[(d.chrom == chrom) & d.pos.between(lo, hi)]
    return d.assign(nlp=-np.log10(d.pval.clip(lower=1e-300))).set_index("pos").nlp


_NSP = {}
def nonsnp_p(axis, chrom, lo, hi):
    """non-SNP units in a window, each with the p of its own class run (SV-only / small-indel), as cand_cls"""
    if axis not in _NSP:
        _NSP[axis] = pd.concat([pd.read_csv(f"{TILE}/lfmm_{k}_gen9_{axis}.csv",
                                            usecols=["chrom", "pos", "ref_len", "alt_len", "pval", "unit"]).assign(is_sv=k == "sv")
                                for k in ("sv", "smallindel")], ignore_index=True)
    d = _NSP[axis]; d = d[(d.chrom == chrom) & d.pos.between(lo, hi)]
    return d.assign(nlp=-np.log10(d.pval.clip(lower=1e-300)))


def ld_table(c, car, ref):
    """r2 of every panel record (each ALT allele) within +-LDWIN with the candidate's carrier split."""
    ch, pos = c["chrom"], int(c["pos"])
    vf = _VF.setdefault(ch, pysam.VariantFile(lib.panel_vcf(ch)))
    smp = list(vf.header.samples); fid = np.array([int(x) for x in smp])
    y = np.array([1.0 if f in car else (0.0 if f in ref else np.nan) for f in fid])
    rows = []
    for r in vf.fetch(ch, pos - LDWIN, pos + LDWIN):
        gt = np.array([(r.samples[x]["GT"] or (None,))[0] for x in smp], dtype=object)
        called = np.array([g is not None for g in gt])
        for ai, alt in enumerate(r.alts or (), 1):
            g = np.where(called, (gt == ai).astype(float), np.nan)
            ok = np.isfinite(g) & np.isfinite(y)
            if ok.sum() < 20 or g[ok].std() == 0 or y[ok].std() == 0: continue
            rr = np.corrcoef(g[ok], y[ok])[0, 1]
            snp = len(r.ref) == 1 and len(alt) == 1
            rows.append(dict(pos=r.pos, ref_len=len(r.ref), alt_len=len(alt), snp=snp, r2=rr ** 2))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- panels
def unit_r2(units, car, ref):
    """r2 of every non-SNP unit with the candidate's carrier split, keyed by unit id: an SV event = the union of its member
    records (v2/units.carrier_matrix, carriers / called over the members), a short indel = its one record. Replaces the
    join of per-record r2 on (pos, ref_len, alt_len), which is not unique (two records can share it) and mis-assigned r2."""
    p = f"{lib.GEA}/genes/convergence/v2"
    if p not in sys.path: sys.path.insert(0, p)
    import units as UN
    units = [int(u) for u in units]
    if not units: return pd.Series(dtype=float)
    fo, cr, cl = UN.carrier_matrix(units)
    fid = np.array([int(x) for x in fo]); y = np.array([1.0 if f in car else (0.0 if f in ref else np.nan) for f in fid])
    out = {}
    for j, u in enumerate(units):
        g = np.where(cl[:, j], cr[:, j].astype(float), np.nan); ok = np.isfinite(g) & np.isfinite(y)
        out[u] = (np.corrcoef(g[ok], y[ok])[0, 1] ** 2) if ok.sum() >= 20 and g[ok].std() > 0 and y[ok].std() > 0 else np.nan
    return pd.Series(out)


def p_fmt(p):
    return "n.a." if not np.isfinite(p) else (f"{p:.2g}" if p >= 1e-3 else f"{p:.1e}")


def corner(a, txt, loc="ur"):
    # per-panel test result, set above the axes (right-aligned) so it never sits on data
    a.text(1.0, 1.03, txt, transform=a.transAxes, ha="right", va="bottom", color="0.25", linespacing=1.1)


def garden(c, axis):
    D = GG.per_plot_af(c); p0 = GG.plotted_p0(c); cl = GR.climate_series(axis)
    D["clim"] = D.site.map(cl)
    return D.dropna(subset=["clim"]), p0, cl


def gea_layer(c, cl):
    """Panel A's one data source for every candidate: the pool layer the GEA tested, read from the GEA's own matrix
    (pool_gen9_nonsnp_af.npy: the GEA's pools (346 in arch3v2; counted and printed at run time), each plot at its latest sequenced generation; raw flower-weighted allele
    frequencies, the event's member records summed, flipped to the minor allele when the config asks), the same
    layer audit_candidate.py section 5 reads. Panel B keeps the generation 1-3 pools (garden()) -- it is the trajectory."""
    M = np.load(f"{lib.POOL_MATRICES}/pool_gen9_nonsnp_af.npy", mmap_mode="r")
    meta = pd.read_csv(f"{lib.POOL_MATRICES}/pool_gen9_nonsnp.meta.csv", usecols=["site", "plot", "generation"])
    rows = GG.unit_rows(c) if "unit" in c else [GG.store_row(c)]
    D = meta.assign(af=np.asarray(M[:, rows], dtype=float).sum(axis=1))      # a member NaN -> NaN, not a partial sum
    if GG.minor_is_col0(c): D["af"] = 1.0 - D["af"]
    D["site"] = D.site.astype(int); D["clim"] = D.site.map(cl)
    assert not D.site.isin(lib.EXCLUDED_SITES).any(), "an excluded site (site 33) is in the pool table"
    print(f"  GEA pool layer: {len(D)} pools, {D.site.nunique()} gardens ({lib.POOL_MATRICES})", flush=True)
    return D.dropna(subset=["clim", "af"])


def pan_change(a, D, p0, cl, axis):
    norm, cmap = TH.climate_norm(axis), TH.climate_cmap(axis); y = D.af - p0   # one scale per axis (lib.garden_climate gardens)
    a.scatter(D.clim, y, s=5, c=cmap(norm(D.clim)), lw=0, alpha=0.85, zorder=2)
    g = D.groupby("site").agg(y=("af", "mean"), x=("clim", "first")); g["y"] -= p0
    b = np.polyfit(g.x, g.y, 1); xx = np.linspace(D.clim.min(), D.clim.max(), 10)   # line and r: both on garden means
    a.plot(xx, np.polyval(b, xx), color="0.2", lw=LW, zorder=3)
    a.axhline(0, color="0.5", lw=TN, ls=(0, (3, 2)), zorder=1)
    r, p = stats.pearsonr(g.x, g.y)                       # one point per garden: mean change against its climate
    corner(a, f"r = {r:+.2f} ({len(g)} garden means)".replace("-", "–"))   # above the axes: no point hidden
    lo_, hi_ = float(y.min()), float(y.max()); step = 0.1 if hi_ - lo_ <= 0.8 else 0.2
    t0, t1 = np.floor(lo_ / step) * step, np.ceil(hi_ / step) * step
    a.set_yticks(np.round(np.arange(t0, t1 + step / 2, step), 2)); a.set_ylim(t0 - step * 0.15, t1 + step * 0.15)
    a.set_xlabel(AXLAB.get(axis, axis)); a.set_ylabel("Frequency change (p – p0)")


def pan_traj(a, D, p0, cl, axis):
    """one thin line per garden (mean of its pools per generation), coloured by the garden's value on the axis (same
    scale as the change panel); bold = mean of the lowest and of the highest third of gardens (the middle third
    is left out of the contrast, which a median split would blur)"""
    S = D.groupby(["site", "generation"]).agg(af=("af", "mean"), clim=("clim", "first")).reset_index()
    g = S.drop_duplicates("site").set_index("site").clim
    q1, q2 = np.quantile(g, [1 / 3, 2 / 3])
    norm, cmap = TH.climate_norm(axis), TH.climate_cmap(axis)   # one scale per axis (lib.garden_climate gardens)
    a.scatter(D.generation + np.random.default_rng(0).uniform(-0.12, 0.12, len(D)), D.af, s=1.5, c=cmap(norm(D.clim)),
              lw=0, alpha=0.35, zorder=0)                # every plot (pool): the support under each line
    for site, t in S.groupby("site"):
        a.plot([0] + list(t.generation), [p0] + list(t.af), color=cmap(norm(g[site])), lw=TN, alpha=0.55, zorder=1,
               marker="o", ms=1.8, mew=0)
    n0, n1 = SPLIT.get(axis, ("low", "high"))
    for nm, sel, v in ((f"{n0} third", g <= q1, cl.min()), (f"{n1} third", g >= q2, cl.max())):
        m = S[S.site.isin(g.index[sel])].groupby("generation").af.mean()   # each garden once
        col = cmap(norm(v))
        a.plot([0] + list(m.index), [p0] + list(m.values), color=col, lw=LW * 1.4, zorder=3, label=f"{nm} ({axis})",
               marker="o", ms=3.2, mec="white", mew=TN)
    a.set_xticks([0, 1, 2, 3]); a.set_xlabel("Generation"); a.set_ylabel("Minor-allele frequency")
    a.legend(loc="best", frameon=True, facecolor="white", edgecolor="none", framealpha=0.85, handlelength=1.0, borderaxespad=0.1)


def strip(a, groups, cols, ylabel):
    rng = np.random.default_rng(0)
    for i, (y, col) in enumerate(zip(groups, cols)):
        if len(y):
            a.boxplot([y], positions=[i], widths=0.5, showfliers=False, medianprops=dict(color="0.15", lw=LW),
                      boxprops=dict(color="0.5", lw=TN), whiskerprops=dict(color="0.5", lw=TN), capprops=dict(color="0.5", lw=TN))
            a.scatter(i + rng.uniform(-0.15, 0.15, len(y)), y, s=5, color=col, lw=0, alpha=0.75, zorder=3)
    a.set_ylabel(ylabel); a.grid(axis="x", visible=False)


def pan_expr(a, c, car, ref, gene=None, name=None):
    gene, name = gene or c["gene"], name or c["sym"]
    v = cpm_rows([gene])[gene]
    if v is None:
        a.axis("off"); corner(a, f"{name}: not in the 1001T matrix"); return
    zero = [int(((v == 0) & v.index.isin(s)).sum()) for s in (ref, car)]
    v = CT.detected(v)
    cc = [x for x in v.index if x in car and np.isfinite(v[x])]; rr = [x for x in v.index if x in ref and np.isfinite(v[x])]
    yc, yr = np.log2(v.reindex(cc).values + 1), np.log2(v.reindex(rr).values + 1)
    strip(a, [yr, yc], ["0.6", TH.ACCENT], f"{name} expression\nlog2(CPM + 1)")
    y0_, y1_ = a.get_ylim(); a.set_ylim(y0_, y1_ + 0.32 * (y1_ - y0_))    # headroom: the test result sits inside
    z = lambda n: f" ({n} at 0)" if n else ""
    a.set_xticks([0, 1]); a.set_xticklabels([f"non-carriers\n{len(rr)}{z(zero[0])}", f"carriers\n{len(cc)}{z(zero[1])}"])
    p = CT.mw(v.reindex(cc).values, v.reindex(rr).values)
    if np.isfinite(p):
        CTL = CT.control_matrix()
        pc = np.array([CT.mw(CTL[g].reindex(cc).values, CTL[g].reindex(rr).values) for g in CTL.columns]); pc = pc[np.isfinite(pc)]
        txt = f"p = {p_fmt(p)}, lineage p = {p_fmt((np.sum(pc <= p) + 1) / (len(pc) + 1))}"
        a.text(0.98, 0.97, txt, transform=a.transAxes, ha="right", va="top", color="0.25", linespacing=1.1)
    else:
        a.text(0.98, 0.97, "not testable", transform=a.transAxes, ha="right", va="top", color="0.25")
    a.set_xlim(-0.6, 1.6)


def pan_flowering(a, c, car, ref, folder):
    f = f"{folder}/flowering.csv"
    F = pd.read_csv(f).set_index("phenotype") if os.path.exists(f) else None
    keep = [k for k in FT if F is None or (k in F.index and F.loc[k, "p_emp"] * 2 < 0.05)] or list(FT)   # the significant ones
    P = {k: pd.read_csv(FT[k]).groupby("accession_id").phenotype_value.mean() for k in keep}
    groups, cols, ticks = [], [], []
    for k, y in P.items():
        groups += [y.reindex([x for x in ref if x in y.index]).dropna().values, y.reindex([x for x in car if x in y.index]).dropna().values]
        cols += ["0.6", TH.ACCENT]; ticks += [f"non\n{k}", f"carr.\n{k}"]
    strip(a, groups, cols, "Days to flowering")
    a.set_xticks(range(len(ticks))); a.set_xticklabels(ticks); a.set_xlim(-0.6, len(ticks) - 0.4)
    if F is not None:
        corner(a, "\n".join(f"{k}: {F.loc[k, 'lmm_beta_days']:+.1f} d, empirical p {p_fmt(F.loc[k, 'p_emp'])}".replace("-", "–")
                            for k in keep if k in F.index), "ur")


def pan_stress(a, A, fig):
    keep = sustained(A)
    M = stress_matrix(A)
    # fixed +-2 log2 (4-fold): the same scale on every gene's sheet, so a response reads the same colour everywhere;
    # not sampled = grey, not white (white is "no change")
    cmap = plt.get_cmap("RdBu_r").copy(); cmap.set_bad("0.85")
    im = a.imshow(np.ma.masked_invalid(M.to_numpy()), aspect="auto", cmap=cmap, vmin=-2, vmax=2)
    a.set_yticks(range(len(M))); a.set_yticklabels(M.index, fontsize=5.5)
    from matplotlib.patches import Rectangle
    for i, r in enumerate(M.index):
        if r in keep:
            a.add_patch(Rectangle((-0.5, i - 0.5), M.shape[1], 1, fill=False, edgecolor="black", lw=LW))
            a.get_yticklabels()[i].set_color("black")
    a.set_xticks(range(len(M.columns))); a.set_xticklabels([f"{t:g}" for t in M.columns], rotation=90); a.set_xlabel("Hours of treatment")
    if 3.0 in list(M.columns) and any(r.startswith("Heat") for r in M.index):    # heat ends at 3 h, recovery after
        j3 = list(M.columns).index(3.0)
        for i, r in enumerate(M.index):
            if r.startswith("Heat"): a.plot([j3 + 0.5, j3 + 0.5], [i - 0.5, i + 0.5], color="black", lw=TN)
    a.grid(False)
    cb = fig.colorbar(im, ax=a, fraction=0.04, pad=0.02, extend="both"); cb.set_label("log2 fold change"); cb.outline.set_linewidth(TN)


# ---------------------------------------------------------------- locus stack (GEA + LD, motifs, ATAC, DAP-seq, genes)
def same_site_others(c, ref):
    """non-carrier founders without Col-0 sequence at the candidate: another allele at the same position, or a structural
    allele (>= 50 bp length change) covering at least half of the candidate's REF span (an insertion point: any SV over it).
    A small indel, or an SV nested in a small part of a long span, leaves the founder's Col-0 sequence mostly intact and does
    not count. The schematic's top row reads 'non-carriers' (with this count) when any exist."""
    ch, pos = c["chrom"], int(c["pos"]); end = pos + max(int(c["ref_len"]), 1) - 1; span = end - pos + 1
    vf = _VF.setdefault(ch, pysam.VariantFile(lib.panel_vcf(ch)))
    out = set()
    for r in vf.fetch(ch, max(0, pos - 25_000), end):                 # records starting up to 25 kb upstream can span it
        a, b = r.pos, r.pos + len(r.ref) - 1
        if b < pos or a > end: continue
        for ai, alt in enumerate(r.alts or (), 1):
            if len(r.ref) == 1 and len(alt) == 1: continue             # SNPs
            if a != pos and (abs(len(alt) - len(r.ref)) < 50 or (min(b, end) - max(a, pos) + 1) < 0.5 * span): continue
            out |= {int(x) for x in vf.header.samples if (r.samples[x].get("GT") or (None,))[0] == ai}
    return out & set(ref)                      # carriers are not in ref, so the tested allele itself never counts                      # carriers are not in ref, so the tested allele itself never counts                      # carriers are not in ref, so the tested allele itself never counts                      # carriers are not in ref, so the tested allele itself never counts


STACK_WIN = 2500


def tfbs_tables(c):
    base = f"{RES}/tfbs/{c['sym']}"
    pool = f"{RES}/tfbs/pool/{c['gene']}_{int(c['pos'])}_{int(c['ref_len'])}_{int(c['alt_len'])}"
    if not os.path.exists(f"{base}_hits.csv") and os.path.exists(f"{pool}_hits.csv"): base = pool
    T = pd.read_csv(f"{base}_turnover.csv") if os.path.exists(f"{base}_turnover.csv") and os.path.getsize(f"{base}_turnover.csv") > 1 else pd.DataFrame()
    H = pd.read_csv(f"{base}_hits.csv") if os.path.exists(f"{base}_hits.csv") else pd.DataFrame()
    if len(T): T = T[T.effect.isin(["LOST", "GAINED"])]
    if len(H): H = H[H.kept & (H.seq == "ref")]
    return T, H


_DPK = {}
def dap_peaks(chrom, lo, hi, tf_agis):
    """(tf_agi, start, end) of every passing DAP-seq peak of these TFs in [lo, hi]."""
    import dapseq_binding as DB
    if "P" not in _DPK: _DPK["P"] = DB.Peaks()
    P = _DPK["P"]; a, b = P.bounds[int(str(chrom).replace("Chr", ""))]
    st = P.st[a:b]; i0 = np.searchsorted(st, lo - DB.PEAK_W); i1 = np.searchsorted(st, hi, side="right")
    tf = P.tf[P.ex[a + i0:a + i1]]; s0 = st[i0:i1]
    keep = np.isin(tf, list(tf_agis))
    return pd.DataFrame(dict(tf_agi=tf[keep], start=s0[keep], end=s0[keep] + DB.PEAK_W - 1))


GRAF = f"{lib.SV_ADAPTIVE}/graffite"
TECOL = {"DNA": "#2F7A80", "LTR": "#6A4C93", "RC": "#A0582A", "LINE": "#8A7A2A", "SINE": "#8A7A2A", "other": "0.6"}


def te_record(c):
    """the GraffiTE classification row of the candidate's record (chrom, pos, |size|)."""
    if "R" not in _POOL:
        _POOL["R"] = pd.read_csv(f"{GRAF}/sv_repeat_class_records.csv",
                                 usecols=["id", "chrom", "pos", "kind", "size_bp", "seq_len", "span_te", "top_family",
                                          "top_superfamily", "top_div", "dominant", "hprc_type", "unshared_bp", "is_rep"])
    R = _POOL["R"]; size = abs(int(c["alt_len"]) - int(c["ref_len"]))
    r = R[(R.chrom == c["chrom"]) & (R.pos == int(c["pos"])) & (R.size_bp == size)]
    return r.sort_values("is_rep", ascending=False).iloc[0] if len(r) else None


def te_hits(ids):
    """RepeatMasker hits (query begin/end, family, class) for these record ids; one pass over the masking output, cached."""
    f = f"{RES}/candidate_te_hits.csv"
    C = pd.read_csv(f) if os.path.exists(f) else pd.DataFrame(columns=["id", "begin", "end", "family", "cls", "div"])
    need = set(ids) - set(C.id)
    if need:
        rows = []
        for fo in sorted(glob.glob(f"{GRAF}/mask/chunk_*/repeatmasker_dir/*.out")):
            with open(fo) as fh:
                for line in fh:
                    t = line.split()
                    if len(t) > 10 and t[4] in need:
                        rows.append(dict(id=t[4], begin=int(t[5]), end=int(t[6]), family=t[9], cls=t[10], div=float(t[1])))
        C = pd.concat([C, pd.DataFrame(rows)], ignore_index=True)
        for i in need - set(C.id): C = pd.concat([C, pd.DataFrame([dict(id=i, begin=0, end=0, family="", cls="none", div=np.nan)])])
        C.to_csv(f, index=False)
    return C[C.id.isin(ids) & (C.cls != "none")]


def te_color(cls):
    return TECOL.get(str(cls).split("/")[0], TECOL["other"]) if str(cls).split("/")[0] in TECOL else (
        "0.75" if str(cls) in ("Simple_repeat", "Low_complexity", "Satellite") else TECOL["other"])


def merge_iv(iv):
    out = []
    for a0, b0, nm in sorted(iv):
        if out and a0 <= out[-1][1]: out[-1] = (out[-1][0], max(out[-1][1], b0), out[-1][2] | {nm})
        else: out.append((a0, b0, {nm}))
    return out


_CARGO = {}
CARGO_MIN = 0.05                                          # a copied gene earns a row at >= 5% of the inserted sequence
def cargo_genes(c):
    """(L, rows) for an insertion that carries copies of TAIR10 genes (plot_sv_cargo.insertion_cargo: blastn of the
    inserted sequence vs TAIR10, >= 80% identity, >= 100 bp), else None. Rows: >= CARGO_MIN of the insertion, at most 5."""
    k = c["unit"]
    if k not in _CARGO:
        rl, al = int(c["ref_len"]), int(c["alt_len"])
        out = None
        if c.get("vclass") == "sv" and al - rl >= 50 and rl <= 2:
            import plot_sv_cargo as PSC
            alts, L, _, R, _, _ = PSC.insertion_cargo(c)
            alt = next(a for _, a in alts if len(a) == al)          # the allele plot_sv_cargo draws
            ins = alt[rl:].upper()
            far = [r for r in R if not r["local"] and r["cov"] >= CARGO_MIN * L][:2]
            R = local_cargo_rows(c, ins) + far                       # AOP1 sheet: local rows include the pseudogenes
            out = (L, R, ins) if R else None
        _CARGO[k] = out
    return _CARGO[k]


AOP_REGION = (1_335_000, 1_372_000)
LOCAL_NAMES = {"AT4G03050": "AOP3", "AT4G03060": "AOP2", "AT4G03063": "AT4G03063", "AT4G03070": "AOP1", "AT4G03080": "BSL1"}


def local_cargo_rows(c, ins):
    """the AOP-cluster features the inserted sequence copies, pseudogenes included (lib.load_genes() has protein-coding
    genes only, which left AOP2 out): blastn of the insertion against the Col-0 region AOP_REGION (e < 1e-20, dust off).
    The AOPs are paralogues, so every stretch of the insertion also hits the other AOPs at lower identity: each insertion
    bp is given to its BEST hit only (highest bitscore), and a feature's copy is the insertion bp whose best hit lands in
    its body (>= 200 bp runs). Rows in Col-0 order."""
    import subprocess, tempfile, plot_sv_cargo as PSC
    lo_, hi_ = AOP_REGION
    with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR", "/tmp")) as td:
        open(f"{td}/q.fa", "w").write(f">ins\n{ins}\n")
        open(f"{td}/s.fa", "w").write(f">reg\n{pysam.FastaFile(PSC.SC.REF_FA).fetch(c['chrom'], lo_ - 1, hi_)}\n")
        out = subprocess.run([PSC.BLASTN, "-task", "blastn", "-query", f"{td}/q.fa", "-subject", f"{td}/s.fa", "-evalue", "1e-20",
                              "-dust", "no", "-outfmt", "6 qstart qend sstart send pident length bitscore"], capture_output=True, text=True).stdout
    H = pd.DataFrame([l.split("\t") for l in out.strip().split("\n") if l], columns=["qs", "qe", "ss", "se", "pid", "len", "bits"]).astype(float)
    L_ = len(ins); best = np.full(L_ + 1, -1); bb = np.zeros(L_ + 1)
    for i, h in enumerate(H.itertuples()):               # best hit per insertion bp
        q = np.arange(int(h.qs), int(h.qe) + 1); m = h.bits > bb[q]; best[q[m]] = i; bb[q[m]] = h.bits
    qq = np.flatnonzero(best >= 0); hb = H.iloc[best[qq]]
    fr = (qq - hb.qs.to_numpy()) / np.maximum(hb.qe.to_numpy() - hb.qs.to_numpy(), 1)
    sp = hb.ss.to_numpy() + fr * (hb.se.to_numpy() - hb.ss.to_numpy()) + lo_ - 1      # Col-0 position of each insertion bp
    H["s0"] = H[["ss", "se"]].min(axis=1) + lo_ - 1; H["s1"] = H[["ss", "se"]].max(axis=1) + lo_ - 1
    g = pd.read_csv(lib.TAIR10_GENES_TE, sep="\t", header=None, comment="#",
                    names=["chrom", "src", "feat", "start", "end", "score", "strand", "frame", "attr"])
    g = g[(g.chrom == c["chrom"]) & g.feat.isin(["gene", "pseudogene"])].assign(id=lambda d: d.attr.str.extract(r"ID=([^;]+)")[0])
    rows = []
    for gid, nm in LOCAL_NAMES.items():
        q = g[g.id == gid].iloc[0]
        m = (sp >= q.start) & (sp <= q.end)
        segs = [s_ for s_ in PSC.merge([[x, x] for x in qq[m]]) if s_[1] - s_[0] >= 200]
        if not segs: continue
        inseg = np.zeros(L_ + 1, bool)
        for a_, b_ in segs: inseg[a_:b_ + 1] = True
        k = m & inseg[qq]; hk = hb[k]
        fwd = np.mean((hk.se >= hk.ss).to_numpy() == (q.strand == "+")) >= 0.5
        rows.append(dict(gene=gid, sym=nm, label=nm, segs=segs, cov=int(k.sum()), local=True, fwd=bool(fwd),
                         pid=float(hk.pid.mean()), gcov=len(np.unique(np.round(sp[k]))) / (q.end - q.start + 1),
                         pseudo=q.feat == "pseudogene"))
    return rows


def cargo_height(c):
    cg = cargo_genes(c)
    return 0.0 if cg is None else 0.2 + 0.15 * (len(cg[1]) + 1) + 0.42    # bar + motif row + one row per gene + gap / axis labels


def motifs_in_insertion(c, ins):
    """kept motif hits lying wholly inside the inserted sequence, placed on it. tfbs_turnover stores such hits at the
    insertion point (they have no Col-0 coordinate), so each is located by its matched sequence (either strand); a hit
    whose sequence is not found in this allele (another ALT allele of the event was scanned) is dropped and counted."""
    T, _ = tfbs_tables(c)
    H = pd.read_csv(f"{RES}/tfbs/{c['sym']}_hits.csv")
    K = H[(H.seq == "alt") & H.kept & H.in_alt_allele].copy()
    rc = lambda x: x.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    K["x"] = [(ins.find(m.upper()) if ins.find(m.upper()) >= 0 else ins.find(rc(m.upper()))) for m in K.matched]
    lost = int((K.x < 0).sum()); K = K[K.x >= 0]
    gained = set(zip(T[T.effect == "GAINED"].motif, T[T.effect == "GAINED"].strand)) if len(T) else set()
    K = K[[(m, s_) in gained for m, s_ in zip(K.motif, K.strand)]]      # the turnover table's gains, not REF-shared motifs
    return K.drop_duplicates(["motif", "x"]), lost


def pan_cargo(fig, a, aD, c, CG, TEH, L_seq, xpos, te_fams):
    """the inserted sequence, expanded to the panel width: its repeat segments (the box above, to scale) and one row
    per TAIR10 gene it copies, arrows in the copy's orientation; zoom lines from the insertion box."""
    from matplotlib.patches import Rectangle, ConnectionPatch
    import plot_sv_cargo as PSC
    L, R, ins = CG
    a.set_xlim(0, L * 1.28); a.set_ylim(len(R) + 1.5, -0.6)
    a.add_patch(Rectangle((0, -0.22), L, 0.44, facecolor="white", edgecolor=C_SV, lw=TN * 2))
    for h in TEH.itertuples():
        a.add_patch(Rectangle(((h.begin - 1) / L_seq * L, -0.22), (h.end - h.begin + 1) / L_seq * L, 0.44,
                              facecolor=te_color(h.cls), edgecolor="none"))
    a.text(L * 1.01, 0, te_fams if te_fams else "", ha="left", va="center", color="0.4", fontsize=5)
    MI, nmiss = motifs_in_insertion(c, ins)               # motif gains, at their place in the inserted sequence
    a.scatter(MI.x + MI.length / 2, np.ones(len(MI)), marker="^", s=12, color=C_SV, lw=0, zorder=3)
    fam = MI.family.value_counts()
    INF = pd.read_csv(f"{lib.PROJ}/data/motifs/Ath_TF_binding_motifs_information.txt", sep="\t")
    ndap = int(MI.motif.isin(set(INF.Gene_id[INF.Method == "DAP"])).sum())
    a.text(L * 1.01, 1, f"{ndap} DAP-seq motifs; " + ", ".join(f"{k} ×{v}" for k, v in fam.head(2).items()) + (", …" if len(fam) > 2 else ""),
           ha="left", va="center", color=C_SV, fontsize=5)
    if nmiss: print(f"  {nmiss} in-insertion motif hits not found in the drawn allele", flush=True)
    for i, r in enumerate(R, start=2):
        col = "0.35" if r["local"] else "#B9770E"           # AOP1's copy drawn like the other local copies
        for s_, e_ in r["segs"]:
            if e_ - s_ < 150: continue
            if r.get("pseudo"):                           # a Col-0 pseudogene: outlined, as in the gene track
                a.add_patch(Rectangle((s_, i - 0.22), e_ - s_, 0.44, facecolor="white", edgecolor=col, lw=TN * 1.5))
            else:
                PSC.gene_arrow(a, s_, e_, i, "+" if r["fwd"] else "-", col, h=0.5)
        a.text(L * 1.01, i, f"{r['gcov']:.0%} of the {'pseudogene' if r.get('pseudo') else 'gene'}, {r['pid']:.0f}% id" + ("" if r["local"] else ", elsewhere"),
               ha="left", va="center", color=col, fontsize=5)
    a.set_yticks(range(len(R) + 2))
    a.set_yticklabels(["inserted seq.", f"motifs gained ({len(MI)})"] + [f"{r['sym']} copy" for r in R])
    a.get_yticklabels()[1].set_color(C_SV)
    for tl, r in zip(a.get_yticklabels()[2:], R):
        tl.set_color("0.35" if r["local"] else "#B9770E")
    a.tick_params(axis="y", length=0)
    step = 5000 if L > 12000 else 2000 if L > 4000 else 500
    a.set_xticks(np.arange(0, L + 1, step)); a.set_xticklabels([f"{v / 1e3:g}" for v in np.arange(0, L + 1, step)])
    a.tick_params(axis="x", length=2, pad=1)
    a.set_xlabel("position in the inserted sequence (kb)", labelpad=1)
    a.grid(False)
    for k_, sp_ in a.spines.items(): sp_.set_visible(k_ == "bottom")
    a.spines["bottom"].set_bounds(0, L); a.spines["bottom"].set_linewidth(TN)
    # zoom from the insertion point on the Chr4 axis above (a small apex just over this panel) to the expanded sequence
    fx = a.transAxes.inverted().transform(aD.transData.transform((xpos, 0)))[0]
    a.plot([fx], [1.16], marker="v", ms=3, color=C_SV, transform=a.transAxes, clip_on=False)
    for xe_ in (0, L):
        fig.add_artist(ConnectionPatch((fx, 1.14), (xe_, -0.22), coordsA=a.transAxes, coordsB=a.transData,
                                       color=C_SV, lw=TN, alpha=0.5))


_STACK = {}
CLS_LAB = {"smallindel": "indels/MNPs", "sv": "SVs", "nonsnp": "non-SNPs"}


def pan_stack(fig, ax_in, x0, y0, w, c, car, ref, axis, BON, folder, letter_xy, cut=None):
    """`cut` (bp): the tracks under the GEA panel (schematic, motifs, ATAC, DAP-seq) stop there, at the GEA panel's
    scale and left edge, so positions still line up; the freed width on the right goes to the drought panel."""
    from matplotlib.patches import Polygon, Rectangle
    ch, pos, rl, al = c["chrom"], int(c["pos"]), int(c["ref_len"]), int(c["alt_len"])
    kind = ("sub" if rl == al else "del" if (rl > al and al <= 2) else "ins" if (al > rl and rl <= 2) else "rep")
    is_del = kind in ("del", "rep")
    lo, hi = pos - STACK_WIN, pos + max(rl, 1) + STACK_WIN
    lo, hi = pos - 12_500, pos + 12_500                   # AOP1 sheet: the AOP cluster (AT4G03040, AOP3 | AOP1, BSL1) in view
    hl = min(hi, max(cut, pos + max(rl, 1) + 200)) if cut else hi    # right end of the lower tracks
    wl = w * (hl - lo) / (hi - lo)
    _STACK["lower_w"] = wl
    fp0, fp1 = ((pos + 1, pos + rl - 1) if kind in ("del", "rep") else (pos, pos + rl - 1) if kind == "sub" else (pos, pos))
    f = f"{folder}/dapseq.csv"
    DS = pd.DataFrame()                                   # AOP1 sheet: no DAP-seq track (4 unannotated TFs at the junction)
    fams = (DS.groupby("family").agg(tfs=("tf_agi", list), stress=("is_stress_tf", "any"), n=("tf_agi", "size"))
            .sort_values(["stress", "n"], ascending=False)) if len(DS) else pd.DataFrame()
    GOC = ["go_cold", "go_ABA", "go_water_deprivation", "go_salt", "go_osmotic", "go_heat", "go_hypoxia"]
    nfam = (sum(1 for g in GOC if g in DS and DS[g].astype(bool).any()) + 1) if len(DS) else 0
    hG, hS, hM, hA, hD, hg = 1.25, 0.55, 0.01, 0.48, 0.02, 0.16
    hg = 0.42                                            # AOP1 sheet: room for the pseudogene names under the track
    CG = cargo_genes(c) if kind == "ins" else None        # an insertion that carries genes: expanded under the schematic
    hX = cargo_height(c) if CG else 0.0
    ys = np.cumsum([0, hg + 0.04, hG + 0.05, hS + 0.05, hM + 0.06, hA + 0.08, hD, (hX + 0.45) if CG else 0])
    aE = ax_in(x0, y0 + ys[0], w, hg); aG = ax_in(x0, y0 + ys[1], w, hG); aS = ax_in(x0, y0 + ys[2], wl, hS)
    aM = ax_in(x0, y0 + ys[3], wl, hM); aA = ax_in(x0, y0 + ys[4], wl, hA); aD = ax_in(x0, y0 + ys[5], wl, hD)
    vis = max(fp1 - fp0, (hi - lo) / 300)
    b0, b1 = ((fp0, fp1) if is_del else (pos - vis / 2, pos + vis / 2))
    for a in (aG, aM, aA, aD):
        a.axvspan(b0 / 1e3, b1 / 1e3, color=TH.ACCENT, alpha=0.06, lw=0, zorder=0)
    for a in (aS, aM, aA, aD): a.tick_params(axis="y", length=0)
    for a in (aG, aS, aM, aA, aD, aE):
        a.set_xlim(lo / 1e3, (hi if a in (aG, aE) else hl) / 1e3)
        if a is not aD: a.tick_params(axis="x", labelbottom=False, length=0)
    # GEA + LD
    T = ld_table(c, car, ref)
    sp = snp_p(axis, ch, lo, hi)
    U = uniq_snps(T)                                      # founder SNP positions with exactly one SNP allele: r2 well defined
    one = sp.index.isin(U.pos) & ~sp.index.duplicated(keep=False)
    S = U.set_index("pos").loc[sp.index[one], ["r2"]].assign(nlp=sp.values[one]).reset_index()
    N = nonsnp_p(axis, ch, lo, hi)
    N = N.assign(r2=N.unit.map(unit_r2(N.unit.unique(), car, ref)).astype(float))   # by unit id (never the pos / length key)
    assert N.unit.is_unique, "a non-SNP unit appears twice in the window"
    me = N[N.unit == c["unit"]].nlp.max(); N = N[N.unit != c["unit"]]
    norm = mcol.Normalize(0, 1)
    nor2 = sp[~one]                                      # every other tested SNP (split / multiallelic position, or too few founders called): hollow
    aG.scatter(nor2.index / 1e3, nor2.values, s=9, facecolors="white", edgecolors="0.6", lw=0.4, zorder=1)
    d = S.sort_values("r2", na_position="first")
    aG.scatter(d.pos / 1e3, d.nlp, s=9, c=[LDCMAP(norm(v)) for v in d.r2], edgecolors="0.55", lw=0.2, zorder=2)
    aG.scatter([pos / 1e3], [me], s=60, marker="D", facecolors=TH.ACCENT, edgecolors="black", lw=TN, zorder=6)
    snp_bonf = -np.log10(0.05 / len(_SNPP[axis]))
    v_ = pd.concat([S[["pos", "nlp"]], nor2.reset_index()])
    v_ = v_[v_.nlp >= snp_bonf]                             # every SNP above the SNP Bonferroni line, ringed
    aG.scatter(v_.pos / 1e3, v_.nlp, s=14, facecolors="none", edgecolors="black", lw=TN * 1.4, zorder=5)
    cls = cand_cls(c)
    aG.axhline(snp_bonf, color="0.35", lw=TN, ls=(0, (3, 2))); aG.axhline(BON.loc[axis, cls], color=C_SV, lw=TN, ls=(0, (3, 2)))
    hi_b = snp_bonf >= BON.loc[axis, cls]                 # label each line on its outer side so the two never collide
    aG.text(0.005, snp_bonf, "Bonferroni, SNPs", transform=aG.get_yaxis_transform(), color="0.35",
            va="bottom" if hi_b else "top", fontsize=PS.LEGEND, bbox=dict(boxstyle="square,pad=0.1", facecolor="white", edgecolor="none", alpha=0.85), zorder=7)
    aG.text(0.005, BON.loc[axis, cls], f"Bonferroni, {CLS_LAB.get(cls, cls)}", transform=aG.get_yaxis_transform(), color=C_SV,
            va="top" if hi_b else "bottom", fontsize=PS.LEGEND, bbox=dict(boxstyle="square,pad=0.1", facecolor="white", edgecolor="none", alpha=0.85), zorder=7)
    aG.set_ylim(0, max(np.nanmax(np.r_[S.nlp.to_numpy(), nor2.to_numpy(), [me]]), snp_bonf) * 1.12)
    aG.set_ylabel(f"–log10 p ({axis})")
    Wf, Hf = fig.get_size_inches()
    cax = fig.add_axes([(x0 + w + 0.05) / Wf, 1 - (y0 + ys[1] + hG * 0.95) / Hf, 0.06 / Wf, hG * 0.85 / Hf])
    cb = fig.colorbar(plt.cm.ScalarMappable(cmap=LDCMAP, norm=norm), cax=cax); cb.set_label("r² with candidate")
    cb.outline.set_linewidth(TN)
    rec = te_record(c)
    TEH = te_hits([rec["id"]]) if rec is not None else pd.DataFrame(columns=["begin", "end", "family", "cls", "div"])
    te_fams = ""
    if rec is None: te_txt = "TE content: record not classified"
    elif not len(TEH): te_txt = "no repeat in the sequence (RepeatMasker)"; te_fams = "no TE"
    else:
        fam = TEH.assign(bp=TEH.end - TEH.begin + 1).groupby(["family", "cls"]).agg(bp=("bp", "sum"), div=("div", "min")).sort_values("bp", ascending=False)
        L_ = max(abs(al - rl), 1)
        te_txt = "; ".join(f"{f_} ({c_}) {min(100, 100 * r_['bp'] / L_):.0f}%, {r_['div']:.0f}% divergent" for (f_, c_), r_ in fam.head(2).iterrows())
        if len(fam) > 2: te_txt += f"; +{len(fam) - 2} more"
        tef = [f_ for (f_, c_) in fam.index if str(c_).split("/")[0] not in ("Simple_repeat", "Low_complexity", "Satellite")]
        te_fams = ", ".join(tef[:2]) if tef else "simple repeat"
    # an SV event: its member alleles (length change) and how many founders carry each
    allele_txt = ""
    try:
        mem = CT.event_member_keys(c["sym"], pos, al)
    except Exception:
        mem = None
    if mem and len(mem) > 1:
        vf = _VF.setdefault(ch, pysam.VariantFile(lib.panel_vcf(ch)))
        def exact_carriers(mp, mr, ma):                   # founders carrying exactly this allele (CT.carriers allows a 5% size tolerance)
            n_ = 0
            for r_ in vf.fetch(ch, mp - 1, mp):
                if r_.pos != mp or len(r_.ref) != mr: continue
                for ai, alt_ in enumerate(r_.alts or (), 1):
                    if len(alt_) == ma:
                        n_ += sum(1 for x in vf.header.samples if (r_.samples[x].get("GT") or (None,))[0] == ai)
            return n_
        cnt = sorted(((ma - mr, exact_carriers(mp, mr, ma)) for mp, mr, ma in mem), key=lambda t: -t[1])
        allele_txt = " · alleles " + ", ".join(f"{d_:+,} ({n_})".replace("-", "–") for d_, n_ in cnt if n_ > 0)
    # schematic: Col-0 above, carriers below, the triangle is what carriers lack (deletion) or carry extra (insertion)
    yr, yc = 0.75, -0.75
    aS.plot([lo / 1e3, hi / 1e3], [yr, yr], color="0.35", lw=LW)
    def te_box(x0_, w_, y_, L_):                          # the classified allele's repeat segments, to scale within a box
        for h in TEH.itertuples():
            aS.add_patch(Rectangle((x0_ + w_ * (h.begin - 1) / L_, y_ - 0.16), w_ * (h.end - h.begin + 1) / L_, 0.32,
                                   facecolor=te_color(h.cls), edgecolor="none"))
    L_seq = int(rec["seq_len"]) if rec is not None else max(rl, al)
    mid = (fp0 + fp1) / 2
    if kind == "del":
        aS.add_patch(Rectangle((fp0 / 1e3, yr - 0.16), (fp1 - fp0) / 1e3, 0.32, facecolor="white", edgecolor=TH.ACCENT, lw=TN * 2))
        te_box(fp0 / 1e3, (fp1 - fp0 + 1) / 1e3, yr, L_seq)
        aS.plot([lo / 1e3, fp0 / 1e3], [yc, yc], color="0.35", lw=LW); aS.plot([fp1 / 1e3, hi / 1e3], [yc, yc], color="0.35", lw=LW)
        aS.add_patch(Polygon([(fp0 / 1e3, yr - 0.16), (fp1 / 1e3, yr - 0.16), (mid / 1e3, yc)], closed=True,
                             facecolor=TH.ACCENT, alpha=0.18, edgecolor="none"))
        aS.plot([fp0 / 1e3] * 2, [yc - 0.12, yc + 0.12], color="0.35", lw=LW); aS.plot([fp1 / 1e3] * 2, [yc - 0.12, yc + 0.12], color="0.35", lw=LW)
        aS.text(mid / 1e3, yr + 0.3, f"{fp1 - fp0 + 1:,} bp" + (f", {te_fams}" if te_fams else "") + allele_txt, ha="center", va="bottom", color=TH.ACCENT)
    elif kind == "ins":
        aS.plot([lo / 1e3, hi / 1e3], [yc, yc], color="0.35", lw=LW)
        wv = (hi - lo) * 0.05
        aS.add_patch(Polygon([(pos / 1e3, yr), ((pos - wv) / 1e3, yc + 0.16), ((pos + wv) / 1e3, yc + 0.16)], closed=True,
                             facecolor=C_SV, alpha=0.2, edgecolor="none"))
        aS.add_patch(Rectangle(((pos - wv) / 1e3, yc - 0.16), 2 * wv / 1e3, 0.32, facecolor="white", edgecolor=C_SV, lw=TN * 2))
        te_box((pos - wv) / 1e3, 2 * wv / 1e3, yc, L_seq)
        if CG:                                            # the expansion below says what it carries
            aS.text((pos + wv) / 1e3 + (hi - lo) / 1e3 * 0.01, yc + 0.35, f"+{al - rl:,} bp" + allele_txt, ha="left", va="center", color=C_SV)
            aXp = ax_in(x0, y0 + ys[6] + 0.62, w, hX - 0.42)    # under the Chr4 axis: every track above stays in Col-0 coordinates
            aS.plot([pos / 1e3], [yc - 0.42], marker="v", ms=3, color=C_SV)
        else:
            aS.text(pos / 1e3, yc - 0.3, f"+{al - rl:,} bp" + (f", {te_fams}" if te_fams else "") + allele_txt, ha="center", va="top", color=C_SV)
    elif kind == "rep":                                   # replacement: each allele its own box over the same span
        x0_, w_ = fp0 / 1e3, (fp1 - fp0 + 1) / 1e3
        aS.plot([lo / 1e3, fp0 / 1e3], [yc, yc], color="0.35", lw=LW); aS.plot([fp1 / 1e3, hi / 1e3], [yc, yc], color="0.35", lw=LW)
        aS.add_patch(Rectangle((x0_, yr - 0.16), w_, 0.32, facecolor="white", edgecolor=TH.ACCENT, lw=TN * 2))
        aS.add_patch(Rectangle((x0_, yc - 0.16), w_, 0.32, facecolor="white", edgecolor=C_SV, lw=TN * 2))
        aS.add_patch(Polygon([(x0_, yr - 0.16), (x0_ + w_, yr - 0.16), (x0_ + w_, yc + 0.16), (x0_, yc + 0.16)], closed=True,
                             facecolor="0.85", alpha=0.5, edgecolor="none"))
        longer_ref = rl >= al
        te_box(x0_, w_, yr if longer_ref else yc, L_seq)
        aS.text(mid / 1e3, yr + 0.3, f"{rl - 1:,} bp" + (f", {te_fams}" if (te_fams and longer_ref) else ""), ha="center", va="bottom", color=TH.ACCENT)
        aS.text(mid / 1e3, yc - 0.3, f"{al - 1:,} bp" + (f", {te_fams}" if (te_fams and not longer_ref) else "") + allele_txt, ha="center", va="top", color=C_SV)
    else:                                                 # same-length substitution (MNP)
        aS.plot([lo / 1e3, hi / 1e3], [yc, yc], color="0.35", lw=LW)
        for y_, col in ((yr, TH.ACCENT), (yc, C_SV)):
            aS.plot([pos / 1e3] * 2, [y_ - 0.22, y_ + 0.22], color=col, lw=LW * 2)
        aS.text(pos / 1e3, yr + 0.3, f"{rl} bp substitution", ha="center", va="bottom", color=TH.ACCENT)
    n_oth = len(same_site_others(c, ref))                 # founders with another allele here are not Col-0
    top = f"Col-0 ({len(ref)})" if not n_oth else f"non-carriers ({len(ref)})\n({n_oth} other allele)"
    aS.set_ylim(-1.5, 1.5); aS.set_yticks([yr, yc]); aS.set_yticklabels([top, f"carriers ({len(car)})"]); aS.grid(False)
    for sp_ in aS.spines.values(): sp_.set_visible(False)
    # motifs: unchanged grey, lost (red, down) / gained (green, up)
    TT, HH = tfbs_tables(c)
    if len(HH):
        u = HH[~HH.span_variant] if "span_variant" in HH else HH
        aM.scatter(u.gstart / 1e3, np.zeros(len(u)), marker="|", s=25, color="0.6", lw=TN * 1.5)
    if CG and len(TT): TT = TT[~TT.in_alt_allele.astype(bool)]   # gains inside the insertion are drawn in the expansion
    for eff, yv, mk, col in (("LOST", -1, "v", TH.ACCENT), ("GAINED", 1, "^", C_SV)):
        t = TT[TT.effect == eff] if len(TT) else pd.DataFrame()
        if len(t): aM.scatter(t.gstart / 1e3, np.full(len(t), yv), marker=mk, s=14, color=col, lw=0)
    nl = int((TT.effect == "LOST").sum()) if len(TT) else 0; ng = int((TT.effect == "GAINED").sum()) if len(TT) else 0
    aM.set_ylim(-1.7, 1.7); aM.set_yticks([1, 0, -1]); aM.set_yticklabels([f"gained ({ng})", "motifs", f"lost ({nl})"]); aM.grid(False)
    for sp_ in aM.spines.values(): sp_.set_visible(False)
    aM.set_visible(False)                                 # AOP1 sheet: flanks gain / lose no motif; the insertion's gains are in the expansion
    # ATAC peaks per tissue (Col-0)
    import atac_overlap as AO
    ps, pe, _, tm = AO.load_peaks()[ch]; k = (pe >= lo) & (ps <= hi)
    for j, t in enumerate(AO.TISSUES):
        for s0, e0, on in zip(ps[k], pe[k], tm[k][:, j]):
            if not on: continue
            aA.add_patch(Rectangle((s0 / 1e3, j - 0.3), (e0 - s0) / 1e3, 0.6, facecolor=TH.TISSUE[t], edgecolor="none"))
    aA.set_yticks(range(4)); aA.set_yticklabels(AO.TISSUES); aA.set_ylim(3.6, -0.6); aA.grid(axis="y", visible=False)
    aA.set_ylabel("ATAC", rotation=90, ha="center", va="center")
    aA.yaxis.set_label_coords(-(x0 - 0.12) / wl, 0.5)    # group labels upright at the page edge: clear of any row name
    # DAP-seq by what the TFs are related to (their abiotic-stress GO terms); named where they bind over the variant
    name = dict(zip(DS.tf_agi, DS.tf_name)) if len(DS) else {}
    GO = [("cold", "go_cold"), ("ABA", "go_ABA"), ("water deficit", "go_water_deprivation"), ("salt", "go_salt"),
          ("osmotic", "go_osmotic"), ("heat", "go_heat"), ("hypoxia", "go_hypoxia")]
    rows_ = [(lab, set(DS.loc[DS[col].astype(bool), "tf_agi"])) for lab, col in GO if len(DS) and col in DS and DS[col].astype(bool).any()]
    stress_tfs = set().union(*[t for _, t in rows_]) if rows_ else set()
    other = set(DS.tf_agi) - stress_tfs if len(DS) else set()
    if len(DS):
        Pk = dap_peaks(ch, lo, hi, set(DS.tf_agi)); ov = (Pk.end >= pos) & (Pk.start <= pos + max(rl, 1) - 1)   # dapseq_binding.footprint
        allrows = rows_ + ([(f"other TFs ({len(other)})", other)] if other else [])
        for j, (lab, tfs) in enumerate(allrows):
            col = TH.ACCENT if j < len(rows_) else "0.6"
            q = Pk[Pk.tf_agi.isin(tfs) & ov]
            cl_ = merge_iv(list(zip(q.start, q.end, q.tf_agi)))
            for s0, e0, tt in cl_:
                aD.plot([s0 / 1e3, e0 / 1e3], [j, j], color=col, lw=2.6, solid_capstyle="butt", alpha=1 if j < len(rows_) else 0.6)
            if j >= len(rows_) or not cl_: continue
            if len(cl_) == 1:                             # one peak cluster: the names on the bar
                for s0, e0, tt in cl_:
                    nm = ", ".join(sorted(str(name.get(t, t)) for t in tt))
                    if len(nm) > 34: nm = nm[:31] + "..."
                    right = e0 < hl - (hl - lo) * 0.3
                    aD.text((e0 if right else s0) / 1e3 + (1 if right else -1) * (hi - lo) / 1e3 * 0.008, j, nm,
                            ha="left" if right else "right", va="center", color=col)
            else:                                         # many peaks (a long footprint): the row's TFs once, at the right
                nms = sorted({str(name.get(t, t)) for _, _, tt in cl_ for t in tt})
                nm = ", ".join(nms[:3]) + (f" +{len(nms) - 3}" if len(nms) > 3 else "")
                aD.text(1.01, j, nm, transform=aD.get_yaxis_transform(), ha="left", va="center", color=col)
        aD.set_yticks(range(len(allrows))); aD.set_yticklabels([r[0] for r in allrows])
        for tl, j in zip(aD.get_yticklabels(), range(len(allrows))): tl.set_color(TH.ACCENT if j < len(rows_) else "0.45")
        aD.set_ylim(len(allrows) - 0.4, -0.6)
        S2 = pd.read_csv(f"{RES}/dapseq_candidates.csv").drop_duplicates("sym", keep="last").set_index("sym")
        pct = S2.pct_tf.get(c["sym"], np.nan)
        aD.set_ylabel("DAP-seq", rotation=90, ha="center", va="center")
        aD.yaxis.set_label_coords(-(x0 - 0.12) / wl, 0.5)  # a fixed labelpad pushed it off the page past long row names
    else:
        aD.set_yticks([])                                 # AOP1 sheet: the axis only carries the Chr4 scale
    aD.grid(False)
    for sp_ in aD.spines.values(): sp_.set_visible(False)
    # genes
    GN = lib.load_genes(); gn = GN[(GN.chrom == ch) & (GN.end > lo) & (GN.start < hi)]
    span = (hi - lo) / 1e3
    for k_, q in enumerate(gn.sort_values("start").itertuples()):
        col = "0.55"; xa, xb = max(q.start, lo), min(q.end, hi)   # AOP1 sheet: no gene singled out (none is shown to be affected)
        plus = q.strand == "+"
        aE.plot([xa / 1e3, xb / 1e3], [0, 0], color=col, lw=3.0, solid_capstyle="butt")
        xs = np.linspace(xa, xb, max(2, int((xb - xa) / 300)) + 2)[1:-1]
        aE.plot(xs / 1e3, [0] * len(xs), ls="", marker=">" if plus else "<", ms=2.8, color="white", mew=0)
        if (xb - xa) >= 0.03 * (hi - lo):                 # AOP1 sheet: every gene named (by symbol), unless only a sliver is in view
            nm = PA.gene_symbols([q.gene]).get(q.gene) or q.gene
            aE.text((xa + xb) / 2e3, 0.7 + 0.7 * (k_ % 2), nm,   # neighbours alternate height: adjacent names never collide
                    ha="center", va="bottom", color=col, fontsize=PS.LEGEND, fontstyle="italic" if nm != q.gene else "normal")
    PG = pd.read_csv(lib.TAIR10_GENES_TE, sep="\t", header=None, comment="#",
                     names=["chrom", "src", "feat", "start", "end", "score", "strand", "frame", "attr"])
    PG = PG[(PG.feat == "pseudogene") & (PG.chrom == ch) & (PG.end > lo) & (PG.start < hi)]
    for j_, q in enumerate(PG.sort_values("start").itertuples()):   # Col-0 pseudogenes (AOP2 is one; the insertion lands in it)
        gid = q.attr.split("ID=")[1].split(";")[0]; xa, xb = max(q.start, lo), min(q.end, hi)
        aE.add_patch(Rectangle((xa / 1e3, -0.28), (xb - xa) / 1e3, 0.56, facecolor="white", edgecolor="0.55", lw=TN * 1.5))
        nm = LOCAL_NAMES.get(gid, gid)
        aE.text((xb if j_ == 0 else xa) / 1e3, -0.6, f"{nm} (pseudogene)" if nm != gid else gid, ha="right" if j_ == 0 else "left",
                va="top", color="0.45",
                fontsize=PS.LEGEND, fontstyle="italic" if nm != gid else "normal")
    aE.set_ylim(-1.9, 2.2); aE.set_yticks([]); aE.grid(False)
    for sp_ in aE.spines.values(): sp_.set_visible(False)
    aD.set_xlabel(f"Chromosome {ch[3:]} (kb)"); aD.tick_params(axis="x", labelbottom=True, length=2.5)
    aD.ticklabel_format(axis="x", useOffset=False, style="plain")
    from matplotlib.ticker import FuncFormatter
    aD.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}" if abs(v - round(v)) < 1e-6 else f"{v:,.1f}"))
    if CG:
        pan_cargo(fig, aXp, aD, c, CG, TEH, L_seq, pos / 1e3, te_fams)
    _STACK["motif_y"] = ys[3]                           # where the motif track starts (panel E aligns to it)
    _STACK["lower_y"] = ys[2]          # top of the cut lower tracks (below any inserted-sequence zoom)
    return ys[-1]                                       # ys already ends with the DAP-seq track


# ---------------------------------------------------------------- what earns a panel
def stress_matrix(A):
    """row = treatment, organ; column = hours; heat (38 C for 3 h) and its recovery series are one row; the 4 h column
    (only the first heat-recovery sample) is dropped. The heatmap and the sustained rule both use this."""
    if A is None or not (A.kind == "stress").any(): return pd.DataFrame()
    s = A[A.kind == "stress"].copy(); s["time"] = s.time.astype(float)
    s["trt"] = s.trt.astype(str).str.replace(r"^Heat\+.*recovery$", "Heat", regex=True)
    s["row"] = s.trt.astype(str) + ", " + s.organ.str.lower()
    M = s.pivot_table(index="row", columns="time", values="log2fc", aggfunc="mean")
    return M.drop(columns=[4.0], errors="ignore").sort_index(axis=1)


def sustained(ATL, fc=0.58, run=3):
    """{row: sign} for rows of stress_matrix whose response holds at 1.5-fold or more, same direction, over `run`
    consecutive sampled time points (a missing time point breaks a run)."""
    M = stress_matrix(ATL); out = {}
    for row, x in M.iterrows():
        n, sg = 0, 0
        for v in x.to_numpy():
            if np.isfinite(v) and abs(v) >= fc and (n == 0 or np.sign(v) == sg): n += 1; sg = np.sign(v)
            elif np.isfinite(v) and abs(v) >= fc: n, sg = 1, np.sign(v)
            else: n, sg = 0, 0
            if n >= run: out[row] = sg; break
    return out


_DR = {}


def drought_row(gene):
    if "M" not in _DR:
        f = f"{lib.CONV_RESULTS_SHARED}/drought_meta.csv"            # gene-level (VanBuren compendium): shared
        _DR["M"] = pd.read_csv(f).set_index("gene") if os.path.exists(f) else pd.DataFrame()
        _DR["U"] = pd.read_csv(f"{lib.CONV_RESULTS_SHARED}/drought_units.csv.gz") if os.path.exists(f"{lib.CONV_RESULTS_SHARED}/drought_units.csv.gz") else pd.DataFrame()
    return _DR["M"].loc[gene] if gene in _DR["M"].index else None


DRY_TIS = {"leaf": TH.TISSUE["leaf"], "root": TH.TISSUE["root"], "seedling": "#6A9E5A", "whole_plant": "#7A7A7A",
           "silique": "#B48EAD", "inflorescence": TH.TISSUE["flower"]}


def pan_drought(a, c):
    """drought - control per study (VanBuren-lab compendium), sorted, CI bars, coloured by tissue; pooled diamond"""
    m = drought_row(c["gene"]); d = _DR["U"][_DR["U"].gene == c["gene"]].sort_values("d").reset_index(drop=True)
    n = len(d)
    for i, r in d.iterrows():
        col = DRY_TIS.get(str(r.tissue), "0.6")
        a.plot([r.d - 1.96 * r.se, r.d + 1.96 * r.se], [i, i], color=col, lw=TN * 1.4, alpha=0.8)
        a.scatter([r.d], [i], s=6 + 0.25 * (r.n_control + r.n_drought), color=col, lw=0, zorder=3, alpha=1 if r.p < 0.05 else 0.5)
    yp = n + 1.2
    a.fill([m.lo_bp, m.lfc_bp, m.hi_bp, m.lfc_bp], [yp, yp - 0.9, yp, yp + 0.9], color=TH.ACCENT, zorder=3, lw=0)
    a.text(m.hi_bp, yp, "  pooled", ha="left", va="center", color=TH.ACCENT)
    a.axvline(0, color="0.45", lw=TN, ls=(0, (3, 2)))
    a.set_yticks([]); a.set_ylim(yp + 1.6, -1); a.set_ylabel(f"{n} studies, by effect")
    # en dash, not U+2212: the PDF uses the core Helvetica (WinAnsi), which has no minus sign and prints "?"
    a.set_xlabel(f"{c['sym']}: drought – control, log2(TPM + 1)"); a.grid(axis="y", visible=False)
    sg = lambda v: f"{v:+.2f}".replace("-", "–")
    corner(a, f"pooled {sg(m.lfc_bp)} [{sg(m.lo_bp)}, {sg(m.hi_bp)}], q = {p_fmt(m.q_bp)}\n"
              f"up in {int(m.n_up)}, down in {int(m.n_down)} (p < 0.05)")
    from matplotlib.lines import Line2D
    tis = [t for t in DRY_TIS if t in set(d.tissue.astype(str))]
    a.legend(handles=[Line2D([], [], marker="o", ls="", ms=3, color=DRY_TIS[t], label=t.replace("_", " ")) for t in tis],
             loc="upper right", frameon=False, handletextpad=0.1, borderaxespad=0.1, labelspacing=0.2)   # rows sorted by effect: upper right is empty


def adds(kind, c, car, ref, folder, ATL):
    """True when this line of evidence supports the candidate (a null result goes to the table, not the figure).
    candidate.json `evidence_force` lists panels the user asked for regardless (e.g. AOP1's expression: Mann-Whitney
    p 0.0056 but lineage-control p 0.07, both printed in the panel)."""
    if kind in c.get("evidence_force", []): return True
    if kind == "expression":
        v = cpm_rows([c["gene"]])[c["gene"]]
        if v is None: return False
        v = CT.detected(v); cc = [x for x in v.index if x in car and np.isfinite(v[x])]; rr = [x for x in v.index if x in ref and np.isfinite(v[x])]
        p = CT.mw(v.reindex(cc).values, v.reindex(rr).values)
        if not np.isfinite(p): return False
        CTL = CT.control_matrix()
        pc = np.array([CT.mw(CTL[g].reindex(cc).values, CTL[g].reindex(rr).values) for g in CTL.columns]); pc = pc[np.isfinite(pc)]
        return (np.sum(pc <= p) + 1) / (len(pc) + 1) < 0.05
    if kind == "flowering":
        f = f"{folder}/flowering.csv"
        return os.path.exists(f) and pd.read_csv(f).p_emp.min() * 2 < 0.05          # two phenotypes
    if kind == "stress":
        return len(sustained(ATL)) > 0
    if kind == "drought":                     # drought compendium (drought_meta.py): expressed, CI excludes 0, q < 0.05
        m = drought_row(c["gene"])
        if m is None or not bool(m.expressed) or "lfc_bp" not in m: return False
        return (m.lo_bp > 0 or m.hi_bp < 0) and m.q_bp < 0.05      # no effect-size floor: the panel itself shows the size (2026-10-13)
    return False

# ---------------------------------------------------------------- figure
_POOL = {}
def sig_axes(unit):
    if "P" not in _POOL: _POOL["P"] = pd.read_csv(f"{V2}/gea_pool.csv", usecols=["unit", "sig_axes"]).set_index("unit")
    v = _POOL["P"].sig_axes.get(unit, "")
    return str(v).replace(",", ", ") if isinstance(v, str) else "-"


def display_axis(c, AXN):
    """the sheet's climate axis: the candidate's best axis if it is a bioclim variable, else its strongest
    significant bioclim axis (a PC is hard to read), else its best axis"""
    if str(c["axis"]).startswith("bio"): return c["axis"]
    sig = [a.strip() for a in sig_axes(c["unit"]).split(",") if a.strip().startswith("bio")]
    if not sig: return c["axis"]
    d = AXN[(AXN.unit == c["unit"]) & AXN.axis.isin(sig)]
    return d.sort_values("nlp").axis.iloc[-1] if len(d) else sig[0]


def figure(folder):
    c = json.load(open(f"{folder}/candidate.json"))
    AXN, BON = axis_cache([c["unit"]])
    EV = pd.read_csv(f"{V2}/v2_unit_evidence.csv").drop_duplicates("unit").set_index("unit")
    ev = EV.loc[c["unit"]].to_dict() if c["unit"] in EV.index else {}
    RK = pd.read_csv(f"{V2}/v2_candidate_ranking.csv").drop_duplicates("gene").set_index("gene")
    prot = str(RK.protein_name.get(c["gene"], "")) if "protein_name" in RK else ""
    car, ref = carriers(c)
    axis = display_axis(c, AXN)
    D, p0, cl = garden(c, axis)
    af = f"{folder}/atlas.csv"
    ATL = pd.read_csv(af) if os.path.exists(af) else None
    snp_p(axis, c["chrom"], 0, 0)                        # loads the axis's SNP table (Bonferroni n)
    extra = [k for k in ("stress", "expression", "flowering", "drought") if adds(k, c, car, ref, folder, ATL)]
    print(f"  {c['sym']}: extra panels {extra or 'none'}", flush=True)

    W = PS.FULL_W; RH = 1.3
    nf = 0; DS0 = pd.DataFrame()
    if os.path.exists(f"{folder}/dapseq.csv") and os.path.getsize(f"{folder}/dapseq.csv") > 1:
        DS0 = pd.read_csv(f"{folder}/dapseq.csv"); nf = len(DS0)
    ngo = sum(1 for g in ("go_cold", "go_ABA", "go_water_deprivation", "go_salt", "go_osmotic", "go_heat", "go_hypoxia")
              if nf and g in DS0 and DS0[g].astype(bool).any())
    H_stack = 1.25 + 0.55 + 0.01 + 0.48 + 0.02 + 0.42 + 0.05 + 0.05 + 0.06 + 0.08 + 0.06 + 0.4 + ((cargo_height(c) + 0.45) if cargo_height(c) else 0)
    # the top-right slot takes the stress heatmap, else the first other extra; the rest go to a third row
    top = "stress" if "stress" in extra else next((k for k in extra if k != "drought"), None)
    row3 = [k for k in extra if k not in (top, "drought")]
    y0 = 0.25 + (0.15 if top in ("expression", "flowering") else 0)   # room for the test result set above those panels
    H = y0 + RH + 0.72 + H_stack + ((RH + 0.7) if row3 else 0)
    with PS.style():
        fig = plt.figure(figsize=(W, H))
        def ax_in(x, y, w, h): return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])
        L = iter("ABCDEFGHIJ")
        X0 = 0.95                                        # left edge shared by A and D
        # row 1: garden response, and the stress response when it adds something
        a = ax_in(X0, y0, 1.5, RH); pan_change(a, gea_layer(c, cl), p0, cl, axis); PS.letter(fig, X0 - 0.5, y0 - 0.12, next(L))
        a = ax_in(2.95, y0, 1.15, RH); pan_traj(a, D, p0, cl, axis); PS.letter(fig, 2.55, y0 - 0.12, next(L))
        def extra_panel(k, x, y):
            if k == "expression": pan_expr(ax_in(x, y, 1.6, RH), c, car, ref)
            elif k == "flowering": pan_flowering(ax_in(x, y, 1.75, RH), c, car, ref, folder)
            elif k == "drought": pan_drought(ax_in(x, y, 2.1, RH + 0.6), c)
        if top == "stress":
            a = ax_in(5.1, y0 - 0.1, 1.3, RH + 0.25); pan_stress(a, ATL, fig); PS.letter(fig, 4.22, y0 - 0.12, next(L))   # clear of B's right edge (4.10)
        elif top:
            extra_panel(top, 4.95, y0); PS.letter(fig, 4.5, y0 - 0.12, next(L))
        # row 2: the locus stack
        y1 = y0 + RH + 0.72
        PS.letter(fig, X0 - 0.5, y1 - 0.12, next(L))
        SW = 3.9 if "drought" in extra else 4.7            # narrower locus panel when the drought panel sits beside it
        # with the drought panel, the tracks under the GEA panel stop 1 kb right of the variant (candidate.json
        # `stack_cut` overrides, in bp) and E takes the freed width beside them
        cut = c.get("stack_cut", int(c["pos"]) + max(int(c["ref_len"]), 1) + 1000) if "drought" in extra else None
        hs = pan_stack(fig, ax_in, X0, y1, SW, c, car, ref, axis, BON, folder, None, cut=cut)
        if "drought" in extra:                            # beside the schematic / motif / ATAC / DAP-seq tracks
            top_off = _STACK["lower_y"] + 0.42            # below the GEA panel (and any inserted-sequence zoom) + room for the summary
            xd = X0 + _STACK["lower_w"] + 0.55            # room for E's y label
            pan_drought(ax_in(xd, y1 + top_off, W - xd - 0.1, hs - top_off - 0.05), c)
            PS.letter(fig, xd - 0.45, y1 + top_off - 0.4, next(L))
        # row 3: whatever else adds something
        if row3:
            y2 = y1 + hs + 0.45; xs = X0
            for k in row3:
                if k == "drought": continue
                PS.letter(fig, xs - 0.5, y2 - 0.12, next(L)); extra_panel(k, xs, y2); xs += 2.4
                if k == "expression":                     # AOP1 sheet: AOP3 too, fully copied in the insertion
                    PS.letter(fig, xs - 0.5, y2 - 0.12, next(L))
                    pan_expr(ax_in(xs, y2, 1.6, RH), c, car, ref, gene="AT4G03050", name="AOP3"); xs += 2.4

        for ext in ("pdf", "png"):
            fig.savefig(f"{folder}/evidence.{ext}", dpi=300)
        plt.close(fig)
    print(f"  wrote {folder}/evidence.{{pdf,png}}", flush=True)


def main(args):
    cache_only = "--cache-only" in args
    args = [a for a in args if a != "--cache-only"]
    folders = [a if os.path.isdir(a) else find_folder(a) for a in args] or sorted(
        d for d in glob.glob(f"{TOPTOP}/*/") if os.path.exists(f"{d}/candidate.json"))
    units = [json.load(open(f"{f}/candidate.json"))["unit"] for f in folders]
    axis_cache(units)                                   # one pass over the 22 axes for all of them
    if cache_only:                                      # fill every cache once, before a parallel array run
        recs = [te_record(json.load(open(f"{f}/candidate.json"))) for f in folders]
        te_hits([r["id"] for r in recs if r is not None])
        print("caches filled for", len(folders), "candidates"); return
    for f in folders:
        try:
            figure(f.rstrip("/"))
        except Exception as e:                          # one candidate's missing input must not stop the batch
            import traceback; traceback.print_exc()
            print(f"  FAILED {f}: {e}", flush=True)


if __name__ == "__main__":
    main([FOLDER])
