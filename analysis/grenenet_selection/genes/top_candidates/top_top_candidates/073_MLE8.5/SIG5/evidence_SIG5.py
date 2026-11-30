#!/usr/bin/env python
# arch3v2 VERSION (2026-10-23) of the arch3 script backed up at claude_scratch/arch3_dossiers_backup_20261023/top_candidates/top_top_candidates/073_MLE8.5/SIG5/evidence_SIG5.py
# made by make_forks_inplace.py (port E): every panel-dependent path comes from lib (KMATE_PANEL=arch3v2: lib.CONV_RESULTS,
# lib.V2_LIST, lib.GEA_TILE, lib.POOL_MATRICES, lib.SV_ADAPTIVE, lib.panel_vcf, lib.DOSSIER_TOP); pools and gardens are
# counted from the data (site 33 excluded, asserted). The arch3 script is unchanged. Edit THIS file for SIG5's arch3v2 sheet.
"""SIG5 (AT5G24120) evidence sheet -- this folder's own copy of 073_MLE8.5/evidence_MLE8.5.py (itself a copy of
genes/convergence/candidate_evidence_figure.py), taken 2026-10-13. Draws only this folder (073_MLE8.5/SIG5).
Run: PY evidence_SIG5.py  (env kmate, compute node).

SIG5 is the alternative target of the MLE8.5 locus: the VANDAL4 insertion (unit 2101755) is a passenger on a broader
haplotype whose lead SNP (Chr5:8,160,120 A>G, SIG5 intron 1; candidate.json) contains all 10 insertion carriers. This
sheet is drawn for that SNP, with SIG5 as the gene. SIG5-specific changes vs the MLE8.5 script:
  - SNP candidate: no GEA unit; its own SNP -log10 p is the diamond; the insertion is a second, open diamond
  - schematic: the insertion marked on the carriers line (it is in 10 of the 24 haplotype carriers)
  - motif track: the haplotype's variants (073_MLE8.5/rivals.csv, r >= 0.70 with bio15) and their TF-site changes
  - DAP-seq track: TFs bound over the SIG5-promoter haplotype variants (dap_variants.csv; dapseq_<label>.csv)
  - panels: A-B the lead SNP in the gardens, C stress atlas, D locus, E expression in three groups (non-carriers /
    haplotype without the insertion / insertion carriers), F drought compendium

One panel figure per candidate with every line of evidence we have for it, drawn from the data (paper style).

The dossier folder holds one PNG per analysis, each in its own layout. This redraws them as one figure, so a candidate
can be judged (and shown) on a single page. Panels present for every candidate:

  LD the locus, +-20 kb: every SNP and non-SNP variant's GEA -log10 p on the candidate's best axis, coloured by its LD
     (r2 over the founders called at both) with the candidate's carrier split (the event union, as everywhere) --
     whether the SNP signal there is the candidate seen through linked SNPs, or the candidate stands alone. Founder
     genotypes from the arch3v2 panel VCF (lib.panel_vcf); SNP p joined on position (biallelic SNP records; a multiallelic position
     keeps its strongest record), non-SNP p on (pos, ref_len, alt_len).
  A  GEA across the 22 climate axes: the candidate's -log10 p on each (production tile_cr50 LFMM, raw p), its class's
     Bonferroni line; temperature / precipitation / climate PCs grouped. Which axes found it.
  B  every sequenced pool's allele-frequency change from the founders (p - p0, generations 1-3) against its garden's
     value on the candidate's best axis, with the least-squares line (dossier code: plot_variant_garden_grid)
  C  garden mean frequency over generations, gardens split at the median of that axis
  D  1001T rosette expression of the target gene, carrier vs non-carrier founders; 0 CPM kept (a raw 0 is real non-expression;
     carrier_expression_test.detected is the identity); Mann-Whitney p and the 300-gene lineage-control empirical p
  E  open chromatin per tissue (multi-tissue ATAC union, atac_overlap.csv) and TF motifs lost / gained (v2 evidence)
  F  DAP-seq: TFs with a peak over the variant (dapseq.csv), stress-annotated TFs marked, percentile among matched
     tested variants (dapseq_candidates.csv)
  G  flowering time, 1001G FT10 / FT16, carrier vs non-carrier founders; kinship-LMM empirical p (flowering.csv)

and, where the data exist for the gene:

  H  Col-0 tissue atlas (AtGenExpress development, atlas.csv kind = tissue), ATH1 background line at log2 100
  I  abiotic-stress response (AtGenExpress, atlas.csv kind = stress): log2 fold change, shoots and roots, by time

Numbers in panels are the per-panel test results (this is a per-candidate evidence sheet, not a main-text figure).

Usage: PY candidate_evidence_figure.py [SYM|FOLDER ...]     (default: every folder in top_candidates/top_top_candidates)
Writes <candidate folder>/evidence.{pdf,png}. The 22-axis p-values (each class from its own LFMM run) are cached in results/candidate_axis_nlp_byclass.csv.
env: basic or kmate (pysam, scipy). Compute node, ~1 min per candidate after the cache.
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

RES = lib.CONV_RESULTS                                  # results_arch3v2 (KMATE_PANEL)
V2 = lib.V2_LIST
TILE = lib.GEA_TILE                                     # tile_cr50_arch3v2
TOPTOP = f"{lib.DOSSIER_TOP}/top_top_candidates"
AXES = [f"bio{i}" for i in range(1, 12)] + [f"bio{i}" for i in range(12, 20)] + ["pc1", "pc2", "pc3"]
AXGRP = {**{f"bio{i}": "temperature" for i in range(1, 12)}, **{f"bio{i}": "precipitation" for i in range(12, 20)},
         "pc1": "climate PC", "pc2": "climate PC", "pc3": "climate PC"}
GRPCOL = {"temperature": "#C0703A", "precipitation": "#2F7A80", "climate PC": "0.35"}
LDCMAP = mcol.LinearSegmentedColormap.from_list("ld", ["#D9D9D9", "#B9A6D3", "#7B5BA8", "#3F007D"])
LDWIN = 20000
C_SHORT, C_SV = TH.CLASS["smallindel"], TH.CLASS["sv"]
TEMP_AX = {f"bio{i}" for i in range(1, 12)} | {"pc1", "pc3"}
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
DRYWET = mcol.LinearSegmentedColormap.from_list("dry_wet", ["#A6611A", "#DFC27D", "#80CDC1", "#018571"])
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
_SNPP = {}
def snp_p(axis, chrom, lo, hi):
    if axis not in _SNPP:
        _SNPP[axis] = pd.read_csv(f"{TILE}/lfmm_snp_gen9_{axis}.csv", usecols=["chrom", "pos", "pval"])
    d = _SNPP[axis]; d = d[(d.chrom == chrom) & d.pos.between(lo, hi)]
    return d.assign(nlp=-np.log10(d.pval.clip(lower=1e-300))).groupby("pos").nlp.max()


def snp_window_cache(cands):
    """SNPs within +-LDWIN of each candidate, -log10 p on all 22 axes (one pass per axis file), cached; extended for new
    candidates. Used to ask whether the candidate is in LD with SNPs the SNP GEA calls significant on ANY axis."""
    f = f"{RES}/candidate_snp_windows.csv"
    C = pd.read_csv(f) if os.path.exists(f) else pd.DataFrame(columns=["key", "axis", "chrom", "pos", "nlp"])
    need = [c for c in cands if f"{c['chrom']}:{int(c['pos'])}" not in set(C.key)]
    if need:
        rows = []
        for ax in AXES:
            d = pd.read_csv(f"{TILE}/lfmm_snp_gen9_{ax}.csv", usecols=["chrom", "pos", "pval"])
            for c in need:
                q = d[(d.chrom == c["chrom"]) & d.pos.between(int(c["pos"]) - LDWIN, int(c["pos"]) + LDWIN)]
                rows.append(pd.DataFrame(dict(key=f"{c['chrom']}:{int(c['pos'])}", axis=ax, chrom=q.chrom, pos=q.pos,
                                              nlp=-np.log10(q.pval.clip(lower=1e-300)))))
            print(f"  SNP window cache: {ax}", flush=True)
        C = pd.concat([C] + rows, ignore_index=True); C.to_csv(f, index=False)
    return C


SNP_BONF = -np.log10(0.05 / 1_790_024)          # tile_cr50: 1,790,024 SNP rows on every axis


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


def pan_ld(a, g, c, car, ref, axis, BON):
    ch, pos = c["chrom"], int(c["pos"]); lo, hi = pos - LDWIN, pos + LDWIN
    T = ld_table(c, car, ref)
    sp = snp_p(axis, ch, lo, hi)
    S = T[T.snp].sort_values("r2").drop_duplicates("pos", keep="last").assign(nlp=lambda d: d.pos.map(sp)).dropna(subset=["nlp"])
    N = nonsnp_p(axis, ch, lo, hi)
    N = N.assign(r2=N.unit.map(unit_r2(N.unit.unique(), car, ref)).astype(float))   # by unit id (never the pos / length key)
    assert N.unit.is_unique, "a non-SNP unit appears twice in the window"
    N = N[N.unit != c["unit"]]
    norm = mcol.Normalize(0, 1)
    for d, mk, sz in ((S, "o", 7), (N[~N.is_sv.astype(bool)], "s", 9), (N[N.is_sv.astype(bool)], "D", 13)):
        d = d.sort_values("r2", na_position="first")
        col = [LDCMAP(norm(v)) if np.isfinite(v) else (1, 1, 1, 1) for v in d.r2.fillna(np.nan)]
        a.scatter(d.pos / 1e3, d.nlp, s=sz, marker=mk, c=col, edgecolors="0.55", lw=0.2, zorder=2 + (mk != "o"))
    me = nonsnp_p(axis, ch, lo, hi); me = me[me.unit == c["unit"]].nlp.max()
    a.scatter([pos / 1e3], [me], s=55, marker="D", facecolors=TH.ACCENT, edgecolors="black", lw=TN, zorder=6)
    cls = cand_cls(c)
    snp_bonf = -np.log10(0.05 / len(_SNPP[axis])) if axis in _SNPP else np.nan
    a.axhline(snp_bonf, color="0.35", lw=TN, ls=(0, (3, 2))); a.axhline(BON.loc[axis, cls], color=C_SV, lw=TN, ls=(0, (3, 2)))
    a.set_xlim(lo / 1e3, hi / 1e3); a.set_ylim(0, max(np.nanmax(np.r_[S.nlp.to_numpy(), N.nlp.to_numpy(), [me]]), snp_bonf) * 1.12)
    a.set_ylabel(f"–log10 p ({axis})"); a.tick_params(axis="x", labelbottom=False)
    sm = plt.cm.ScalarMappable(cmap=LDCMAP, norm=norm)
    cb = a.figure.colorbar(sm, ax=a, fraction=0.025, pad=0.01); cb.set_label("r² with candidate"); cb.outline.set_linewidth(TN)
    top = S.sort_values("r2").tail(1)
    if len(top):
        corner(a, f"best-tagging SNP r² = {top.r2.iloc[0]:.2f} at {int(top.pos.iloc[0]):,};  "
                  f"SNPs with r² 0.8 or more: {int((S.r2 >= 0.8).sum())} of {len(S)}")
    GN = lib.load_genes(); gn = GN[(GN.chrom == ch) & (GN.end > lo) & (GN.start < hi)]
    for q in gn.itertuples():
        col = TH.ACCENT if q.gene == c["gene"] else "0.55"
        x0, x1 = max(q.start, lo), min(q.end, hi)
        g.plot([x0 / 1e3, x1 / 1e3], [0, 0], color=col, lw=3.0, solid_capstyle="butt")
        xs = np.linspace(x0, x1, max(2, int((x1 - x0) / 900)) + 2)[1:-1]
        g.plot(xs / 1e3, [0] * len(xs), ls="", marker=">" if q.strand == "+" else "<", ms=2.0, color="white", mew=0)
    g.axvline(pos / 1e3, color=TH.ACCENT, lw=TN, ls=(0, (2, 2)))
    g.set_xlim(lo / 1e3, hi / 1e3); g.set_ylim(-1, 1); g.set_yticks([]); g.grid(False)
    for sp_ in g.spines.values(): sp_.set_visible(False)
    g.set_xlabel(f"Chromosome {ch[3:]} (kb)")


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


def pan_axes(a, c, AXN, BON):
    d = AXN[AXN.unit == c["unit"]].set_index("axis").nlp.reindex(AXES)
    cls = cand_cls(c)
    x = np.arange(len(AXES))
    for i, ax in enumerate(AXES):
        col = GRPCOL[AXGRP[ax]]; v = d[ax]
        if np.isfinite(v):
            a.plot([i, i], [0, v], color=col, lw=LW, alpha=0.5)
            sig = v >= BON.loc[ax, cls]
            a.scatter([i], [v], s=16, facecolors=col if sig else "white", edgecolors=col, lw=TN * 2, zorder=3)
    a.plot(x, BON.loc[AXES, cls].to_numpy(), color="0.3", lw=TN, ls=(0, (3, 2)))
    a.set_xticks(x); a.set_xticklabels(AXES, rotation=90); a.set_xlim(-0.7, len(AXES) - 0.3)
    a.set_ylabel("–log10 p"); a.set_ylim(0, max(np.nanmax(d.to_numpy()), BON[cls].max()) * 1.15)
    a.grid(axis="x", visible=False)


def garden(c, axis):
    D = GG.per_plot_af(c); p0 = GG.plotted_p0(c); cl = GR.climate_series(axis)
    D["clim"] = D.site.map(cl)
    return D.dropna(subset=["clim"]), p0, cl


def cmap_for(axis):
    return TH.TEMP if axis in TEMP_AX else DRYWET


def pan_change(a, D, p0, cl, axis):
    norm = mcol.Normalize(cl.min(), cl.max()); y = D.af - p0
    a.scatter(D.clim, y, s=5, c=cmap_for(axis)(norm(D.clim)), lw=0, alpha=0.85, zorder=2)
    b = np.polyfit(D.clim, y, 1); xx = np.linspace(D.clim.min(), D.clim.max(), 10)
    a.plot(xx, np.polyval(b, xx), color="0.2", lw=LW, zorder=3)
    a.axhline(0, color="0.5", lw=TN, ls=(0, (3, 2)), zorder=1)
    g = D.groupby("site").agg(y=("af", "mean"), x=("clim", "first"))
    r, p = stats.pearsonr(g.x, g.y - p0)                  # one point per garden: mean change against its climate
    a.text(0.03 if b[0] > 0 else 0.97, 0.96, f"Pearson r = {r:+.2f}".replace("-", "–"), transform=a.transAxes,
           ha="left" if b[0] > 0 else "right", va="top", color="0.2",
           bbox=dict(boxstyle="square,pad=0.15", facecolor="white", edgecolor="none", alpha=0.8))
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
    norm = mcol.Normalize(cl.min(), cl.max()); cmap = cmap_for(axis)
    for site, t in S.groupby("site"):
        a.plot([0] + list(t.generation), [p0] + list(t.af), color=cmap(norm(g[site])), lw=TN, alpha=0.55, zorder=1,
               marker="o", ms=1.8, mew=0)
    n0, n1 = SPLIT.get(axis, ("low", "high"))
    for nm, sel, v in ((f"{n0} third", g <= q1, cl.min()), (f"{n1} third", g >= q2, cl.max())):
        m = S[S.site.isin(g.index[sel])].groupby("generation").af.mean()   # each garden once
        col = cmap(norm(v))
        a.plot([0] + list(m.index), [p0] + list(m.values), color=col, lw=LW * 1.4, zorder=3, label=f"{nm} ({axis})",
               marker="o", ms=3.2, mec="white", mew=TN)
    a.set_xticks([0, 1, 2, 3]); a.set_xlabel("Generation"); a.set_ylabel("Frequency")
    a.legend(loc="best", frameon=False, handlelength=1.0, borderaxespad=0.1)


def strip(a, groups, cols, ylabel):
    rng = np.random.default_rng(0)
    for i, (y, col) in enumerate(zip(groups, cols)):
        if len(y):
            a.boxplot([y], positions=[i], widths=0.5, showfliers=False, medianprops=dict(color="0.15", lw=LW),
                      boxprops=dict(color="0.5", lw=TN), whiskerprops=dict(color="0.5", lw=TN), capprops=dict(color="0.5", lw=TN))
            a.scatter(i + rng.uniform(-0.15, 0.15, len(y)), y, s=5, color=col, lw=0, alpha=0.75, zorder=3)
    a.set_ylabel(ylabel); a.grid(axis="x", visible=False)


def pan_expr(a, c, car, ref):
    v = cpm_rows([c["gene"]])[c["gene"]]
    if v is None:
        a.axis("off"); corner(a, f"{c['gene']}: not in the 1001T matrix"); return
    zero = [int(((v == 0) & v.index.isin(s)).sum()) for s in (ref, car)]
    v = CT.detected(v)
    cc = [x for x in v.index if x in car and np.isfinite(v[x])]; rr = [x for x in v.index if x in ref and np.isfinite(v[x])]
    yc, yr = np.log2(v.reindex(cc).values + 1), np.log2(v.reindex(rr).values + 1)
    strip(a, [yr, yc], ["0.6", TH.ACCENT], f"{c['sym']} expression\nlog2(CPM + 1)")
    z = lambda n: f" ({n} at 0)" if n else ""
    a.set_xticks([0, 1]); a.set_xticklabels([f"non-carriers\n{len(rr)}{z(zero[0])}", f"carriers\n{len(cc)}{z(zero[1])}"])
    p = CT.mw(v.reindex(cc).values, v.reindex(rr).values)
    if np.isfinite(p):
        CTL = CT.control_matrix()
        pc = np.array([CT.mw(CTL[g].reindex(cc).values, CTL[g].reindex(rr).values) for g in CTL.columns]); pc = pc[np.isfinite(pc)]
        d1 = v.where(v > 1); p1 = CT.mw(d1.reindex(cc).values, d1.reindex(rr).values)
        txt = f"p = {p_fmt(p)}, lineage p = {p_fmt((np.sum(pc <= p) + 1) / (len(pc) + 1))}"
        if p_fmt(p1) != p_fmt(p): txt += f"\nover 1 CPM only p = {p_fmt(p1)}"     # only when the low-expression filter changes it
        corner(a, txt, "ur")
    else:
        corner(a, "not testable", "ur")
    a.set_xlim(-0.6, 1.6)


def pan_regulatory(a, c, ev):
    O = pd.read_csv(f"{RES}/atac_overlap.csv", usecols=["chrom", "pos", "ref_len", "alt_len", "atac_flower", "atac_leaf",
                                                         "atac_root", "atac_shoot"])
    o = O[(O.chrom == c["chrom"]) & (O.pos == c["pos"]) & (O.ref_len == c["ref_len"]) & (O.alt_len == c["alt_len"])]
    tissues = ["flower", "leaf", "root", "shoot"]
    for i, t in enumerate(tissues):
        on = bool(len(o)) and o[f"atac_{t}"].iloc[0] > 0
        a.scatter([i], [1], s=60, marker="s", facecolors=C_SV if on else "white", edgecolors=C_SV, lw=TN * 2)
        a.text(i, 1.45, t, ha="center", va="bottom")
    a.text(1.5, 2.15, "Open chromatin (ATAC)", ha="center", va="bottom")
    lost = ev.get("tfbs_lost", np.nan); gained = ev.get("tfbs_gained", np.nan)
    for i, (lab, n) in enumerate((("motifs lost", lost), ("motifs gained", gained))):
        a.text(-0.6, -0.2 - i * 0.6, lab, ha="left", va="center")
        a.text(3.4, -0.2 - i * 0.6, "n.a." if not np.isfinite(n) else f"{int(n)}", ha="right", va="center")
    reg = ev.get("region", c.get("region", ""))
    a.text(-0.6, -1.5, "region", ha="left", va="center"); a.text(3.4, -1.5, str(reg), ha="right", va="center")
    a.set_xlim(-0.8, 3.6); a.set_ylim(-2.2, 2.2); a.axis("off")


def pan_dap(a, c, folder):
    f = f"{folder}/dapseq.csv"
    D = pd.read_csv(f) if os.path.exists(f) and os.path.getsize(f) > 1 else pd.DataFrame()
    S = pd.read_csv(f"{RES}/dapseq_candidates.csv").drop_duplicates("sym", keep="last").set_index("sym")
    pct = S.pct_tf.get(c["sym"], np.nan) if "pct_tf" in S else np.nan
    a.axis("off")
    head = f"DAP-seq: {len(D)} TFs bound" + (f" ({100 * pct:.0f}th percentile of matched variants)" if np.isfinite(pct) else "")
    a.text(0, 1.0, head, transform=a.transAxes, ha="left", va="top")
    if not len(D): return
    D = D.sort_values(["is_stress_tf", "family"], ascending=[False, True])
    fams = D.groupby("family").agg(n=("tf_name", "size"), names=("tf_name", lambda s: ", ".join(map(str, s))),
                                   stress=("is_stress_tf", "sum")).sort_values(["stress", "n"], ascending=False)
    y = 0.84
    y = 0.78
    for fam, r in fams.head(6).iterrows():
        txt = f"{fam} ({r.n}): {r.names}"
        if len(txt) > 44: txt = txt[:41] + "..."
        a.text(0, y, txt, transform=a.transAxes, ha="left", va="top", color=TH.ACCENT if r.stress else "0.2")
        y -= 0.15
    if len(fams) > 6: a.text(0, y, f"+ {len(fams) - 6} more families", transform=a.transAxes, ha="left", va="top", color="0.4")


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


ORGANS = [("root", ("root",)), ("seedling", ("seedling", "cotyledon", "hypocotyl")),
          ("leaf", ("leaf", "leaves", "rosette", "petiole")), ("stem", ("stem", "node", "internode")),
          ("shoot apex", ("shoot apex", "apex")), ("flower", ("flower", "sepal", "petal", "stamen", "carpel", "pedicel", "inflorescence")),
          ("pollen", ("pollen",)), ("silique / seed", ("silique", "seed")), ("whole plant", ("whole plant", "drift"))]


def organ(t):
    t = t.lower()
    for o, keys in ORGANS[::-1]:
        if o in ("pollen", "silique / seed", "shoot apex") and any(k in t for k in keys): return o
    for o, keys in ORGANS:
        if any(k in t for k in keys): return o
    return "other"


def pan_atlas(a, A):
    t = A[A.kind == "tissue"].assign(organ=lambda d: d.tissue.map(organ))
    order = [o for o, _ in ORGANS if o in set(t.organ)] + (["other"] if "other" in set(t.organ) else [])
    rng = np.random.default_rng(0)
    for i, o in enumerate(order):
        v = t[t.organ == o].log2_signal.to_numpy()
        a.plot([v.mean()] * 2, [i - 0.3, i + 0.3], color="0.2", lw=LW)
        a.scatter(v, i + rng.uniform(-0.15, 0.15, len(v)), s=5, color="0.55", lw=0)
    a.axvline(np.log2(100), color=TH.ACCENT, lw=TN, ls=(0, (3, 2)))
    a.set_yticks(range(len(order))); a.set_yticklabels(order); a.invert_yaxis()
    a.set_xlabel("Col-0 expression (log2 signal)"); a.grid(axis="y", visible=False)


def pan_stress(a, A, fig):
    keep = {f"{t}, {o.lower()}" for t, o in sustained(A)}
    # heat is 38 C for 3 h; the later samples are its recovery series ("Heat+Nhrecovery"): one time course, one row
    s = A[A.kind == "stress"].copy(); s["time"] = s.time.astype(float)
    s["trt"] = s.trt.astype(str).str.replace(r"^Heat\+.*recovery$", "Heat", regex=True)
    s["row"] = s.trt.astype(str) + ", " + s.organ.str.lower()
    M = s.pivot_table(index="row", columns="time", values="log2fc", aggfunc="mean")
    M = M.drop(columns=[4.0], errors="ignore")       # 4 h exists only as the first heat-recovery sample: an all-blank column otherwise
    v = np.nanmax(np.abs(M.to_numpy())) if M.size else 1
    v = min(max(v, 1.0), 3.0)                         # capped: one 100-fold response would wash out every 2-fold one
    im = a.imshow(M.to_numpy(), aspect="auto", cmap="RdBu_r", vmin=-v, vmax=v)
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
            _, L, _, R, _, _ = PSC.insertion_cargo(c)
            R = [r for r in R if r["cov"] >= CARGO_MIN * L][:5]
            out = (L, R) if R else None
        _CARGO[k] = out
    return _CARGO[k]


def cargo_height(c):
    cg = cargo_genes(c)
    return 0.0 if cg is None else 0.2 + 0.15 * len(cg[1]) + 0.42          # bar + one row per gene + gap / axis labels


def pan_cargo(fig, a, aS, c, CG, TEH, L_seq, box, te_fams):
    """the inserted sequence, expanded to the panel width: its repeat segments (the box above, to scale) and one row
    per TAIR10 gene it copies, arrows in the copy's orientation; zoom lines from the insertion box."""
    from matplotlib.patches import Rectangle, ConnectionPatch
    import plot_sv_cargo as PSC
    L, R = CG
    a.set_xlim(0, L * 1.28); a.set_ylim(len(R) + 0.5, -0.6)
    a.add_patch(Rectangle((0, -0.22), L, 0.44, facecolor="white", edgecolor=C_SV, lw=TN * 2))
    for h in TEH.itertuples():
        a.add_patch(Rectangle(((h.begin - 1) / L_seq * L, -0.22), (h.end - h.begin + 1) / L_seq * L, 0.44,
                              facecolor=te_color(h.cls), edgecolor="none"))
    a.text(L * 1.01, 0, te_fams if te_fams else "", ha="left", va="center", color="0.4", fontsize=5)
    for i, r in enumerate(R, start=1):
        col = TH.ACCENT if r["gene"] == c["gene"] else ("0.35" if r["local"] else "#B9770E")
        for s_, e_ in r["segs"]:
            if e_ - s_ >= 150: PSC.gene_arrow(a, s_, e_, i, "+" if r["fwd"] else "-", col, h=0.5)
        a.text(L * 1.01, i, f"{r['gcov']:.0%} of the gene, {r['pid']:.0f}% id" + ("" if r["local"] else ", elsewhere"),
               ha="left", va="center", color=col, fontsize=5)
    a.set_yticks(range(len(R) + 1))
    a.set_yticklabels(["inserted seq."] + [f"{r['sym']} copy" for r in R])
    for tl, r in zip(a.get_yticklabels()[1:], R):
        tl.set_color(TH.ACCENT if r["gene"] == c["gene"] else "0.35")
        if r["gene"] == c["gene"]: tl.set_fontstyle("italic")
    a.tick_params(axis="y", length=0)
    step = 5000 if L > 12000 else 2000 if L > 4000 else 500
    a.set_xticks(np.arange(0, L + 1, step)); a.set_xticklabels([f"{v / 1e3:g}" for v in np.arange(0, L + 1, step)])
    a.tick_params(axis="x", length=2, pad=1)
    a.set_xlabel("position in the inserted sequence (kb)", labelpad=1)
    a.grid(False)
    for k_, sp_ in a.spines.items(): sp_.set_visible(k_ == "bottom")
    a.spines["bottom"].set_bounds(0, L); a.spines["bottom"].set_linewidth(TN)
    xa, xb, yb = box
    for (xs_, xe_) in ((xa, 0), (xb, L)):                 # zoom lines: insertion box -> expanded sequence
        fig.add_artist(ConnectionPatch((xs_, yb), (xe_, -0.22), coordsA=aS.transData, coordsB=a.transData,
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
    hl = min(hi, max(cut, pos + max(rl, 1) + 200)) if cut else hi    # right end of the lower tracks
    wl = w * (hl - lo) / (hi - lo)
    _STACK["lower_w"] = wl
    fp0, fp1 = ((pos + 1, pos + rl - 1) if kind in ("del", "rep") else (pos, pos + rl - 1) if kind == "sub" else (pos, pos))
    f = f"{folder}/dapseq.csv"
    DS = pd.read_csv(f) if os.path.exists(f) and os.path.getsize(f) > 1 else pd.DataFrame()
    fams = (DS.groupby("family").agg(tfs=("tf_agi", list), stress=("is_stress_tf", "any"), n=("tf_agi", "size"))
            .sort_values(["stress", "n"], ascending=False)) if len(DS) else pd.DataFrame()
    GOC = ["go_cold", "go_ABA", "go_water_deprivation", "go_salt", "go_osmotic", "go_heat", "go_hypoxia"]
    nfam = (sum(1 for g in GOC if g in DS and DS[g].astype(bool).any()) + 1) if len(DS) else 0
    hG, hS, hM, hA, hD, hg = 1.25, 0.55, 0.36, 0.48, 0.19 * max(nfam, 1) + 0.05, 0.16
    hg = 0.3
    CG = cargo_genes(c) if kind == "ins" else None        # an insertion that carries genes: expanded under the schematic
    hX = cargo_height(c) if CG else 0.0
    ys = np.cumsum([0, hg + 0.04, hG + 0.05, hS + 0.05 + hX, hM + 0.06, hA + 0.08, hD])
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
    S = T[T.snp].sort_values("r2").drop_duplicates("pos", keep="last").assign(nlp=lambda d: d.pos.map(sp)).dropna(subset=["nlp"])
    N = nonsnp_p(axis, ch, lo, hi)
    N = N.assign(r2=N.unit.map(unit_r2(N.unit.unique(), car, ref)).astype(float))   # by unit id (never the pos / length key)
    assert N.unit.is_unique, "a non-SNP unit appears twice in the window"
    me = N[N.unit == c["unit"]].nlp.max(); N = N[N.unit != c["unit"]]
    if c.get("snp"): me = float(sp.get(pos, np.nan))     # a SNP candidate: its own SNP p
    MK = N[N.unit == c.get("mark_unit", -9)]               # the MLE8.5 insertion, drawn as an open diamond
    norm = mcol.Normalize(0, 1)
    d = S.sort_values("r2", na_position="first")
    aG.scatter(d.pos / 1e3, d.nlp, s=9, c=[LDCMAP(norm(v)) for v in d.r2], edgecolors="0.55", lw=0.2, zorder=2)
    aG.scatter([pos / 1e3], [me], s=60, marker="D", facecolors=TH.ACCENT, edgecolors="black", lw=TN, zorder=6)
    if len(MK):
        mp, mn = float(MK.pos.iloc[0]), float(MK.nlp.max())
        aG.scatter([mp / 1e3], [mn], s=55, marker="D", facecolors="white", edgecolors=C_SV, lw=TN * 2.5, zorder=6)
        aG.annotate("insertion", (mp / 1e3, mn), xytext=(6, -2), textcoords="offset points", ha="left", va="top", color=C_SV,
                    fontsize=PS.LEGEND)
        aG.annotate("lead SNP", (pos / 1e3, me), xytext=(6, 4), textcoords="offset points", ha="left", va="bottom",
                    color=TH.ACCENT, fontsize=PS.LEGEND)
    snp_bonf = -np.log10(0.05 / len(_SNPP[axis]))
    spw = snp_p(axis, ch, pos - LDWIN, pos + LDWIN)
    SW = T[T.snp].sort_values("r2").drop_duplicates("pos", keep="last").assign(nlp=lambda d: d.pos.map(spw)).dropna(subset=["nlp"])
    SIG = SW[SW.nlp >= snp_bonf]
    v_ = S[S.pos.isin(SIG.pos)]
    aG.scatter(v_.pos / 1e3, v_.nlp, s=14, facecolors="none", edgecolors="black", lw=TN * 1.4, zorder=5)
    cls = "sv" if c.get("mark_unit") else cand_cls(c)    # SIG5: the class line is the marked insertion's
    aG.axhline(snp_bonf, color="0.35", lw=TN, ls=(0, (3, 2))); aG.axhline(BON.loc[axis, cls], color=C_SV, lw=TN, ls=(0, (3, 2)))
    hi_b = snp_bonf >= BON.loc[axis, cls]                 # label each line on its outer side so the two never collide
    aG.text(0.005, snp_bonf, "Bonferroni, SNPs", transform=aG.get_yaxis_transform(), color="0.35",
            va="bottom" if hi_b else "top", fontsize=PS.LEGEND)
    aG.text(0.005, BON.loc[axis, cls], f"Bonferroni, {CLS_LAB.get(cls, cls)}", transform=aG.get_yaxis_transform(), color=C_SV,
            va="top" if hi_b else "bottom", fontsize=PS.LEGEND)
    aG.set_ylim(0, max(np.nanmax(np.r_[S.nlp.to_numpy(), [me]]), snp_bonf) * 1.12)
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
            pan_cargo(fig, ax_in(x0, y0 + ys[3] - hX - 0.05 + 0.2, w, hX - 0.42), aS, c, CG, TEH, L_seq,
                      ((pos - wv) / 1e3, (pos + wv) / 1e3, yc - 0.16), te_fams)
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
        aS.text(pos / 1e3, yr + 0.3, "lead SNP" if c.get("snp") else f"{rl} bp substitution", ha="center", va="bottom", color=TH.ACCENT)
    if c.get("mark_pos"):                                 # the insertion, carried by a subset of these carriers
        mx = int(c["mark_pos"]) / 1e3
        aS.add_patch(Rectangle((mx - (hi - lo) * 0.012 / 1e3, yc - 0.2), (hi - lo) * 0.024 / 1e3, 0.4, facecolor="white",
                               edgecolor=C_SV, lw=TN * 2, zorder=4))
        aS.text(mx, yc - 0.32, c.get("mark_label", ""), ha="center", va="top", color=C_SV)
    aS.set_ylim(-1.5, 1.5); aS.set_yticks([yr, yc]); aS.set_yticklabels([f"Col-0 ({len(ref)})", f"carriers ({len(car)})"]); aS.grid(False)
    for sp_ in aS.spines.values(): sp_.set_visible(False)
    # motifs: unchanged grey, lost (red, down) / gained (green, up)
    TT, HH = hap_tfbs(c, lo, hi) if c.get("hap_variants") else tfbs_tables(c)
    if len(HH):
        u = HH[~HH.span_variant] if "span_variant" in HH else HH
        aM.scatter(u.gstart / 1e3, np.zeros(len(u)), marker="|", s=25, color="0.6", lw=TN * 1.5)
    for eff, yv, mk, col in (("LOST", -1, "v", TH.ACCENT), ("GAINED", 1, "^", C_SV)):
        t = TT[TT.effect == eff] if len(TT) else pd.DataFrame()
        if len(t): aM.scatter(t.gstart / 1e3, np.full(len(t), yv), marker=mk, s=14, color=col, lw=0)
    nl = int((TT.effect == "LOST").sum()) if len(TT) else 0; ng = int((TT.effect == "GAINED").sum()) if len(TT) else 0
    aM.set_ylim(-1.7, 1.7); aM.set_yticks([1, 0, -1]); aM.grid(False)
    aM.set_yticklabels([f"site gained ({ng})", f"haplotype ({len(HH)})", f"site lost ({nl})"] if c.get("hap_variants")
                       else [f"gained ({ng})", "motifs", f"lost ({nl})"])
    for sp_ in aM.spines.values(): sp_.set_visible(False)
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
    GO = [("cold", "go_cold"), ("ABA", "go_ABA"), ("drought", "go_water_deprivation"), ("salt", "go_salt"),
          ("osmotic", "go_osmotic"), ("heat", "go_heat"), ("hypoxia", "go_hypoxia")]
    rows_ = [(lab, set(DS.loc[DS[col].astype(bool), "tf_agi"])) for lab, col in GO if len(DS) and col in DS and DS[col].astype(bool).any()]
    stress_tfs = set().union(*[t for _, t in rows_]) if rows_ else set()
    other = set(DS.tf_agi) - stress_tfs if len(DS) else set()
    if len(DS):
        Pk = dap_peaks(ch, lo, hi, set(DS.tf_agi)); ov = (Pk.end >= pos) & (Pk.start <= pos + max(rl, 1) - 1)   # dapseq_binding.footprint
        if c.get("dap_variants"):                          # SIG5: binding over any of the promoter haplotype variants
            V = pd.read_csv(f"{folder}/{c['dap_variants']}")
            ov = np.zeros(len(Pk), bool)
            for v in V.itertuples(): ov |= ((Pk.end >= v.pos) & (Pk.start <= v.pos + max(int(v.ref_len), 1) - 1)).to_numpy()
            for v in V.itertuples(): aD.axvline(v.pos / 1e3, color="0.85", lw=TN, zorder=0)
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
                nm = ", ".join(nms[:2]) + (f" +{len(nms) - 2}" if len(nms) > 2 else "")   # two names: the page edge
                aD.text(1.01, j, nm, transform=aD.get_yaxis_transform(), ha="left", va="center", color=col)
        aD.set_yticks(range(len(allrows))); aD.set_yticklabels([r[0] for r in allrows])
        for tl, j in zip(aD.get_yticklabels(), range(len(allrows))): tl.set_color(TH.ACCENT if j < len(rows_) else "0.45")
        aD.set_ylim(len(allrows) - 0.4, -0.6)
        S2 = pd.read_csv(f"{RES}/dapseq_candidates.csv").drop_duplicates("sym", keep="last").set_index("sym")
        pct = S2.pct_tf.get(c["sym"], np.nan)
        aD.set_ylabel("DAP-seq", rotation=90, ha="center", va="center")
        aD.yaxis.set_label_coords(-(x0 - 0.12) / wl, 0.5)  # a fixed labelpad pushed it off the page past long row names
    else:
        aD.set_yticks([]); aD.text(0.5, 0.5, "DAP-seq: no TF bound over the variant", transform=aD.transAxes, ha="center", va="center", color="0.4")
    aD.grid(False)
    for sp_ in aD.spines.values(): sp_.set_visible(False)
    # genes
    GN = lib.load_genes(); gn = GN[(GN.chrom == ch) & (GN.end > lo) & (GN.start < hi)]
    span = (hi - lo) / 1e3
    for q in gn.itertuples():
        col = TH.ACCENT if q.gene == c["gene"] else "0.55"; xa, xb = max(q.start, lo), min(q.end, hi)
        plus = q.strand == "+"
        aE.plot([xa / 1e3, xb / 1e3], [0, 0], color=col, lw=3.0, solid_capstyle="butt")
        xs = np.linspace(xa, xb, max(2, int((xb - xa) / 300)) + 2)[1:-1]
        aE.plot(xs / 1e3, [0] * len(xs), ls="", marker=">" if plus else "<", ms=2.8, color="white", mew=0)
        if q.gene == c["gene"]:
            aE.text((xa + xb) / 2e3, 0.7, c["sym"], ha="center", va="bottom", fontstyle="italic", color=col)
        elif xb - xa > (hi - lo) * 0.08:                  # neighbours named too, so the variant's other nearby gene is visible
            aE.text((xa + xb) / 2e3, 0.7, c.get("gene_names", {}).get(q.gene, q.gene), ha="center", va="bottom", color=col,
                    fontsize=PS.LEGEND, fontstyle="italic" if q.gene in c.get("gene_names", {}) else "normal")
    aE.set_ylim(-0.8, 2.2); aE.set_yticks([]); aE.grid(False)
    for sp_ in aE.spines.values(): sp_.set_visible(False)
    aD.set_xlabel(f"Chromosome {ch[3:]} (kb)"); aD.tick_params(axis="x", labelbottom=True, length=2.5)
    aD.ticklabel_format(axis="x", useOffset=False, style="plain")
    from matplotlib.ticker import FuncFormatter
    aD.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}" if abs(v - round(v)) < 1e-6 else f"{v:,.1f}"))
    _STACK["motif_y"] = ys[3]                           # where the motif track starts (panel E aligns to it)
    _STACK["lower_y"] = ys[3] if CG else ys[2]          # top of the cut lower tracks (below any inserted-sequence zoom)
    return ys[-1]                                       # ys already ends with the DAP-seq track


# ---------------------------------------------------------------- what earns a panel
def sustained(ATL, fc=0.58, run=3):
    """(treatment, organ) whose AtGenExpress response holds at 1.5-fold or more, same direction, over `run` consecutive
    time points; recovery series excluded."""
    if ATL is None or not (ATL.kind == "stress").any(): return []
    s = ATL[(ATL.kind == "stress") & ~ATL.trt.astype(str).str.contains(r"\+")].copy(); s["time"] = s.time.astype(float)
    out = []
    for k, g in s.sort_values("time").groupby(["trt", "organ"]):
        x = g.log2fc.to_numpy(); n = 0
        for i in range(len(x)):
            n = n + 1 if abs(x[i]) >= fc and (n == 0 or np.sign(x[i]) == np.sign(x[i - 1])) else (1 if abs(x[i]) >= fc else 0)
            if n >= run: out.append(k); break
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


def hap_tfbs(c, lo, hi):
    """the haplotype's variants in the window (parent rivals.csv, r >= c['hap_r_min'] with the axis, same sign) as the
    motif track's rows: every variant a grey tick, a variant that loses / gains a TF site a red / green triangle"""
    Rv = pd.read_csv(c["hap_variants"]); Rv = Rv[(Rv.r >= c.get("hap_r_min", 0.70)) & Rv.pos.between(lo, hi)]
    H = pd.DataFrame(dict(gstart=Rv.pos.to_numpy(), span_variant=False))
    T = pd.concat([pd.DataFrame(dict(gstart=Rv.pos[Rv.tfbs_lost.fillna(0) > 0], effect="LOST")),
                   pd.DataFrame(dict(gstart=Rv.pos[Rv.tfbs_gained.fillna(0) > 0], effect="GAINED"))], ignore_index=True)
    return T, H


def pan_expr3(a, c, hap, ref):
    """SIG5 in 1001T rosettes: haplotype non-carriers / haplotype without the insertion / insertion carriers"""
    ins = set(json.load(open(c["mark_carriers"]))) if c.get("mark_carriers") else set()
    v = CT.detected(cpm_rows([c["gene"]])[c["gene"]])
    G = [("non-carriers", [x for x in v.index if x in ref and np.isfinite(v[x])], "0.6"),
         ("haplotype,\nno insertion", [x for x in v.index if x in hap - ins and np.isfinite(v[x])], C_HAP),
         ("insertion\ncarriers", [x for x in v.index if x in ins and np.isfinite(v[x])], TH.ACCENT)]
    strip(a, [np.log2(v.reindex(ids).values + 1) for _, ids, _ in G], [col for _, _, col in G], f"{c['sym']} expression\nlog2(CPM + 1)")
    a.set_xticks(range(3)); a.set_xticklabels([f"{nm}\n{len(ids)}" for nm, ids, _ in G]); a.set_xlim(-0.6, 2.6)
    rr = G[0][1]; CTL = CT.control_matrix(); out = []
    for nm, cc in (("all haplotype", G[1][1] + G[2][1]), ("insertion only", G[2][1])):
        p = CT.mw(v.reindex(cc).values, v.reindex(rr).values)
        pc = np.array([CT.mw(CTL[g].reindex(cc).values, CTL[g].reindex(rr).values) for g in CTL.columns]); pc = pc[np.isfinite(pc)]
        fold = np.median(v.reindex(cc).values) / np.median(v.reindex(rr).values)
        out.append(f"{nm}: {fold:.2f}×, p = {p_fmt(p)}, lineage p = {p_fmt((np.sum(pc <= p) + 1) / (len(pc) + 1))}")
    corner(a, "\n".join(out))


C_HAP = TH.TAG


def pan_drought(a, c):
    """drought - control per study (VanBuren-lab compendium), sorted, CI bars, coloured by tissue; pooled diamond"""
    m = drought_row(c["gene"]); d = _DR["U"][_DR["U"].gene == c["gene"]].sort_values("d").reset_index(drop=True)
    n = len(d)
    for i, r in d.iterrows():
        col = DRY_TIS.get(str(r.tissue), "0.6")
        a.plot([r.d - 1.96 * r.se, r.d + 1.96 * r.se], [i, i], color=col, lw=TN * 1.4, alpha=0.8)
        a.scatter([r.d], [i], s=6 + 0.25 * (r.n_control + r.n_drought), color=col, lw=0, zorder=3, alpha=1 if r.p < 0.05 else 0.5)
    yp = n + 1.2
    a.fill([m.lo, m.lfc, m.hi, m.lfc], [yp, yp - 0.9, yp, yp + 0.9], color=TH.ACCENT, zorder=3, lw=0)
    a.text(m.hi, yp, "  pooled", ha="left", va="center", color=TH.ACCENT)
    a.axvline(0, color="0.45", lw=TN, ls=(0, (3, 2)))
    a.set_yticks([]); a.set_ylim(yp + 1.6, -1); a.set_ylabel(f"{n} studies, by effect")
    # en dash, not U+2212: the PDF uses the core Helvetica (WinAnsi), which has no minus sign and prints "?"
    a.set_xlabel(f"{c['sym']}: drought – control, log2(TPM + 1)"); a.grid(axis="y", visible=False)
    sg = lambda v: f"{v:+.2f}".replace("-", "–")
    corner(a, f"pooled {sg(m.lfc)} [{sg(m.lo)}, {sg(m.hi)}], q = {p_fmt(m.q)}\n"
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
        return m is not None and bool(m.expressed) and (m.lo > 0 or m.hi < 0) and m.q < 0.05
    if kind == "atlas":                       # where the gene is on, when 1001T rosettes cannot show it
        if ATL is None or not (ATL.kind == "tissue").any(): return False
        v = cpm_rows([c["gene"]])[c["gene"]]
        return v is None or float((v > 1).mean()) < 0.2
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
    PAR = json.load(open(f"{os.path.dirname(folder)}/candidate.json"))           # the MLE8.5 insertion
    c.setdefault("unit", -1)
    c.update(mark_unit=PAR["unit"], mark_pos=PAR["pos"], gene_names={"AT5G24130": "MLE8.5"},
             hap_variants=f"{os.path.dirname(folder)}/rivals.csv", hap_r_min=0.70, dap_variants="dap_variants.csv")
    AXN, BON = axis_cache([PAR["unit"]])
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
    extra = [k for k in ("stress",) if adds(k, c, car, ref, folder, ATL)]
    ins, _ = CT.carriers_for(_VF.setdefault(PAR["chrom"], pysam.VariantFile(lib.panel_vcf(PAR['chrom']))),
                             PAR["chrom"], PAR["sym"], int(PAR["pos"]), int(PAR["ref_len"]), int(PAR["alt_len"]))
    json.dump(sorted(ins), open(f"{folder}/insertion_carriers.json", "w")); c["mark_carriers"] = f"{folder}/insertion_carriers.json"
    # the insertion's TE family, from the event table (GraffiTE `top_family`, keyed {chrom}:{event}; the unit's first record ->
    # its Truvari event through arch3_event_map.npz)
    _SA = lib.SV_ADAPTIVE
    _r0 = int(np.load(f"{_SA}/nonsnp_event_units.npz", allow_pickle=True)["rec0"][int(PAR["unit"])])
    _EM = np.load(f"{_SA}/arch3_event_map.npz"); _ev = int(_EM[f"{PAR['chrom']}_bubble"][_EM[f"{PAR['chrom']}_rec"] == _r0][0])
    fam = pd.read_csv(f"{_SA}/graffite/sv_repeat_class_events.csv", usecols=["event_key", "top_family"]).set_index("event_key").top_family[f"{PAR['chrom']}:{_ev}"]
    c["mark_label"] = f"+{int(PAR['size']):,} bp {fam} ({len(ins & car)} of {len(car)})"
    print(f"  {c['sym']}: extra panels {extra or 'none'}", flush=True)

    W = PS.FULL_W; RH = 1.3
    nf = 0; DS0 = pd.DataFrame()
    if os.path.exists(f"{folder}/dapseq.csv") and os.path.getsize(f"{folder}/dapseq.csv") > 1:
        DS0 = pd.read_csv(f"{folder}/dapseq.csv"); nf = len(DS0)
    ngo = sum(1 for g in ("go_cold", "go_ABA", "go_water_deprivation", "go_salt", "go_osmotic", "go_heat", "go_hypoxia")
              if nf and g in DS0 and DS0[g].astype(bool).any())
    H_stack = 1.25 + 0.55 + 0.36 + 0.48 + 0.19 * (ngo + 1) + 0.05 + 0.3 + 0.05 + 0.05 + 0.06 + 0.08 + 0.06 + 0.4 + cargo_height(c)
    # the top-right slot takes the stress heatmap, else the first other extra; the rest go to a third row
    top = "stress" if "stress" in extra else next((k for k in extra if k != "drought"), None)
    row3 = ["expr3", "drought"]                          # SIG5: expression (three groups) and the drought compendium
    y0 = 0.25 + (0.15 if top in ("expression", "flowering") else 0)   # room for the test result set above those panels
    H = y0 + RH + 0.72 + H_stack + ((RH + 1.6) if row3 else 0)
    with PS.style():
        fig = plt.figure(figsize=(W, H))
        def ax_in(x, y, w, h): return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])
        L = iter("ABCDEFGHIJ")
        X0 = 0.95                                        # left edge shared by A and D
        # row 1: garden response, and the stress response when it adds something
        a = ax_in(X0, y0, 1.5, RH); pan_change(a, D, p0, cl, axis); PS.letter(fig, X0 - 0.5, y0 - 0.12, next(L))
        a = ax_in(2.95, y0, 1.15, RH); pan_traj(a, D, p0, cl, axis); PS.letter(fig, 2.55, y0 - 0.12, next(L))
        def extra_panel(k, x, y):
            if k == "expression": pan_expr(ax_in(x, y, 1.6, RH), c, car, ref)
            elif k == "flowering": pan_flowering(ax_in(x, y, 1.75, RH), c, car, ref, folder)
            elif k == "drought": pan_drought(ax_in(x, y, 2.6, RH + 0.6), c)
            elif k == "expr3": pan_expr3(ax_in(x, y, 1.9, RH), c, car, ref)
        if top == "stress":
            a = ax_in(5.1, y0 - 0.1, 1.3, RH + 0.25); pan_stress(a, ATL, fig); PS.letter(fig, 4.2, y0 - 0.12, next(L))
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
            y2 = y1 + hs + 0.75; xs = X0
            for k in row3:
                PS.letter(fig, xs - 0.5, y2 - 0.12, next(L)); extra_panel(k, xs, y2); xs += 3.15

        for ext in ("pdf", "png"):
            fig.savefig(f"{folder}/evidence.{ext}", dpi=300)
        plt.close(fig)
    print(f"  wrote {folder}/evidence.{{pdf,png}}", flush=True)


def main(args):
    cache_only = "--cache-only" in args
    args = [a for a in args if a != "--cache-only"]
    folders = [a for a in args if os.path.isdir(a)] or [FOLDER]
    units = [json.load(open(f"{os.path.dirname(f.rstrip('/'))}/candidate.json"))["unit"] for f in folders]   # the MLE8.5 unit
    axis_cache(units)                                   # one pass over the 22 axes for all of them
    snp_window_cache([json.load(open(f"{f}/candidate.json")) for f in folders])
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
