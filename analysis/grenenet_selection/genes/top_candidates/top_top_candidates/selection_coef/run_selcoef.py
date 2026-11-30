#!/usr/bin/env python
"""Selection coefficients of the showcase candidates in every garden, with CAM5 as the calibration check (arch3v2: AOP1,
CIPK3, AFP2; the arch3 run also had FLK, which left the v2 list).

Units (from each folder's candidate.json, so the unit, allele rows and best axis are the dossier's own):
  177_AOP1   22 kb insertion at GS-AOP (Truvari event, 8 records)   axis pc3
  016_CIPK3  90 bp promoter insertion (event, 4 records)            axis bio3
  225_FLK    1 bp promoter insertion                                axis bio4   (arch3 run only)
  297_AFP2   1 bp promoter insertion                                axis bio15
The MINOR allele is scored (plot_variant_garden_grid "minor": for an event the allele at <= 0.5 among called founders;
for a SNP, e.g. CAM5, the allele at <= 0.5 in the seed mix), so s > 0 means the minor allele rose. For AFP2 that allele is Col-0's. An event's frequency is the sum of its member
records (the GEA's rule).

The reported s (user decision 2026-10-24; selcoef.final_s): from the seed mix to each plot's FINAL sampled generation,
  logit p_final = logit p0 + g log(1 + s),   s = exp((logit p_final - logit p0) / g) - 1,
p0 = the seed-mix frequency (af_store p0: mean of the 8 SEEDMIX reps), p_final and g = the plot's pool in the GEA's
last-generation set (lib.POOL_MATRICES pool_gen9_{snp,nonsnp}: r2_gea_nonsnp/phase1_replication/assemble_lastgen.py,
one pool per plot at its last available generation, site 33 excluded: 346 pools / 30 gardens) and that pool's
`generation` column. Per garden one s is fitted to its plots (binomial, k = round(p * flowers)); 95% CI = percentile
bootstrap over plots (selcoef.NBOOT resamples, seed selcoef.SEED).

CAM5 calibration. Wu et al. 2026 (Science) report s = 0.58 (Cadiz, site 4) and -0.47 (Brixen, site 24) for CAM5 SNP
Chr2:11533937 from hapFIRE frequencies (test-selection-coef-CAM5-site-*.txt). The cleaned phase-1 script
(/global/home/users/tbellg/grenephase1-paper/misc/fig-CAM5-selection-coefficient-cleaned.R) shows these are a
GENERATION-1 estimate only (p0 -> generation 1, one step), and its likelihood loop `for (i in seq_along(p0))` runs over
the columns of the global p0 data frame (4), so only the first 4 generation-1 plots in row order enter. The same recipe on
all generation-1 plots of the same hapFIRE data gives 0.427 (Cadiz) / -0.738 (Brixen)
(claude_scratch/selcoef_check_20261023/repro_wu.R). cam5_check.csv reports at CAM5_SNP, on kMate frequencies:
  (i)  the generation-1 Wu recipe on all plots and on the paper's first 4 plots, against both reference values;
       kMate and hapFIRE frequencies differ at this SNP (p0 and p1 are in the table), so agreement is not expected
       to be exact;
  (ii) the reported final-generation s (above).
The old `wu_s` column (an inverse-variance mean of the cumulative one-step s at generations 1-3) is retired: it mixed
1-, 2- and 3-generation s and has no interpretation.

Outputs (results{VSUF}/ here: results_arch3v2/, arch3 results/; and a copy of each gene's rows + figure in its folder):
  results{VSUF}/cam5_check.csv          CAM5 calibration lines (i) and (ii)
  results{VSUF}/selcoef_per_site.csv    one row per unit x garden (final-generation s, CI, plots and g used)
  results{VSUF}/selcoef_final_pools.csv one row per unit x final pool (the data each garden's fit uses)
  results{VSUF}/selcoef_summary.csv     Cadiz, Brixen and the two ends of each unit's own axis
  results{VSUF}/selcoef.{png,pdf}       s against the garden's value on the unit's axis, one panel per unit
  <gene folder>/selection_coef.{csv,png,pdf}
Panel (KMATE_PANEL, default arch3v2): candidate.json, pools (pool_matrices{VSUF} gen9, cross-checked against the
per-plot pools of plot_variant_garden_grid.per_plot_af), af_store p0 and garden climate (30 gardens) all come from lib.
env: kmate; sbatch run.sbatch.
"""
from __future__ import annotations
import os, sys, json
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
TOP = os.path.dirname(HERE)
GS = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))          # analysis/grenenet_selection
sys.path.insert(0, GS)
sys.path.insert(0, os.path.join(GS, "genes", "dissection"))
sys.path.insert(0, HERE)
import lib                                                                  # noqa: E402
import plot_variant_garden_grid as G                                        # noqa: E402
import selcoef as SC                                                        # noqa: E402
import plot_theme as TH                                                     # noqa: E402  (G puts convergence/ on the path)
import matplotlib                                                           # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                             # noqa: E402

RES = f"{HERE}/results{lib.VSUF}"                                            # results_arch3v2 (KMATE_PANEL); arch3: results/
# 225_FLK left the v2 list on arch3v2 (moved to genes/old_candidates/): only the arch3 run had it
CANDS = ["177_AOP1", "016_CIPK3", "225_FLK", "297_AFP2"] if lib.PANEL == "arch3" else ["177_AOP1", "016_CIPK3", "297_AFP2"]
CADIZ, BRIXEN = 4, 24
LASTGEN = 9                                                                 # assemble_lastgen.py's pseudo-generation label
CAM5_SNP = ("Chr2", 11533937)                                               # the SNP of Wu et al.'s CAM5 estimate
# Wu et al. generation-1 values at CAM5_SNP from hapFIRE (mean, lo, hi; repro_wu.log), the 4 plots the published R used
# (hapFIRE row order) and the hapFIRE p0 / flower-weighted generation-1 frequency (hapfire_two_snps.csv)
CAM5_PUBLISHED = {CADIZ: (0.5799, 0.4995, 0.6603), BRIXEN: (-0.4718, -0.5648, -0.3787)}
CAM5_HAPFIRE_ALLPLOTS = {CADIZ: 0.4272, BRIXEN: -0.7378}
CAM5_FIRST4 = {CADIZ: [10, 3, 7, 8], BRIXEN: [1, 3, 12, 10]}
CAM5_HAPFIRE_P = {"p0": 0.058988, CADIZ: 0.08183, BRIXEN: 0.01637}
CLIM = lib.garden_climate()


def flowers_per_pool() -> pd.DataFrame:
    """Flowers collected per pool (site x plot x generation) and its number of sequenced timepoints (gen_matrices)."""
    out = []
    for g in G.GENS:
        rm = pd.read_csv(f"{G.GM}/gen{g}.rowmeta.csv")
        f = rm.groupby(["site", "plot"]).agg(flowers=("flowerscollected", "sum"), n_rows=("flowerscollected", "size"))
        out.append(f.reset_index().assign(generation=g))
    return pd.concat(out, ignore_index=True)


FLOWERS = flowers_per_pool()


def lastgen_meta(kind: str) -> pd.DataFrame:
    m = pd.read_csv(f"{lib.POOL_MATRICES}/pool_gen{LASTGEN}_{kind}.meta.csv")
    assert not m.site.isin(lib.EXCLUDED_SITES).any(), "an excluded site is in the last-generation set"
    assert not m.duplicated(["site", "plot"]).any(), "a plot appears twice in the last-generation set"
    assert m.generation.isin(G.GENS).all()
    return m


LASTGEN_META = {k: lastgen_meta(k) for k in ("snp", "nonsnp")}


def pools(cfg) -> tuple[pd.DataFrame, float]:
    """Per-pool (generations 1-3) frequency of the configured allele with its flower count, and its founding p0."""
    D = G.per_plot_af(cfg).merge(FLOWERS, on=["site", "plot", "generation"], how="left", validate="1:1")
    assert D.flowers.notna().all() and (D.n_timepoints == D.n_rows).all(), "a pool lost timepoints to NaN frequencies"
    return D, float(G.plotted_p0(cfg))


def final_pools(cfg) -> tuple[pd.DataFrame, float]:
    """Each plot's final pool (the GEA's last-generation set) for the configured allele: site, plot, generation g,
    p_final (sum over an event's member records, flipped to the minor allele as in G.per_plot_af) and flowers."""
    kind = "snp" if cfg.get("snp") else "nonsnp"
    ri = [int(cfg["store_row"])] if cfg.get("snp") else (G.unit_rows(cfg) if "unit" in cfg else [G.store_row(cfg)])
    M = np.load(f"{lib.POOL_MATRICES}/pool_gen{LASTGEN}_{kind}_af.npy", mmap_mode="r")
    F = LASTGEN_META[kind][["pool", "site", "plot", "generation", "total_flowers"]].copy()
    assert M.shape[0] == len(F)
    F["af"] = np.asarray(M[:, ri], dtype=np.float64).sum(1)
    if G.minor_is_col0(cfg):
        F["af"] = 1.0 - F["af"]
    assert F.af.notna().all(), "a final pool has no frequency for this unit"
    F = F.rename(columns={"total_flowers": "flowers"})
    # the same pools from the per-plot layer the dossier figures use: frequencies and flowers must agree
    D, p0 = pools(cfg)
    X = F.merge(D, on=["site", "plot", "generation"], how="left", suffixes=("", "_pp"), validate="1:1")
    assert X.af_pp.notna().all(), "a last-generation pool is missing from the per-plot layer"
    # gen_matrices are float16 (rounding <= 2^-12 ~ 2.44e-4 per record on [0.5, 1)); pool_gen9 is float32 of the store
    tol = 2.5e-4 * len(ri) + 1e-6
    assert np.allclose(X.af, X.af_pp, rtol=0, atol=tol), f"pool_gen9 vs per_plot_af: max |d| {np.abs(X.af - X.af_pp).max():.2g}"
    assert np.allclose(X.flowers, X.flowers_pp), "pool_gen9 total_flowers vs gen_matrices flowers"
    return F, p0


def site_estimates(F: pd.DataFrame, p0: float, site: int) -> dict:
    t = F[F.site == site]
    row = dict(site=site, p0=p0, n_plots=len(t), n_flowers=float(t.flowers.sum()))
    for g in G.GENS:
        row[f"n_final_g{g}"] = int((t.generation == g).sum())
    if not len(t):
        return row
    row["g_used"] = ";".join(f"g{g}x{n}" for g, n in t.generation.value_counts().sort_index().items())
    row["g_mean"] = float(t.generation.mean())
    row["p_final"] = float(np.average(t.af, weights=t.flowers)) if t.flowers.sum() > 0 else float(t.af.mean())
    row["k_final"] = float(np.round(t.af * t.flowers).sum())          # 0 = allele absent from every final pool
    e = SC.final_s(p0, t.af.to_numpy(float), t.flowers.to_numpy(float), t.generation.to_numpy(float))
    row.update(s=e["s"], s_lo=e["lo"], s_hi=e["hi"], nboot=e["nboot"], seed=e["seed"])
    return row


def cam5_check() -> pd.DataFrame:
    I = np.load(f"{lib.AF_STORE}/index_snp.npz", allow_pickle=True)
    rows = np.flatnonzero((I["chrom"] == CAM5_SNP[0]) & (I["pos"] == CAM5_SNP[1]))
    assert len(rows) == 1, f"{CAM5_SNP}: {len(rows)} SNP records (multiallelic position?)"
    cfg = dict(snp=True, store_row=int(rows[0]), minor=True)
    D, p0 = pools(cfg)
    F, _ = final_pools(cfg)
    print(f"CAM5 SNP {CAM5_SNP[0]}:{CAM5_SNP[1]}  store_row {cfg['store_row']}  kMate p0 {p0:.4f}"
          f"  (hapFIRE p0 {CAM5_HAPFIRE_P['p0']:.4f})", flush=True)
    out = []
    for site, garden in ((CADIZ, "Cadiz"), (BRIXEN, "Brixen")):
        m, lo, hi = CAM5_PUBLISHED[site]
        g1 = D[(D.site == site) & (D.generation == 1)]
        base = dict(snp=f"{CAM5_SNP[0]}:{CAM5_SNP[1]}", store_row=cfg["store_row"], site=site, garden=garden,
                    kmate_p0=p0, hapfire_p0=CAM5_HAPFIRE_P["p0"],
                    kmate_p_g1=float(np.average(g1.af, weights=g1.flowers)), hapfire_p_g1=CAM5_HAPFIRE_P[site],
                    published_s=m, published_lo=lo, published_hi=hi, hapfire_allplots_s=CAM5_HAPFIRE_ALLPLOTS[site])
        f4 = g1.set_index("plot").loc[CAM5_FIRST4[site]]
        for what, x in (("(i) Wu gen-1 recipe, all gen-1 plots", g1),
                        ("(i) Wu gen-1 recipe, the published first 4 plots", f4)):
            d = SC.wu_one_generation(p0, x.af.to_numpy(float), x.flowers.to_numpy(float))
            out.append(dict(**base, estimate=what, n_plots=len(x), g_used="g1x%d" % len(x), s=d["mean"],
                            s_sd=d["sd"], s_lo=np.nan, s_hi=np.nan))
        e = site_estimates(F, p0, site)
        out.append(dict(**base, estimate="(ii) final-generation s (reported)", n_plots=e["n_plots"], g_used=e["g_used"],
                        s=e["s"], s_sd=np.nan, s_lo=e["s_lo"], s_hi=e["s_hi"]))
    return pd.DataFrame(out)


def unit_cfg(folder: str) -> dict:
    c = json.load(open(f"{TOP}/{folder}/candidate.json"))
    assert lib.PANEL == "arch3" or c.get("panel") == lib.PANEL, f"{folder}: candidate.json is not the {lib.PANEL} dossier"
    cfg = {k: c[k] for k in ("chrom", "pos", "ref_len", "alt_len", "store_row", "unit", "sym", "label_short", "axis")}
    cfg["minor"] = True
    return cfg


def plot_unit(ax, t: pd.DataFrame, axis: str, note: str):
    norm, cmap = TH.climate_norm(axis), TH.climate_cmap(axis)
    t = t.dropna(subset=["s"]).sort_values("clim")
    ax.axhline(0, ls="--", lw=0.8, color="#9A9A9A", zorder=1)
    ax.vlines(t.clim, t.s_lo, t.s_hi, color=TH.FAINT, lw=1.0, zorder=2)
    ax.scatter(t.clim, t.s, s=10 + 3 * t.n_plots, c=[cmap(norm(v)) for v in t.clim],
               edgecolors="white", linewidths=0.4, zorder=3,
               label="seed mix to final generation (95% CI, plots resampled)")
    for site, name in ((CADIZ, "Cadiz"), (BRIXEN, "Brixen")):
        r = t[t.site == site]
        if len(r):
            ax.annotate(name, (r.clim.iloc[0], r.s.iloc[0]), xytext=(4, 4), textcoords="offset points",
                        fontsize=7, color=TH.MUTED)
    ax.annotate(note, xy=(0.03, 0.97), xycoords="axes fraction", va="top", fontsize=7.5, color=TH.LABEL)
    ax.set_xlabel(f"garden {axis}")
    TH.grid_only(ax)


def _write_csv(df: pd.DataFrame, path: str):
    if os.path.lexists(path):
        os.remove(path)                                                      # never in place (hard-linked copies)
    df.to_csv(path, index=False)


def main():
    TH.apply()
    os.makedirs(RES, exist_ok=True)
    for k, m in LASTGEN_META.items():
        print(f"last-generation set ({k}): {len(m)} pools, {m.site.nunique()} gardens, by generation "
              f"{m.generation.value_counts().sort_index().to_dict()}", flush=True)
    print(f"bootstrap: {SC.NBOOT} resamples of plots, seed {SC.SEED}", flush=True)
    cam = cam5_check()
    _write_csv(cam, f"{RES}/cam5_check.csv")
    with pd.option_context("display.width", 250, "display.max_columns", 30, "display.float_format", "{:.3f}".format):
        print(cam[["garden", "estimate", "n_plots", "g_used", "s", "s_sd", "s_lo", "s_hi", "published_s",
                   "hapfire_allplots_s", "kmate_p_g1", "hapfire_p_g1"]].to_string(index=False), flush=True)

    allrows, allpools, summ = [], [], []
    for folder in CANDS:
        cfg = unit_cfg(folder)
        F, p0 = final_pools(cfg)
        allele = G.freq_label(cfg)
        meta = dict(folder=folder, sym=cfg["sym"], unit=cfg["unit"], variant=cfg["label_short"], allele=allele,
                    axis=cfg["axis"])
        allpools.append(F.assign(p0=p0, **meta))
        rows = [site_estimates(F, p0, int(s)) for s in sorted(F.site.unique())]
        T = pd.DataFrame(rows).assign(**meta)
        T["clim"] = T.site.map(CLIM[cfg["axis"]]); T["bio1"] = T.site.map(CLIM.bio1)
        assert T.clim.notna().all() and len(T) == F.site.nunique()
        allrows.append(T)
        _write_csv(T, f"{TOP}/{folder}/selection_coef.csv")
        have = T.dropna(subset=["s"])
        picks = {"Cadiz": CADIZ, "Brixen": BRIXEN,
                 f"lowest {cfg['axis']}": int(have.loc[have.clim.idxmin(), "site"]),
                 f"highest {cfg['axis']}": int(have.loc[have.clim.idxmax(), "site"])}
        for what, s in picks.items():
            summ.append(dict(sym=cfg["sym"], variant=cfg["label_short"], allele=allele, axis=cfg["axis"], garden=what,
                             **T[T.site == s].iloc[0][["site", "clim", "bio1", "p0", "n_plots", "g_used", "p_final",
                                                        "s", "s_lo", "s_hi"]].to_dict()))
        fig, ax = plt.subplots(figsize=(4.2, 3.2))
        plot_unit(ax, T, cfg["axis"], f"{cfg['sym']}  {cfg['label_short']}\n{allele}")
        ax.set_ylabel("selection coefficient s per generation")
        ax.legend(fontsize=6.5, frameon=False, loc="lower right")
        for ext in ("png", "pdf"):
            lib.save_unlinked(fig, f"{TOP}/{folder}/selection_coef.{ext}", dpi=200, bbox_inches="tight")
        plt.close(fig)

    A = pd.concat(allrows, ignore_index=True)
    _write_csv(A, f"{RES}/selcoef_per_site.csv")
    _write_csv(pd.concat(allpools, ignore_index=True), f"{RES}/selcoef_final_pools.csv")
    S = pd.DataFrame(summ)
    _write_csv(S, f"{RES}/selcoef_summary.csv")
    with pd.option_context("display.width", 250, "display.max_columns", 30, "display.float_format", "{:.3f}".format):
        print(S.drop(columns=["variant", "allele"]).to_string(index=False))

    fig, axes = plt.subplots(1, len(CANDS), figsize=(3.3 * len(CANDS), 3.2), sharey=False)
    for ax, folder in zip(axes, CANDS):
        t = A[A.folder == folder]
        plot_unit(ax, t, t.axis.iloc[0], f"{t.sym.iloc[0]}  {t.variant.iloc[0]}")
    axes[0].set_ylabel("selection coefficient s per generation")
    axes[-1].legend(fontsize=6.5, frameon=False, loc="lower right")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        lib.save_unlinked(fig, f"{RES}/selcoef.{ext}", dpi=200, bbox_inches="tight")
    print("done", flush=True)


if __name__ == "__main__":
    main()
