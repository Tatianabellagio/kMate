"""PKP3 allele-frequency change as separate plot pieces in the style of the CAM5 defense slide (Chapter 2, slide 113),
for the user to assemble in Slides (boxes, arrows, group labels and the s text are added there):

  strip   every garden as a small trajectory (plots as dots, garden mean as line, generations 0-3 inside its slot),
          gardens ordered along the climate axis, alternate grey bands, the colour bar beneath and brackets over the
          cold and warm groups
  cold    the cold group summarised: plots as dots, mean trajectory + 95% CI ribbon over gardens
  warm    the same for the warm group (same y scale as cold and strip)

Data
  trajectories  generation 1-3 pools (evidence_PKP3.garden -> plot_variant_garden_grid.per_plot_af: one row per
                site x plot x generation, flower-weighted over timepoints), minor (deletion) allele, minus p0
  s (printed)   median over the group's gardens of each garden's per-generation s fitted over ALL generations 1-3
                (selection_coef/allgen_s.py master tables results{VSUF}/allgen_s_groups.csv s_garden_median,
                allgen_s_per_garden.csv; 95% CI = bootstrap over gardens)
  ribbon        mean of garden means per generation +/- t(0.975, n-1) x SEM over gardens; the set of gardens differs
                between generations (printed), so part of the step-to-step change is garden composition
  GEA p         the LFMM p of the SV event on the axis (lfmm_sv_gen9_<axis>.csv, unit 556065)

Gardens are ordered along --axis (default pc1, the axis PKP3 was found on; bio1 = mean annual temperature as on the
CAM5 slide). Groups: lowest and highest third of the 30 gardens on that axis (the rule used for CAM5 on bio1).

    KMATE_PANEL=arch3v2 python defense_slides/make_pkp3_cam5_style.py [--axis pc1|bio1]   (compute node, env kmate)
Writes defense_slides/examples/PKP3/cam5style/PKP3_{strip,cold,warm}_<axis>.{png,svg} (transparent) and
PKP3_selcoef_<axis>.txt (the numbers for the s box).
"""
import argparse, importlib.util, json, os, sys
import numpy as np, pandas as pd
from scipy import stats
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.patches import Rectangle

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import slide_style as S  # noqa: E402

def _imp(name, path):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m); return m

FOLDER = f"{S.G}/genes/top_candidates/top_top_candidates/048_PKP3"
SCDIR = f"{S.G}/genes/top_candidates/top_top_candidates/selection_coef"
M = _imp("evidence_PKP3", f"{FOLDER}/evidence_PKP3.py")
SC = _imp("selcoef", f"{SCDIR}/selcoef.py")
lib = M.lib
SYM, UNIT = "PKP3", 556065
OUT = os.path.join(HERE, "examples", "PKP3", "cam5style")

COLD, WARM = "#4E99C5", "#C4403C"          # the CAM5 figure (grenephase1-paper misc/fig-CAM5-followup.R)
INK, GRID = "#444444", "#dcdcdc"
AXIS_TXT = {"pc1": ("Garden climate PC1", "cold, wet", "warm, dry"),
            "bio1": ("Garden mean annual temperature (°C)", None, None)}
YT = [0, 25, 50, 75]; YL = ["0%", "+25%", "+50%", "+75%"]


def groups(g, axis):
    """g: per-garden axis value (Series by site) -> (cold sites, warm sites)."""
    q1, q2 = np.quantile(g, [1 / 3, 2 / 3])                   # the same rule on any axis: thirds of the 30 gardens
    return g.index[g <= q1], g.index[g >= q2]


def gea_p(axis):
    sv = pd.read_csv(f"{lib.GEA_TILE}/lfmm_sv_gen9_{axis}.csv", usecols=["unit", "pval"])
    return float(sv[sv.unit == UNIT].pval.min())


def traj_mean(D, p0):
    """garden-mean change per generation (each garden = mean of its plots), then mean and 95% CI over gardens."""
    gm = D.groupby(["site", "generation"]).af.mean().reset_index()
    m = gm.groupby("generation").af.agg(["mean", "sem", "count"])
    tq = stats.t.ppf(0.975, np.maximum(m["count"] - 1, 1))      # few gardens per generation: t, not 1.96
    gens = np.array([0] + list(m.index))
    mean = np.array([0] + list((m["mean"] - p0) * 100))
    half = np.array([0] + list(tq * m["sem"].fillna(0) * 100))
    return gens, mean, mean - half, mean + half, [0] + list(m["count"])


def style_y(ax, ylim):
    ax.set_ylim(*ylim); ax.set_yticks(YT); ax.set_yticklabels(YL)
    for v in YT[1:]:
        ax.axhline(v, color=GRID, lw=0.8, zorder=0)
    for sp in ax.spines.values(): sp.set_visible(False)
    ax.tick_params(length=0, labelsize=13, colors=INK)
    ax.set_ylabel("Allele frequency change", fontsize=14, color=INK)


def save(fig, name):
    os.makedirs(OUT, exist_ok=True)
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), dpi=200, transparent=True, bbox_inches="tight", pad_inches=0.05)
    plt.close(fig); print("wrote", os.path.join(OUT, f"{name}.{{png,svg}}"))


def summary(D, p0, col, ylim, name, rng):
    fig = plt.figure(figsize=(3.4, 3.0)); ax = fig.add_axes([0.25, 0.2, 0.72, 0.76]); ax.patch.set_alpha(0)
    style_y(ax, ylim)
    ax.axhline(0, color="0.55", lw=0.9, ls=(0, (3, 2)), zorder=1)
    ax.scatter(D.generation + rng.uniform(-0.12, 0.12, len(D)), (D.af - p0) * 100, s=14, color=D.color, alpha=0.55,
               lw=0, zorder=2)
    gens, mean, lo, hi, ng = traj_mean(D, p0)
    print(f"  {name}: gardens per generation 1-3 {ng[1:]}")
    ax.fill_between(gens, lo, hi, color=col, alpha=0.2, lw=0, zorder=3)
    ax.plot(gens, mean, color=col, lw=2.4, zorder=4)
    ax.plot(gens[1:], mean[1:], "o", color=col, ms=5, zorder=5)
    ax.plot([0], [0], "o", color="#222222", ms=6, zorder=5)
    ax.set_xlim(-0.25, 3.35); ax.set_xticks([1, 2, 3])
    ax.set_xlabel("Generations", fontsize=14, color=INK)
    save(fig, name)


def strip(D, p0, g, norm, cold, warm, axis, ylim, rng):
    order = list(g.index); n = len(order)
    fig = plt.figure(figsize=(12.0, 3.4))
    ax = fig.add_axes([0.07, 0.36, 0.92, 0.6]); ax.patch.set_alpha(0)
    span, pad = 0.78, 0.11                                   # slot width used by gens 0..3, left pad
    for i, site in enumerate(order):
        if i % 2 == 0:
            ax.add_patch(Rectangle((i, ylim[0]), 1, ylim[1] - ylim[0], facecolor="#f1f1f1", edgecolor="none", zorder=0))
        d = D[D.site == site]; col = S.CMAP(norm(g[site]))
        xx = i + pad + d.generation / 3 * span
        ax.scatter(xx + rng.uniform(-0.05, 0.05, len(d)), (d.af - p0) * 100, s=7, color=col, alpha=0.55, lw=0, zorder=2)
        m = d.groupby("generation").af.mean()
        gx = [i + pad] + list(i + pad + m.index / 3 * span); gy = [0] + list((m - p0) * 100)
        ax.plot(gx, gy, color=col, lw=1.8, zorder=3); ax.plot(gx[1:], gy[1:], "o", color=col, ms=3, zorder=4)
    style_y(ax, ylim)
    ax.axhline(0, color="0.45", lw=0.8, zorder=1)
    ax.set_xlim(0, n); ax.set_xticks([])
    for sites, col in ((cold, COLD), (warm, WARM)):          # brackets over the two groups
        idx = [order.index(s) for s in sites]; a0, a1 = min(idx), max(idx) + 1
        yb = ylim[1] * 0.97
        ax.plot([a0, a0, a1, a1], [yb - 8, yb, yb, yb - 8], color=col, lw=1.4, clip_on=False, zorder=5)
    cb = fig.add_axes([0.07, 0.2, 0.92, 0.07]); cb.set_xlim(0, n); cb.set_ylim(0, 1); cb.axis("off")
    for i, site in enumerate(order):
        cb.add_patch(Rectangle((i, 0), 1, 1, facecolor=S.CMAP(norm(g[site])), edgecolor="none"))
    title, lo_lab, hi_lab = AXIS_TXT[axis]
    if axis == "bio1":
        lo_lab, hi_lab = f"{g.min():.0f}°C", f"{g.max():.0f}°C"
    cb.text(0, -0.25, lo_lab, ha="left", va="top", fontsize=13, color=INK, transform=cb.transData)
    cb.text(n, -0.25, hi_lab, ha="right", va="top", fontsize=13, color=INK, transform=cb.transData)
    cb.text(n / 2, -0.25, title, ha="center", va="top", fontsize=14, color=INK, transform=cb.transData)
    save(fig, f"{SYM}_strip_{axis}")


def main(axis):
    c = json.load(open(f"{FOLDER}/candidate.json"))
    D, p0, cl = M.garden(c, axis)                            # per pool: site, plot, generation, af, clim
    assert not D.site.isin(lib.EXCLUDED_SITES).any()
    g = D.drop_duplicates("site").set_index("site").clim.sort_values()
    assert len(g) == 30, f"{len(g)} gardens"
    norm = S.TNORM if axis == "bio1" else Normalize(g.min(), g.max())
    D["color"] = [S.CMAP(norm(v)) for v in D.clim]
    cold, warm = groups(g, axis)

    # s over ALL generations 1-3, per group and per garden: the master tables of selection_coef/allgen_s.py
    GR_ = pd.read_csv(f"{SCDIR}/results{lib.VSUF}/allgen_s_groups.csv")
    GR_ = GR_[(GR_.sym == SYM) & (GR_.grouping == f"{axis} lowest / highest third")]
    T = pd.read_csv(f"{SCDIR}/results{lib.VSUF}/allgen_s_per_garden.csv"); T = T[T.sym == SYM].set_index("site")
    assert np.allclose(T.p0, p0, atol=1e-4), f"p0 of the s fit {T.p0.iloc[0]} vs the trajectories {p0}"
    sc, sw = (GR_[GR_.group == k].iloc[0] for k in ("cold", "warm"))
    for r, sites in ((sc, cold), (sw, warm)):                # the table's groups are this script's groups
        assert r.sites.split() == [str(s) for s in sorted(int(s) for s in sites)], (r.sites, sorted(sites))
    p = gea_p("pc1")
    line = lambda lab, r, sites, sign: (
        f"s_{lab} = {r.s_garden_median:+.2f}  (median over {len(sites)} gardens of each garden's s over generations 1-3; "
        f"95% CI over gardens {r.lo_garden_median:+.2f} to {r.hi_garden_median:+.2f}; "
        f"{int((sign * T.loc[sites].s_allgen > 0).sum())}/{len(sites)} gardens s {'>' if sign > 0 else '<'} 0; "
        f"pooled flower-weighted fit {r.s_allgen:+.2f}; sites {sorted(int(s) for s in sites)})\n")
    txt = (f"PKP3 1,274 bp promoter deletion (minor allele), p0 = {p0:.3f}; gardens ordered by {axis}\n"
           f"s per generation over ALL generations 1-3, one estimate per garden, median over gardens (selection_coef/allgen_s.py)\n"
           + line("cold", sc, cold, -1) + line("warm", sw, warm, +1) +
           f"GEA (LFMM, climate PC1, 30 gardens) p = {p:.1e}\n")
    os.makedirs(OUT, exist_ok=True)
    open(os.path.join(OUT, f"{SYM}_selcoef_{axis}.txt"), "w").write(txt); print(txt)

    y = (D.af - p0) * 100
    ylim = (min(-18, y.min() - 4), max(85, y.max() + 4))     # one y scale for strip, cold and warm
    rng = np.random.default_rng(0)
    strip(D, p0, g, norm, cold, warm, axis, ylim, rng)
    summary(D[D.site.isin(cold)], p0, COLD, ylim, f"{SYM}_cold_{axis}", rng)
    summary(D[D.site.isin(warm)], p0, WARM, ylim, f"{SYM}_warm_{axis}", rng)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--axis", default="pc1", choices=["pc1", "bio1"])
    main(ap.parse_args().axis)
