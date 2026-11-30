#!/usr/bin/env python
"""Per-garden trajectory of ONE variant, condensed to a single row along the climate gradient.

`plot_variant_garden_grid.py` gives one panel per garden (30 panels). That is the right
dossier figure but it is too large for a talk. Here the gardens are grouped into a few
bins along the climate axis and each bin becomes one panel, left (coldest) to right
(warmest), so the gradient reads across the page in one line.

Per panel:
  * faint line   one per garden in the bin -- that garden's mean frequency per generation
  * bold line    the bin mean over gardens (gardens weighted equally, not pools)
  * dashed grey  the founding frequency p0, shared by every garden, so rise/fall is read
                 against the start (unlabelled in the figure -- it is explained in the talk)
  * colour       the bin's mean position on the climate axis, blue -> red

Data, p0 and the per-pool aggregation are imported from plot_variant_garden_grid, not
reimplemented, so the two figures cannot drift apart.

Binning: `bins` (default 5) quantile bins of the climate axis, so panels hold comparable
numbers of gardens; the actual range and garden count are annotated in each panel. Pass
`bin_edges` to force explicit cut points instead.

No titles (project convention): bin identity is an in-panel annotation.

Usage (JSON config as argv[1], same keys as the grid script plus `bins`):
  PY plot_variant_garden_ribbon.py '{"chrom":"Chr4","pos":7011705,"ref_len":1225,
     "alt_len":61,"sym":"GPX6","label":"1164 bp promoter deletion","climate":"pc1","bins":5}'

env: kmate.  Run on a compute node.
"""
from __future__ import annotations
import os
import sys
import json
import numpy as np
import pandas as pd
import matplotlib
if "ipykernel" not in sys.modules:      # batch jobs: Agg; a notebook keeps its inline backend (Agg here hid its figures)
    matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import plot_variant_garden_grid as G                                    # noqa: E402
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import lib                                                              # noqa: E402

OUT = lib.DISSECTION_PLOTS                                              # results/plots (one folder for every panel)


def climate_series(cax: str) -> pd.Series:
    """Garden value on the chosen climate axis, for the gardens with data (lib.garden_climate: the project's one table, 30
    gardens, site 33 excluded)."""
    return lib.garden_climate()[cax]


def main():
    cfg = json.loads(sys.argv[1])
    sym = cfg.get("sym", f"{cfg['chrom']}_{cfg['pos']}")
    nbin = int(cfg.get("bins", 5))
    cax = cfg.get("climate", "bio1")

    D = G.per_plot_af(cfg)
    p0 = G.plotted_p0(cfg)                     # record or event, minor allele when asked
    D["clim"] = D.site.map(climate_series(cax))
    D = D.dropna(subset=["clim"])
    D["site"] = D.site.astype(int)

    site_c = D.groupby("site")["clim"].first().sort_values()
    smean = D.groupby(["site", "generation"]).af.mean().rename("af").reset_index()
    smean["clim"] = smean.site.map(site_c)

    # quantile bins unless explicit edges are given
    if "bin_edges" in cfg:
        edges = np.asarray(cfg["bin_edges"], float)
    elif cfg.get("bin_mode") == "width":           # equal-width bins on the climate axis: an extreme tail stays apart
        edges = np.linspace(site_c.min(), site_c.max(), nbin + 1)
    else:
        edges = np.quantile(site_c.to_numpy(), np.linspace(0, 1, nbin + 1))
    edges[0] -= 1e-9; edges[-1] += 1e-9
    site_bin = pd.Series(np.digitize(site_c.to_numpy(), edges[1:-1]), index=site_c.index)
    nbin = int(site_bin.max()) + 1

    norm, cmap = G.TH.climate_norm(cax), G.TH.climate_cmap(cax)   # one scale per axis across the project
    yhi = float(max(smean.af.max(), p0)) * 1.10
    print(f"{sym} {cfg['chrom']}:{cfg['pos']}  p0={p0:.4f}  {len(site_c)} gardens, "
          f"{cax} {site_c.min():.2f}..{site_c.max():.2f} -> {nbin} bins")

    fig, axes = plt.subplots(1, nbin, figsize=(2.35 * nbin + 1.0, 2.55),
                             sharex=True, sharey=True)
    axes = np.atleast_1d(axes).ravel()
    for b, ax in enumerate(axes):
        sites = list(site_bin[site_bin == b].index)
        sub = smean[smean.site.isin(sites)]
        bc = cmap(norm(float(site_c[sites].mean())))
        ax.axhline(p0, ls="--", lw=0.8, color="#9A9A9A", zorder=1)
        pool = D[D.site.isin(sites)]                       # one dot per sequenced pool
        _j = np.random.default_rng(0).uniform(-0.09, 0.09, len(pool))
        ax.scatter(pool.generation.to_numpy() + _j, pool.af.to_numpy(), s=7,
                   c=[cmap(norm(v)) for v in pool.clim], alpha=0.75, linewidths=0,
                   zorder=2)
        for s in sites:                                    # one faint line per garden
            t = sub[sub.site == s].sort_values("generation")
            ax.plot(np.r_[0, t.generation.to_numpy()], np.r_[p0, t.af.to_numpy()],
                    color=cmap(norm(float(site_c[s]))), lw=0.8, alpha=0.45, zorder=3)
        m = sub.groupby("generation").af.mean()             # bin mean over gardens
        ax.plot(np.r_[0, m.index.to_numpy()], np.r_[p0, m.to_numpy()],
                color=bc, lw=2.6, marker="o", ms=4.5, zorder=4)
        # the axis VALUE is not quoted: pc1 units are not interpretable on a slide, and the
        # colour bar already carries the ordering. Only the garden count is stated.
        ax.annotate(f"{len(sites)} gardens", xy=(0.04, 0.96), xycoords="axes fraction",
                    va="top", fontsize=7.5, color="#8A8A8A")
        ax.set_xticks([0, 1, 2, 3])
        ax.set_ylim(-yhi * 0.04, yhi)
        ax.grid(color="#E6E6E6", lw=0.6)
        ax.set_axisbelow(True)
        for sp in ax.spines.values():
            sp.set_visible(False)
    axes[0].set_ylabel(f"{G.freq_label(cfg, short=True)}\n{sym} {cfg.get('label', '')}".rstrip(), fontsize=8.5)
    fig.supxlabel("generation   (0 = founding seed mix)", fontsize=9)
    fig.subplots_adjust(bottom=0.21)                       # room for the shared x label
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap); sm.set_array([])
    cb = fig.colorbar(sm, ax=axes.tolist(), pad=0.012, fraction=0.022)
    # the full axis name ("garden mean temperature of coldest quarter, bio11 (°C)") overruns a one-row figure
    _u = G.AXIS_LABEL.get(cax, "")
    cb.set_label(f"garden {cax}" + (f" ({_u.rsplit('(', 1)[1]}" if "(" in _u else ""), fontsize=8)
    cb.ax.tick_params(labelsize=7)
    os.makedirs(OUT, exist_ok=True)
    base = cfg.get("out", f"{OUT}/{sym}__gridline")
    for ext in ("png", "pdf"):
        lib.save_unlinked(fig, f"{base}.{ext}", dpi=200, bbox_inches="tight")
    print(f"  wrote {base}.png/.pdf")
    for b in range(nbin):
        sites = list(site_bin[site_bin == b].index)
        m = smean[smean.site.isin(sites)].groupby("generation").af.mean()
        print(f"  bin {b}: {G._fmt_axis(cax, site_c[sites].min())}..{G._fmt_axis(cax, site_c[sites].max())} "
              f"n={len(sites):>2}  p0={p0:.3f} -> " + " -> ".join(f"{v:.3f}" for v in m))


if __name__ == "__main__":
    main()
