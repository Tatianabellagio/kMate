#!/usr/bin/env python
"""Per-garden change in allele frequency against the garden's climate -- no binning.

The ribbon (plot_variant_garden_ribbon.py) groups gardens into climate bins, which can hide
a trend carried by a few extreme gardens. Here every garden is one dot: its mean frequency
at generation g minus the founding frequency p0, against the garden's value on the climate
axis. One panel per generation (1, 2, 3); a garden with no pools at a generation is absent
from that panel. Dot area = number of sequenced pools; colour = the axis value (same map as
the grid and ribbon). The frequency is the plotted one (an SV EVENT's is the sum over its
member alleles when cfg has "unit"), imported from plot_variant_garden_grid.

Usage: PY plot_variant_garden_change.py '<same JSON cfg as the ribbon>'   (cfg "out" = path stem)
env: kmate. Compute node.
"""
from __future__ import annotations
import os, sys, json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import plot_variant_garden_grid as G                                    # noqa: E402
import plot_variant_garden_ribbon as R                                  # noqa: E402

OUT = G.lib.DISSECTION_PLOTS                                            # results/plots (one folder for every panel)


def main():
    cfg = json.loads(sys.argv[1])
    sym = cfg.get("sym", f"{cfg['chrom']}_{cfg['pos']}")
    cax = cfg.get("climate", "bio1")
    D = G.per_plot_af(cfg)
    p0 = G.plotted_p0(cfg)
    D["clim"] = D.site.map(R.climate_series(cax))
    D = D.dropna(subset=["clim"])
    S = (D.groupby(["site", "generation"]).agg(af=("af", "mean"), n=("af", "size"), clim=("clim", "first"))
         .reset_index())
    S["d"] = S.af - p0
    norm, cmap = G.TH.climate_norm(cax), G.TH.climate_cmap(cax)   # one scale per axis across the project
    gens = [g for g in (1, 2, 3) if (S.generation == g).any()]
    fig, axes = plt.subplots(1, len(gens), figsize=(3.0 * len(gens) + 1.0, 3.0), sharey=True)
    axes = np.atleast_1d(axes).ravel()
    lim = float(np.abs(S.d).max()) * 1.1
    for ax, g in zip(axes, gens):
        t = S[S.generation == g]
        ax.axhline(0, ls="--", lw=0.8, color="#9A9A9A", zorder=1)
        ax.scatter(t.clim, t.d, s=10 + 4 * t.n, c=[cmap(norm(v)) for v in t.clim], alpha=0.85,
                   edgecolors="white", linewidths=0.4, zorder=3)
        ax.annotate(f"generation {g}  ·  {len(t)} gardens", xy=(0.04, 0.96), xycoords="axes fraction",
                    va="top", fontsize=7.5, color="#8A8A8A")
        ax.set_ylim(-lim, lim)
        ax.grid(color="#E6E6E6", lw=0.6); ax.set_axisbelow(True)
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.tick_params(labelsize=7)
    axes[0].set_ylabel(f"{G.freq_label(cfg, short=True)}: p – p0\n{sym} {cfg.get('label', '')}".rstrip(),
                       fontsize=8.5)
    fig.supxlabel(f"garden {cax}" + (f"  ({G.AXIS_LABEL[cax].rsplit('(', 1)[1]}" if "(" in G.AXIS_LABEL.get(cax, "") else ""),
                  fontsize=9)
    fig.subplots_adjust(bottom=0.22, wspace=0.08)
    os.makedirs(OUT, exist_ok=True)
    base = cfg.get("out", f"{OUT}/{sym}__gardenchange")
    for ext in ("png", "pdf"):
        G.lib.save_unlinked(fig, f"{base}.{ext}", dpi=200, bbox_inches="tight")
    print(f"  wrote {base}.png/.pdf")


if __name__ == "__main__":
    main()
