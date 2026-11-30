#!/usr/bin/env python
"""Selection coefficient over ALL generations (1-3) for CAM5 and PKP3, per garden and per cold / warm garden group.

Why: the CAM5 defense slide's s (Wu et al. recipe, grenephase1-paper/misc/fig-CAM5-selection-coefficient-cleaned.R)
is one garden at a time and generation 1 only; the reported per-garden s of run_selcoef (selcoef.final_s) uses only
each plot's LAST sampled generation. Here every pool of generations 1, 2 and 3 enters:

    logit p_{plot,g} = logit p0 + g log(1 + s)        k = round(p * flowers) ~ Binomial(flowers, p_{plot,g})

(selcoef._pergen_mle: the same model and likelihood as final_s, fitted to all pools). Pools of one plot in successive
generations are one lineage, so they are not independent: CIs resample whole units, never single pools
  per garden   percentile bootstrap over PLOTS (each with all its generations)
  per group    percentile bootstrap over GARDENS (each with all its plots and generations)
GARDEN-LEVEL group summary (s_garden_median; recommended for the slides, audit 2026-11-12): each garden's own
all-generation s, then the median over the group's gardens, 95% CI = bootstrap over gardens; every garden counts once.
The pooled group fit (s_allgen) weights each pool by its flowers, so it is dominated by generation 1 and by a few large
gardens (bio1 cold: site 23 holds 70% of the flowers; PKP3 pc1 warm: site 5 holds 35%) and pools of one plot enter as
independent binomials; it is kept for comparison, with the generation-1-only and last-generation-only fits on the same
pools. Last generation here = each plot's latest pool in this layer, which is final_s's input except plots 13_10 and
43_1, whose last pools (13_3_10, 43_2_1) are missing from gen_matrices and so from the GEA last-generation set.

Units: CAM5 SNP Chr2:11533937 (run_selcoef.CAM5_SNP), PKP3 1,274 bp promoter deletion (dossier json, unit 556065);
minor allele scored (s > 0 = minor allele rose). Pools: run_selcoef.pools (plot_variant_garden_grid.per_plot_af:
site x plot x generation, flower-weighted over timepoints, site 33 excluded by lib). Groups, the same for both genes: bio1 < 10 and > 15 degC
(the CAM5 slide's cuts), and the lowest / highest third of the 30 gardens on bio1 and on climate PC1.

Output: results{VSUF}/allgen_s_per_garden.csv, results{VSUF}/allgen_s_groups.csv
    KMATE_PANEL=arch3v2 python allgen_s.py      (compute node, env kmate; a few minutes)
"""
from __future__ import annotations
import os, sys, json
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_selcoef as R                                                     # noqa: E402  (imports lib, panel guard)
import selcoef as SC                                                        # noqa: E402

lib = R.lib
NBOOT, SEED = 2000, 1
CJ = os.path.join(R.GS, "genes", "convergence", f"results{lib.VSUF}", "candidates")


def cfg_cam5():
    I = np.load(f"{lib.AF_STORE}/index_snp.npz", allow_pickle=True)
    rows = np.flatnonzero((I["chrom"] == R.CAM5_SNP[0]) & (I["pos"] == R.CAM5_SNP[1]))
    assert len(rows) == 1
    return dict(snp=True, store_row=int(rows[0]), minor=True)


def cfg_pkp3():
    c = json.load(open(f"{CJ}/PKP3.json"))
    assert c.get("panel") == lib.PANEL
    cfg = {k: c[k] for k in ("chrom", "pos", "ref_len", "alt_len", "store_row", "unit", "sym", "label_short", "axis")}
    cfg["minor"] = True
    return cfg


def fit(p0, t):
    return SC._pergen_mle(p0, t.af.to_numpy(float), t.flowers.to_numpy(float), t.generation.to_numpy(float))


def boot(p0, t, by, rng):
    """percentile CI resampling whole `by` units (each with all its pools)."""
    parts = [g for _, g in t.groupby(by)]
    b = [fit(p0, pd.concat([parts[i] for i in rng.integers(0, len(parts), len(parts))])) for _ in range(NBOOT)]
    return np.percentile(b, [2.5, 97.5])


def last_gen(t):
    return t.loc[t.groupby(["site", "plot"]).generation.idxmax()]


def main():
    clim = R.CLIM
    units = {"CAM5": cfg_cam5(), "PKP3": cfg_pkp3()}
    per, grp = [], []
    for sym, cfg in units.items():
        D, p0 = R.pools(cfg)
        D = D[~D.site.isin(lib.EXCLUDED_SITES)].dropna(subset=["af"])
        D = D[D.generation.isin([1, 2, 3])]
        D["plotid"] = D["site"].astype(str) + "_" + D["plot"].astype(str)
        assert D.site.nunique() == len(R.CLIM), D.site.nunique()
        print(f"{sym}: p0 {p0:.4f}, {len(D)} pools, {D.plotid.nunique()} plots, 30 gardens", flush=True)
        rng = np.random.default_rng(SEED)
        for site, t in D.groupby("site"):
            lo, hi = boot(p0, t, "plotid", rng)
            per.append(dict(sym=sym, site=int(site), bio1=float(clim.loc[site, "bio1"]), pc1=float(clim.loc[site, "pc1"]),
                            p0=p0, n_plots=t.plotid.nunique(), n_pools=len(t),
                            gens=";".join(f"g{g}x{n}" for g, n in t.generation.value_counts().sort_index().items()),
                            s_allgen=fit(p0, t), lo=lo, hi=hi, s_lastgen=fit(p0, last_gen(t)),
                            s_gen1=fit(p0, t[t.generation == 1]) if (t.generation == 1).any() else np.nan))
        g = clim.loc[sorted(D.site.unique())]
        groupings = {"bio1 < 10 / > 15 degC": (g.index[g.bio1 < 10], g.index[g.bio1 > 15])}
        for ax in ("bio1", "pc1"):                           # the same rule for every gene: thirds of the 30 gardens
            q1, q2 = np.quantile(g[ax], [1 / 3, 2 / 3])
            groupings[f"{ax} lowest / highest third"] = (g.index[g[ax] <= q1], g.index[g[ax] >= q2])
        for gname, (cold, warm) in groupings.items():
            for side, sites in (("cold", cold), ("warm", warm)):
                t = D[D.site.isin(sites)]
                row = dict(sym=sym, grouping=gname, group=side, sites=" ".join(map(str, sorted(int(s) for s in sites))),
                           n_gardens=len(sites), n_plots=t.plotid.nunique(), n_pools=len(t), p0=p0)
                for est, x in (("allgen", t), ("gen1", t[t.generation == 1]), ("lastgen", last_gen(t))):
                    lo, hi = boot(p0, x, "site", rng)
                    row.update({f"s_{est}": fit(p0, x), f"lo_{est}": lo, f"hi_{est}": hi})
                gs = np.array([r["s_allgen"] for r in per if r["sym"] == sym and r["site"] in set(int(x) for x in sites)])
                assert len(gs) == len(sites)
                bm = [np.median(gs[rng.integers(0, len(gs), len(gs))]) for _ in range(NBOOT)]
                row.update(s_garden_median=float(np.median(gs)), lo_garden_median=float(np.percentile(bm, 2.5)),
                           hi_garden_median=float(np.percentile(bm, 97.5)), s_garden_mean=float(gs.mean()),
                           n_pos=int((gs > 0).sum()), n_neg=int((gs < 0).sum()))
                grp.append(row)
    os.makedirs(R.RES, exist_ok=True)
    P, Gt = pd.DataFrame(per), pd.DataFrame(grp)
    P.to_csv(f"{R.RES}/allgen_s_per_garden.csv", index=False)
    Gt.to_csv(f"{R.RES}/allgen_s_groups.csv", index=False)
    pd.set_option("display.width", 250)
    print(Gt.drop(columns=["sites"]).round(3).to_string(index=False))
    print(P[P.site.isin([R.CADIZ, R.BRIXEN])].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
