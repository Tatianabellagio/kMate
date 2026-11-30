#!/usr/bin/env python
"""gea_promoter_regulatory.py's hit-vs-non-hit tests, split by climate axis -- is a null result an average of
inflated axes (hits mostly noise, diluting) and clean axes (hits enriched)?

For every axis A and class (sv, smallindel), from results/gea_<cls>_regulatory_units.csv (the `test` step's output, so
the same exact-allele ATAC / motif read-outs, founder-minor re-expression, strata and LD blocks):
  hits         units Bonferroni-significant on A (`hit_axes` contains A)
  background   units significant on NO axis -- a unit that is a hit on another axis is neither, so correlated axes
               do not leak hits into the background
  test         Mantel-Haenszel OR over size x MAF x type strata, 95% LD-block bootstrap CI (gea_region_by_axis.or_with_ci)
               in promoter units and in all units, for the five features of the pooled test
  lambda       genomic inflation of that class on A, from the tile_cr50 scan (median chi2 / 0.455) -- stated, never
               applied (raw LFMM p; the GEA's own hit call)
Axis groups: the 22 axes split into thirds by that class's lambda; a group's hits = units significant on any of its
axes (a unit can be a hit in more than one group), plus `low only` = hits on low-lambda axes and on no other axis.
Trend: weighted regression of per-axis log OR on lambda (weights 1/var from the CI), axes with >= MIN_HITS hits.

Writes results/gea_regulatory_by_axis.csv and notebooks/plots/gea_hit_landscape/regulatory_by_axis_{cls}.png.
Usage: python gea_promoter_regulatory_by_axis.py [plot]   (plot: figures from the saved table)   env: kmate, compute node (sbatch; ~10-20 min).
"""
import os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gea_region_by_axis as GR                                  # noqa: E402
import plot_theme as TH                                          # noqa: E402

GEA = os.path.abspath(os.path.join(HERE, "..", ".."))
TILE = f"{GEA}/r2_gea_nonsnp/phase1_replication/results/multiaxis/tile_cr50"
PLOTS = f"{GEA}/notebooks/plots/gea_hit_landscape"
AXES = [f"bio{i}" for i in range(1, 20)] + ["pc1", "pc2", "pc3"]
FEATS = {"atac_any": "touches an ATAC peak", "atac_2plus": "ATAC peak in ≥ 2 tissues", "tfbs_any": "any motif change",
         "tfbs_lost_any": "motif lost (minor allele)", "tfbs_gained_any": "motif gained (minor allele)"}
LABEL = {"sv": "SVs", "smallindel": "small indels"}
MIN_HITS = 5


def or_ci(D, rng):
    """gea_region_by_axis.or_with_ci, or (OR, nan, nan, nan) when no bootstrap draw is finite (an axis with 1-2 hits)."""
    try:
        return GR.or_with_ci(D, "_x", "hit", rng)
    except IndexError:
        return GR.mh(GR.cell_counts(D, "_x", "hit").sum(0)), np.nan, np.nan, np.nan


def lambdas(cls):
    return {ax: GR.lam(pd.read_csv(f"{TILE}/lfmm_{cls}_gen9_{ax}.csv", usecols=["pval"]).pval.to_numpy()) for ax in AXES}


def run(cls, rng):
    U = pd.read_csv(f"{HERE}/results/gea_{cls}_regulatory_units.csv", low_memory=False)
    ha = U.hit_axes.fillna("").str.split(",")
    on = {ax: ha.map(lambda s, a=ax: a in s).to_numpy() for ax in AXES}
    assert (np.logical_or.reduce(list(on.values())) == U.hit.to_numpy()).all(), "hit_axes disagrees with hit"
    lam = lambdas(cls)
    order = sorted(AXES, key=lambda a: lam[a])
    third = {a: ("low", "mid", "high")[min(2, 3 * i // len(AXES))] for i, a in enumerate(order)}
    groups = {f"{g} λ": np.logical_or.reduce([on[a] for a in AXES if third[a] == g]) for g in ("low", "mid", "high")}
    groups["low λ only"] = groups["low λ"] & ~groups["mid λ"] & ~groups["high λ"]
    never = ~U.hit.to_numpy()
    rows = []
    for name, h in [(a, on[a]) for a in order] + list(groups.items()):
        D0 = U[h | never].assign(hit=h[h | never])
        for scope, D1 in [("promoter", D0[D0.promoter]), ("all", D0)]:
            for f in FEATS:
                D = D1[D1[f].notna()].assign(_x=lambda x, f=f: x[f].astype(bool))
                nh = int(D.hit.sum())
                o, lo, hi, p = or_ci(D, rng) if nh else (np.nan,) * 4
                rows.append(dict(cls=cls, axis=name, lam=lam.get(name, np.nan), lam_group=third.get(name, name),
                                 scope=scope, feature=f, hits=nh, hits_with=int(D[D.hit]._x.sum()),
                                 share_hits=D[D.hit]._x.mean() if nh else np.nan, background=int((~D.hit).sum()),
                                 share_background=D[~D.hit]._x.mean(), OR=o, lo=lo, hi=hi, p=p))
        print(f"  {cls} {name}: λ {lam.get(name, np.nan):.2f}, hits {int(h.sum())} "
              f"(promoter {int((h & U.promoter.to_numpy()).sum())})", flush=True)
    return pd.DataFrame(rows), lam


def trend(R):
    """weighted slope of log OR on lambda across single axes, and its p (z on the slope)."""
    out = []
    for (cls, scope, f), d in R[R.axis.isin(AXES)].groupby(["cls", "scope", "feature"]):
        d = d[(d.hits >= MIN_HITS) & np.isfinite(d.lo) & (d.lo > 0) & (d.OR > 0)]
        if len(d) < 4:
            continue
        y = np.log(d.OR); se = (np.log(d.hi) - np.log(d.lo)) / (2 * 1.96); w = 1 / se ** 2
        X = np.column_stack([np.ones(len(d)), d.lam]); W = np.diag(w)
        cov = np.linalg.inv(X.T @ W @ X); b = cov @ X.T @ W @ y
        z = b[1] / np.sqrt(cov[1, 1])
        from scipy.stats import norm
        out.append(dict(cls=cls, scope=scope, feature=f, n_axes=len(d), slope_logOR_per_lambda=b[1], p=2 * norm.sf(abs(z))))
    return pd.DataFrame(out)


def plot(R, cls, lam):
    d = R[R.cls == cls]
    rows = [a for a in sorted(AXES, key=lambda a: lam[a])] + ["low λ", "mid λ", "high λ", "low λ only"]
    fig, axs = plt.subplots(1, len(FEATS), figsize=(15, 0.27 * len(rows) + 1.6), sharey=True,
                            gridspec_kw=dict(wspace=0.08))
    ypos = {r: i + (1.0 if r not in AXES else 0) for i, r in enumerate(rows)}
    for j, (f, flab) in enumerate(FEATS.items()):
        a = axs[j]
        for scope, col, dy in [("promoter", TH.ACCENT, -0.17), ("all", TH.LABEL, 0.17)]:
            s = d[(d.feature == f) & (d.scope == scope)].set_index("axis")
            for r in rows:
                if r not in s.index or not np.isfinite(s.at[r, "OR"]) or s.at[r, "hits"] == 0:
                    continue
                y = ypos[r] + dy; o, lo, hi = s.at[r, "OR"], s.at[r, "lo"], s.at[r, "hi"]
                thin = s.at[r, "hits"] < MIN_HITS
                if np.isfinite(lo):
                    a.plot([max(lo, 0.1), min(hi, 10)], [y, y], color=col, lw=1.0, alpha=0.35 if thin else 0.9)
                a.plot(min(max(o, 0.1), 10), y, "o", ms=4, mfc="white" if thin else col, mec=col, alpha=0.5 if thin else 1)
        a.axvline(1, color=TH.MUTED, lw=0.8)
        a.axhline(len(AXES) + 0.25, color=TH.AXIS, lw=0.6)
        a.set_xscale("log"); a.set_xlim(0.1, 10)
        a.set_xticks([0.25, 0.5, 1, 2, 4]); a.set_xticklabels(["0.25", "0.5", "1", "2", "4"])
        a.set_xlabel("odds ratio, hit vs never-hit")
        TH.grid_only(a, "x")
        a.text(0.02, 1.01, flab, transform=a.transAxes, fontsize=9, color=TH.LABEL, va="bottom")
    p = d[(d.feature == "atac_any")].pivot(index="axis", columns="scope", values="hits")
    axs[0].set_yticks([ypos[r] for r in rows])
    axs[0].set_yticklabels([f"{r}  λ {lam[r]:.2f}  ({int(p.at[r, 'promoter'])}/{int(p.at[r, 'all'])})" if r in AXES
                            else f"{r}  ({int(p.at[r, 'promoter'])}/{int(p.at[r, 'all'])})" for r in rows])
    axs[0].set_ylim(max(ypos.values()) + 0.8, -0.8)
    axs[0].set_ylabel(f"axis, by λ of {LABEL[cls]}   (hits: promoter / all)")
    TH.note(axs[-1], "● promoter units", x=0.98, y=0.93, color=TH.ACCENT, ha="right")
    TH.note(axs[-1], "● all units", x=0.98, y=0.89, color=TH.LABEL, ha="right")
    TH.note(axs[-1], f"open: < {MIN_HITS} hits", x=0.98, y=0.85, color=TH.MUTED, ha="right")
    for ext in ("png", "pdf"):
        fig.savefig(f"{PLOTS}/regulatory_by_axis_{cls}.{ext}", dpi=170, bbox_inches="tight")
    plt.close(fig)


def main():
    TH.apply(); os.makedirs(PLOTS, exist_ok=True)
    rng = np.random.default_rng(1)
    out, L = [], {}
    for cls in ("sv", "smallindel"):
        R, L[cls] = run(cls, rng); out.append(R)
    R = pd.concat(out, ignore_index=True)
    R.to_csv(f"{HERE}/results/gea_regulatory_by_axis.csv", index=False)
    T = trend(R)
    T.to_csv(f"{HERE}/results/gea_regulatory_by_axis_trend.csv", index=False)
    for cls in L:
        plot(R, cls, L[cls])
    pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500)
    show = R.assign(**{c: R[c].round(2) for c in ["lam", "share_hits", "share_background", "OR", "lo", "hi", "p"]})
    print(show[~show.axis.isin(AXES)].to_string(index=False))
    print(show[show.axis.isin(AXES) & (show.hits >= MIN_HITS) & (show.p < 0.05)].to_string(index=False))
    print(T.round(3).to_string(index=False))
    print(f"wrote results/gea_regulatory_by_axis{{,_trend}}.csv and {PLOTS}/regulatory_by_axis_{{sv,smallindel}}.png")


def replot():
    """figures only, from the saved table (python gea_promoter_regulatory_by_axis.py plot)."""
    TH.apply(); R = pd.read_csv(f"{HERE}/results/gea_regulatory_by_axis.csv")
    for cls, d in R[R.axis.isin(AXES)].groupby("cls"):
        plot(R, cls, d.drop_duplicates("axis").set_index("axis").lam.to_dict())


if __name__ == "__main__":
    replot() if sys.argv[1:] == ["plot"] else main()
