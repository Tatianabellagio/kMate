"""Chapter 3 defense slides, "SVs are a load": founder spectra, the burden model, its per-garden effect and the
allele-level check. Slide versions of paper Figure 2 A, C, D, E and burden_founder_fitness.

Data: the paper notebook's own data cells (burden/figures.ipynb cells 1, 3, 5, 6, 7) are executed as they are, so
every number here is the paper figure's number (panel from KMATE_PANEL, arch3v2 = 30 gardens, site 33 excluded).
Nothing is re-derived. Run on a compute node, env basic:
    python defense_slides/make_load_slides.py
Frames (defense_slides/purifying_selection/):
  sfs_build_{1..4}          cumulative minor-allele frequency among the 231 founders: synonymous SNPs, + nonsynonymous
                            SNPs, + non-TE coding SV events, + TE-content coding SV events
  founder_burden_fitness    founder coding SV count vs founder mean log fitness over the gardens (OLS line, 95% band)
  burden_regions_{1..3}     burden model 1, % fitness per carried SV event by genomic region; 2 adds the change per °C of
                            garden temperature; 3 fades every region but coding sequence
  burden_content            burden model 2 for coding SVs: all / TE content / non-TE content
  garden_effect_{1,2}       coding-SV effect along garden temperature (model 1 fixed effect + interaction, 95% CI),
                            gardens as a rug; 2 adds the slope and the coldest / warmest values
  allele_change_{1,2}       minor-allele frequency change relative to matched SNPs over three generations, six garden
                            temperature groups; 1 TE-content coding SVs, 2 adds non-TE coding and TE intergenic SVs
Filled markers: permutation p < 0.05 (the paper's tests).
"""
import json
import os
import sys

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statsmodels.api as sm
from scipy import stats

__file__ = os.path.abspath(__file__)                        # lib's panel guard resolves it after the chdir below
sys.path.insert(0, os.path.dirname(__file__))
import slide_style as S  # noqa: E402

TOPIC = "purifying_selection"
BURDEN = os.path.join(S.G, "burden")

# ---------------------------------------------------------------- data: the paper notebook's cells, unchanged
NB = json.load(open(os.path.join(BURDEN, "figures.ipynb")))
ns = {}
cwd = os.getcwd(); os.chdir(BURDEN)                         # the notebook resolves its paths from os.path.abspath("")
for i in (1, 3, 5, 6, 7):
    c = NB["cells"][i]
    assert c["cell_type"] == "code"
    src = "".join(l for l in c["source"] if not l.lstrip().startswith("%"))
    exec(compile(src, f"figures.ipynb cell {i}", "exec"), ns)
os.chdir(cwd)
import importlib; importlib.reload(S)                       # re-apply the slide rcParams after the notebook's imports

M1, M2, inter, mixc, REG = ns["M1"], ns["M2"], ns["inter"], ns["mixc"], ns["REG"]
COL_TE, COL_NTE = mixc(REG["CDS"], "black", 0.35), mixc(REG["CDS"], "white", 0.45)


def ci_row(a, y, est, lo, hi, p, col, ms=11, alpha=1.0, mk="s"):
    a.plot([lo, hi], [y, y], color=col, lw=2.2, alpha=alpha, solid_capstyle="butt", zorder=3)
    a.plot(est, y, mk, ms=ms, color=col, mfc=col if p < 0.05 else "white", mew=2, alpha=alpha, zorder=4)


# ---------------------------------------------------------------- founder spectra
def sfs_frames():
    maf, SYN, NON = ns["maf_sv"].to_numpy(), ns["SYN"], ns["NONSYN"]
    te, nte = ns["SPEC"][0][1], ns["SPEC"][1][1]
    layers = [("synonymous SNPs", SYN, S.GRAY, (0, (4, 2)), 2.2),
              ("nonsynonymous SNPs", NON, "black", "-", 2.2),
              ("coding SVs, non-TE", maf[nte], COL_NTE, "-", 3.0),
              ("coding SVs, TE content", maf[te], COL_TE, "-", 3.4)]
    for k in range(1, len(layers) + 1):
        fig = S.frame(); a = fig.add_axes([0.09, 0.13, 0.5, 0.7])
        for j, (lab, v, col, ls, lw) in enumerate(layers):
            if j >= k: continue
            v = np.sort(v)
            a.step(np.r_[0, v], np.r_[0, np.arange(1, v.size + 1) / v.size], where="post", color=col, ls=ls, lw=lw)
        a.axvline(0.05, color=S.LIGHT, lw=1, ls=":", zorder=0)
        a.set_xlim(0, 0.5); a.set_ylim(0, 1.01)
        a.set_xlabel("Minor-allele frequency among the 231 founders")
        a.set_ylabel("Cumulative proportion of variants")
        fig.text(0.66, 0.80, "Below 5% frequency", fontsize=15, color=S.GRAY)
        for j, (lab, v, col, ls, lw) in enumerate(layers):
            y = 0.71 - j * 0.105
            on = j < k
            fig.add_artist(plt.Line2D([0.66, 0.70], [y + 0.012] * 2, color=col if on else "none", ls=ls, lw=lw,
                                      transform=fig.transFigure))
            fig.text(0.715, y, f"{100 * (v < 0.05).mean():.0f}%", fontsize=22, color=col if on else "none",
                     weight="bold", va="bottom")
            fig.text(0.79, y, f"{lab}\n(n = {v.size:,})", fontsize=13.5, color=S.TXT if on else "none", va="bottom")
        S.save(fig, TOPIC, f"sfs_build_{k}")


# ---------------------------------------------------------------- founders: coding SV count vs fitness
def founder_fitness():
    F, Y = ns["F"], ns["Y"]
    B1 = pd.read_csv(f"{ns['R']}/model1.csv", dtype={"founder": str}).set_index("founder").loc[F.founder]
    x = B1.sv_CDS.to_numpy().astype(float)
    ym = Y.groupby("founder").y.mean().reindex(F.founder).to_numpy()
    ols = sm.OLS(ym, sm.add_constant(x)).fit()
    xx = np.linspace(x.min(), x.max(), 60); pr = ols.get_prediction(sm.add_constant(xx)); ci = pr.conf_int()
    rho = stats.spearmanr(x, ym)
    fig = S.frame(); a = fig.add_axes([0.09, 0.13, 0.55, 0.7])
    a.scatter(x, ym, s=38, color="#9a9a9a", alpha=0.8, lw=0, zorder=2)
    a.fill_between(xx, ci[:, 0], ci[:, 1], color=REG["CDS"], alpha=0.18, lw=0, zorder=1)
    a.plot(xx, pr.predicted_mean, color=REG["CDS"], lw=3, zorder=3)
    a.set_xlabel("Coding SVs carried by the founder")
    a.set_ylabel(f"Founder fitness\n(mean log frequency change, {len(ns['GARDENS'])} gardens)")
    fig.text(0.68, 0.70, f"{len(x)} founders", fontsize=18)
    fig.text(0.68, 0.62, f"Spearman ρ = {rho.statistic:.2f}\np = {rho.pvalue:.1g}", fontsize=16, color=S.GRAY, va="top")
    S.save(fig, TOPIC, "founder_burden_fitness")
    print(f"    founders {len(x)}, OLS slope {ols.params[1]:.4f} per coding SV (p = {ols.pvalues[1]:.2g}); "
          f"Spearman {rho.statistic:.3f} (p = {rho.pvalue:.2g})")


# ---------------------------------------------------------------- burden models
def est(C, t):
    return C.pct[t], C.pct_lo[t], C.pct_hi[t], C.perm_p[t]


REGIONS = [("coding SNPs (per SNP)", "snp_cds", "0.3"), ("coding sequence", "sv_CDS", REG["CDS"]), ("UTR", "sv_UTR", REG["UTR"]),
           ("intron", "sv_intron", REG["intron"]), ("reference TE", "sv_TE", REG["reference TE"]),
           ("promoter", "sv_promoter", REG["promoter"]), ("intergenic", "sv_intergenic", REG["intergenic"])]


def _forest(fig, rows, show_temp, fade=None):
    """rows [(label, model, term, colour, marker)]; fade: labels drawn at low alpha"""
    aL = fig.add_axes([0.25, 0.13, 0.33, 0.7]); aR = fig.add_axes([0.64, 0.13, 0.33, 0.7])
    ys = -np.arange(len(rows), dtype=float)
    vals_L = [v for _, C, t, _, _ in rows for v in est(C, t)[1:3]]
    vals_R = [v for _, C, t, _, _ in rows if t != "snp_cds" for v in est(C, inter(C, t))[1:3]]
    for a, vals in ((aL, vals_L), (aR, vals_R)):
        lo, hi = min(vals + [0]), max(vals + [0]); pad = 0.08 * (hi - lo)
        a.set_xlim(lo - pad, hi + pad); a.set_ylim(ys[-1] - 0.7, 0.7)
        a.axvline(0, color=S.GRAY, lw=1, ls=(0, (4, 3)), zorder=0)
        a.spines["left"].set_visible(False); a.set_yticks([])
    for y, (lab, C, t, col, mk) in zip(ys, rows):
        al = 0.25 if fade and lab in fade else 1.0
        yf = fig.transFigure.inverted().transform(aL.transData.transform((0, y)))[1]
        fig.text(0.235, yf, lab, ha="right", va="center", fontsize=16, color=S.TXT, alpha=al)
        ci_row(aL, y, *est(C, t), col, alpha=al, mk=mk)
        if show_temp and t != "snp_cds":
            ci_row(aR, y, *est(C, inter(C, t)), col, alpha=al, mk=mk)
    aL.set_xlabel("Fitness per carried SV (%)")
    if show_temp:
        aR.set_xlabel("Change per °C warmer garden (%)")
    else:
        aR.set_visible(False)
    return aL, aR


def burden_frames():
    rows = [(lab, M1, t, col, "s") for lab, t, col in REGIONS]
    for k, (temp, fade) in enumerate([(False, None), (True, None),
                                      (True, {r[0] for r in REGIONS} - {"coding sequence"})], 1):
        fig = S.frame(); _forest(fig, rows, temp, fade)
        S.save(fig, TOPIC, f"burden_regions_{k}")
    rows = [("coding SVs, all", M1, "sv_CDS", REG["CDS"], "s"), ("TE content", M2, "sv_TEcds", COL_TE, "o"),
            ("non-TE content", M2, "sv_nTEcds", COL_NTE, "^")]
    fig = S.frame(); aL, aR = _forest(fig, rows, True)
    for y, (_, C, t, col, _) in zip(-np.arange(3), rows):
        for a, (e, _, _, _) in ((aL, est(C, t)), (aR, est(C, inter(C, t)))):
            a.annotate(f"{e:+.2f}%".replace("-", "\u2212"), (e, y), (0, 20), textcoords="offset points",
                       ha="center", va="bottom", fontsize=15, color=col,
                       bbox=dict(fc="white", ec="none", pad=1.5), zorder=5)
    S.save(fig, TOPIC, "burden_content")
    for lab, C, t, _, _ in rows:
        e, lo, hi, p = est(C, t); ei, loi, hii, pi = est(C, inter(C, t))
        print(f"    {lab}: {e:+.2f}% ({lo:+.2f} to {hi:+.2f}, perm p = {p:.2g}); x temp {ei:+.3f}%/°C "
              f"({loi:+.3f} to {hii:+.3f}, perm p = {pi:.2g})")


# ---------------------------------------------------------------- coding effect along garden temperature
def garden_frames():
    """Model 1's coding-SV effect as a function of garden temperature (fixed effect + interaction, 95% CI), gardens as a
    temperature rug. The per-garden random slopes are not drawn: their variance is ~0 in this fit (varcomp.csv), so every
    garden's 'own' estimate sits on the line and adds nothing the line does not already say."""
    k, x = ns["_k"], ns["_x"]
    xx, fit, v = ns["_xx"], ns["_fit"] * k, np.sqrt(ns["_v"]) * k
    sd_slope = (k * ns["_g"].slope_blup).std()
    for f in (1, 2):
        fig = S.frame(); a = fig.add_axes([0.1, 0.17, 0.6, 0.66])
        a.axhline(0, color=S.GRAY, lw=1, ls=(0, (4, 3)), zorder=0)
        a.fill_between(xx, fit - 1.96 * v, fit + 1.96 * v, color=REG["CDS"], alpha=0.15, lw=0, zorder=1)
        a.plot(xx, fit, color=REG["CDS"], lw=3.5, zorder=2)
        lo_y = min((fit - 1.96 * v).min(), 0) - 0.35; a.set_ylim(lo_y, max((fit + 1.96 * v).max(), 0) + 0.2)
        a.scatter(x, np.full_like(x, lo_y + 0.12), s=140, marker="|", c=x, cmap=S.CMAP, norm=S.TNORM, lw=3, zorder=3)
        a.set_xlabel("Garden mean annual temperature (°C)")
        a.set_ylabel("Fitness per carried coding SV (%)")
        fig.text(0.74, 0.72, f"{len(x)} gardens", fontsize=18)
        if f == 2:
            i0, i1 = "sv_CDS", inter(M1, "sv_CDS")
            fig.text(0.74, 0.64, f"{M1.pct[i1]:+.2f}% per SV per °C".replace("-", "\u2212") +
                     f"\npermutation p = {M1.perm_p[i1]:.2g}", fontsize=16, color=REG["CDS"], va="top")
            fig.text(0.74, 0.50, f"Coldest garden {fit[0]:+.2f}%\nWarmest garden {fit[-1]:+.2f}%".replace("-", "\u2212"),
                     fontsize=16, color=S.TXT, va="top")
        S.save(fig, TOPIC, f"garden_effect_{f}")
    print(f"    coding SV effect {fit[0]:+.2f}% at {xx[0]:.1f} °C to {fit[-1]:+.2f}% at {xx[-1]:.1f} °C; "
          f"SD of the garden random slopes {sd_slope:.2g}% per event (not drawn)")


# ---------------------------------------------------------------- allele-level check
def allele_frames():
    TRJ, GL6, GD6 = ns["TRJ"], ns["GL6"], ns["GD6"]
    tg = GD6.groupby("group").bio1.mean()
    panels = [("TE · CDS", "Coding SVs, TE content"), ("non-TE · CDS", "Coding SVs, non-TE"),
              ("TE · intergenic", "Intergenic SVs, TE content")]
    lo_ = min(100 * TRJ[c][1].min() for c, _ in panels); hi_ = max(100 * TRJ[c][2].max() for c, _ in panels)
    for f in (1, 2):
        fig = S.frame()
        for j, (c, lab) in enumerate(panels):
            a = fig.add_axes([0.08 + j * 0.3, 0.13, 0.25, 0.64])
            a.set_ylim(lo_ - 2, hi_ + 2); a.set_xlim(-0.2, 3.3); a.set_xticks([0, 1, 2, 3])
            a.axhline(0, color=S.GRAY, lw=1, ls=(0, (4, 3)), zorder=0)
            a.set_xlabel("Generation")
            if j == 0: a.set_ylabel("Change in SV minor-allele frequency, minus\nmatched SNPs (% of starting frequency)")
            else: a.set_yticklabels([])
            if f == 1 and j > 0:
                a.set_visible(False); continue
            est_, lo, hi = (100 * m for m in TRJ[c])
            gens = np.arange(est_.shape[1])
            for q in range(est_.shape[0]):
                col = S.CMAP(S.TNORM(tg[q])); off = (q - 2.5) * 0.04
                a.errorbar(gens + off, est_[q], yerr=[est_[q] - lo[q], hi[q] - est_[q]], color=col, lw=2.4,
                           elinewidth=1, marker="o", ms=6, capsize=0)
            a.text(0.03, 1.02, lab, transform=a.transAxes, fontsize=15, va="bottom")
        fig.text(0.08, 0.905, "Gardens", fontsize=14, color=S.GRAY, va="center")
        for q in range(len(tg)):
            x0 = 0.15 + q * 0.135
            fig.text(x0, 0.905, "\u25cf", fontsize=20, color=S.CMAP(S.TNORM(tg[q])), va="center")
            fig.text(x0 + 0.017, 0.905, GL6[q], fontsize=14, color=S.TXT, va="center")
        S.save(fig, TOPIC, f"allele_change_{f}")
    e = TRJ["TE · CDS"]
    print("    TE coding SVs, generation 3: " + "; ".join(f"{GL6[q]} {100 * e[0][q, -1]:+.1f}%" for q in range(len(tg))))


if __name__ == "__main__":
    print(f"panel {ns['lib'].PANEL}, {len(ns['GARDENS'])} gardens -> {S.HERE}/{TOPIC}/")
    sfs_frames(); founder_fitness(); burden_frames(); garden_frames(); allele_frames()
