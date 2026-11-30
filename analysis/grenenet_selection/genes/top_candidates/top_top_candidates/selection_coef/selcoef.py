#!/usr/bin/env python
"""Selection coefficient of one variant (or SV event) in one garden, from its pool frequencies.

One pool = site x plot x generation, timepoints merged flower-weighted; n = flowers collected in the pool;
k = round(p * n). Both estimators below use this binomial term (run_selcoef.py feeds final_s the GEA last-generation
pools, pool_matrices gen9; wu_one_generation the generation-1 pools of plot_variant_garden_grid.per_plot_af).
s is fitted on log(1+s) in [-12, 12]: s = -0.99999 means the allele was absent from every pool (or resample).

final_s   THE REPORTED s (user decision 2026-10-24): from the seed mix to each plot's final sampled generation.
     For one plot with final frequency p and last generation g,
       logit p = logit p0 + g log(1 + s),   i.e.   s = exp((logit p - logit p0) / g) - 1,
     a constant per-generation s (genic, haploid / selfing). A garden's s is the maximum-likelihood value of that model
     over its plots' final pools (each plot enters once, with its own g):
       L(s) = sum_plots dbinom(k_i; n_i, expit(logit p0 + g_i log(1+s)))
     95% CI: percentile bootstrap over plots (plots resampled with replacement, fixed seed), so it carries the
     replicate-to-replicate variance the binomial term leaves out. With one or two plots the CI is degenerate or very
     wide: read it with n_plots.

wu_one_generation   The generation-1 recipe of Wu et al. 2026 (Science) for CAM5, kept only for the calibration check in
     run_selcoef.py: the flat-prior pseudo-posterior of s from p0 to the pools of generation 1,
       L(s) = sum_i dbinom(k_i; n_i, p0 (1+s) / (p0 (1+s) + 1 - p0)),
     its mean and SD on a grid of s (grenephase1-paper/misc/fig-CAM5-selection-coefficient-cleaned.R).

env: kmate. Pure functions; run_selcoef.py drives them.
"""
from __future__ import annotations
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import expit, logit, gammaln

NBOOT, SEED = 2000, 1


def _binom_ll(k, n, p):
    """log dbinom(k; n, p), elementwise (broadcasts over a grid of p values)."""
    p = np.clip(p, 1e-300, 1 - 1e-16)
    return (gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1) + k * np.log(p) + (n - k) * np.log1p(-p))


def _p_after(p0, s, g=1):
    """frequency after g generations of selection s from p0 (genic, haploid/selfing)."""
    return expit(logit(p0) + g * np.log1p(s))


def wu_one_generation(p0: float, p: np.ndarray, n: np.ndarray, npts: int = 4001) -> dict:
    """Wu et al. pseudo-posterior of s from p0 to the pools of ONE generation. Returns mean, sd, MLE, grid edges."""
    k = np.round(p * n)
    N = n.sum()
    phat = np.clip(k.sum() / N, 0.5 / N, 1 - 0.5 / N)              # closed-form MLE (all pools share p0)
    s_hat = (phat / (1 - phat)) / (p0 / (1 - p0)) - 1
    se = (1 + s_hat) / np.sqrt(N * phat * (1 - phat))              # delta-method SE, only to place the grid
    lo, hi = max(-0.9999, s_hat - 15 * se), s_hat + 15 * se
    grid = np.linspace(lo, hi, npts)
    ll = _binom_ll(k[None, :], n[None, :], _p_after(p0, grid)[:, None]).sum(1)
    w = np.exp(ll - ll.max()); w /= w.sum()
    mean = float((grid * w).sum())
    sd = float(np.sqrt((w * (grid - mean) ** 2).sum()))
    # s = -1 (allele lost) is a real bound, not a grid edge: only mass at a truncation counts as an edge problem
    edge = (0.0 if lo <= -0.9999 else float(w[0])) + float(w[-1])
    return dict(mean=mean, sd=sd, s_mle=float(s_hat), grid_lo=float(lo), grid_hi=float(hi), edge_mass=edge)


def _pergen_mle(p0, p, n, g) -> float:
    """ML per-generation s of logit p_i = logit p0 + g_i log(1+s) over pools i (binomial, k = round(p n))."""
    k = np.round(p * n)
    f = lambda r: -_binom_ll(k, n, expit(logit(p0) + g * r)).sum()
    r = minimize_scalar(f, bounds=(-12, 12), method="bounded", options=dict(xatol=1e-7)).x
    return float(np.expm1(r))


def final_s(p0: float, p: np.ndarray, n: np.ndarray, g: np.ndarray, nboot: int = NBOOT, seed: int = SEED) -> dict:
    """Per-generation s from p0 to each plot's final pool (one pool per plot, generation g); CI by resampling plots."""
    assert len(p) == len(n) == len(g) and len(p) > 0
    s = _pergen_mle(p0, p, n, g)
    rng = np.random.default_rng(seed)
    boot = np.empty(nboot)
    for b in range(nboot):
        ix = rng.integers(0, len(p), size=len(p))
        boot[b] = _pergen_mle(p0, p[ix], n[ix], g[ix])
    lo, hi = np.percentile(boot, [2.5, 97.5])
    return dict(s=s, lo=float(lo), hi=float(hi), nboot=nboot, seed=seed)
