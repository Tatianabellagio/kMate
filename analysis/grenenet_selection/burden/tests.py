#!/usr/bin/env python
"""Permutation tests and leave-one-out for one fit of fit.R (results/fits/<fit>/).

Interactions (burden x garden temperature): permutation p from the refits with garden temperatures shuffled
(results/perm/<fit>/<seed>.csv), p = (1 + #|z_null| >= |z_obs|) / (1 + n). Shuffling the gardens' temperatures breaks every
temperature interaction at once, so each term is tested against the joint null of no temperature dependence.
Main effects: Freedman-Lane permutation on the founder-mean reduction of the model. Averaged over the 30 gardens, the mixed
model becomes a generalised least-squares regression of each founder's mean fitness on its predictors with covariance
  V = s2_kin K + s2_res / n_gardens I + sum over garden terms of (s2_term / n_gardens) x x'
(variance components of the fit). Its estimates are the mixed model's main effects exactly and its SEs match the model's
(both asserted). V is held at the full model's variance components throughout. For each main effect, the model without
it is fitted, its whitened residuals are permuted, and |t| is compared, 20,000 times. Leave-one-out (--loo): the same
reduction refitted 231 times, each without one founder, on the full-sample z-scores (comparable with the full fit).

Writes results/fits/<fit>/tests.csv (term, estimate, z, perm_p, n_perm, test) and with --loo, loo.csv.
Env: basic. Usage: python tests.py model1 [--loo] [--n 20000]
"""
import os, sys, glob
import numpy as np, pandas as pd
from scipy import linalg

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE))
import lib                                                                  # KMATE_PANEL picks the panel version
R = lib.BURDEN_RESULTS
KIN = f"{lib.BURDEN_RESULTS}/kinship.csv"                                   # founder_snps.py


def reduction(fit, table):
    """(D founders x predictors with ybar, V, fixed main-effect names) of a fit without subset or trim."""
    F = pd.read_csv(f"{R}/founders.csv", dtype={"founder": str})
    B = pd.read_csv(f"{R}/{table}.csv", dtype={"founder": str})
    Y = pd.read_csv(f"{R}/fitness.csv", dtype={"founder": str})
    D = F.merge(B, on="founder").set_index("founder")
    burdens = [c for c in B if c != "founder"]
    z = lambda v: (v - v.mean()) / v.std(ddof=1)
    for t in ["snp_cds"] + burdens: D[t] = z(D[t])
    D["origin_temp"] = D.origin_bio1 - D.origin_bio1.mean()
    D["ybar"] = Y.groupby("founder").y.mean().reindex(D.index)
    terms = ["snp_cds"] + burdens + ["long_read", "origin_temp"]
    K = pd.read_csv(KIN, index_col=0); K.index = K.index.astype(str); K.columns = K.columns.astype(str)
    vc = pd.read_csv(f"{R}/fits/{fit}/varcomp.csv"); n_g = Y.garden.nunique()
    V = float(vc[vc.grp == "kin"].vcov.iloc[0]) * K.loc[D.index, D.index].to_numpy() \
        + float(vc[vc.grp == "Residual"].vcov.iloc[0]) / n_g * np.eye(len(D))
    for _, r in vc[vc.grp.str.startswith("garden")].iterrows():
        x = np.ones(len(D)) if r.var1 == "(Intercept)" else D[r.var1].to_numpy(float)
        V = V + r.vcov / n_g * np.outer(x, x)
    return D, V, terms


def gls(D, V, terms):
    W = linalg.solve_triangular(np.linalg.cholesky(V), np.eye(len(D)), lower=True)
    X = W @ np.column_stack([np.ones(len(D))] + [D[t].to_numpy(float) for t in terms]); y = W @ D.ybar.to_numpy(float)
    XtXi = np.linalg.inv(X.T @ X); b = XtXi @ X.T @ y; dof = len(y) - X.shape[1]
    se = np.sqrt(np.diag(XtXi) * ((y - X @ b) @ (y - X @ b)) / dof)
    return X, y, XtXi, b, se, dof


def main(fit, n_perm, loo):
    table, subset, trim = (open(f"{R}/fits/{fit}/table.txt").read().split("\n") + ["", ""])[:3]
    assert not subset and not trim, "the founder-mean reduction is written for fits on all founders"
    C = pd.read_csv(f"{R}/fits/{fit}/coef.csv").set_index("term")
    D, V, terms = reduction(fit, table)
    X, y, XtXi, b, se, dof = gls(D, V, terms)
    est = pd.Series(b[1:], index=terms); sel = pd.Series(se[1:], index=terms)
    assert (est - C.estimate[terms]).abs().max() < 1e-6, "the reduction does not reproduce the fit's main effects"
    assert (sel / C.se[terms] - 1).abs().max() < 0.05, "the reduction's SEs differ from the fit's by more than 5%"
    rng = np.random.default_rng(0); rows = []
    for j, t in enumerate(terms, start=1):                                   # Freedman-Lane, main effects
        keep = [k for k in range(X.shape[1]) if k != j]
        fit0 = X[:, keep] @ np.linalg.lstsq(X[:, keep], y, rcond=None)[0]; e = y - fit0; t_obs = b[j] / se[j]; hits = 0
        for _ in range(n_perm):
            ys = fit0 + e[rng.permutation(e.size)]; bs = XtXi @ X.T @ ys; rs = ys - X @ bs
            hits += abs(bs[j] / np.sqrt(XtXi[j, j] * (rs @ rs) / dof)) >= abs(t_obs)
        rows.append(dict(term=t, estimate=b[j], z=t_obs, perm_p=(hits + 1) / (n_perm + 1), n_perm=n_perm, test="founder permutation"))
    # one name per interaction, "<term>:garden_temp" (permutations run before fit.R fixed the term order hold
    # "garden_temp:origin_temp")
    name = lambda t: t if not t.startswith("garden_temp:") else f"{t.split(':', 1)[1]}:garden_temp"
    P = [pd.read_csv(f).assign(term=lambda d: d.term.map(name)).set_index("term").z for f in glob.glob(f"{R}/perm/{fit}/*.csv")]
    if P:                                                                    # garden-temperature permutation, interactions
        P = pd.concat(P, axis=1)
        for t in [x for x in C.index if x.endswith(":garden_temp")]:
            nz = P.loc[t].dropna().abs()
            rows.append(dict(term=t, estimate=C.estimate[t], z=C.z[t], perm_p=(1 + (nz >= abs(C.z[t])).sum()) / (1 + len(nz)),
                             n_perm=len(nz), test="garden-temperature permutation"))
    T = pd.DataFrame(rows); T.to_csv(f"{R}/fits/{fit}/tests.csv", index=False); print(T.to_string(index=False))
    if loo:
        out = []
        for f in D.index:
            keep = D.index != f; Dk = D[keep].copy()
            Xk, yk, _, bk, sek, _ = gls(Dk, V[np.ix_(keep, keep)], terms)
            out.append(dict(founder=f, **{t: bk[j] for j, t in enumerate(terms, start=1)}))
        pd.DataFrame(out).to_csv(f"{R}/fits/{fit}/loo.csv", index=False); print(f"wrote loo.csv ({len(out)} refits)")


if __name__ == "__main__":
    a = sys.argv[1:]
    main(a[0], int(a[a.index("--n") + 1]) if "--n" in a else 20000, "--loo" in a)
