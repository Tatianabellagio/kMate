#!/usr/bin/env python
"""Main effects of the reported burden model without asymptotics: Freedman-Lane permutation and residual bootstrap.

On the founder-mean GLS reduction of the fit (exact: `_burden_founder_table.check` asserts it reproduces the R
coefficients), inputs from `_burden_founder_table.founder_table` -- the same tables the fit reads.
  Freedman-Lane: whiten by V^(-1/2); per term, fit the model without it, permute those residuals, refit the full
                 model, compare |t|. Valid under exchangeability after whitening, which is what the kinship model asserts.
  Bootstrap:     resample leverage-corrected whitened residuals of the full fit; percentile 95% CIs, and the ratio of
                 bootstrap SE to Wald SE.
(Recovered from the 2026-10-01 inline run and saved as a script; the inputs now come from one module.)
Env: basic. MT (default _minor) selects the fit. Writes final_models_pooled_all/{perm,boot}_main_effects{MT}.csv.
"""
import os, sys
import numpy as np, pandas as pd
from scipy import stats, linalg

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from _burden_founder_table import founder_table, founder_V, check, TERMS, SUF0

G = f"{HERE}/results/sv_adaptive"; PA = f"{G}/final_models_pooled_all"
MT = os.environ.get("MT", "_minor")
NP = NB = 20000


def main():
    D, K, n_g = founder_table(G, MT)
    V, gv = founder_V(G, D, K, n_g, MT)
    Li = linalg.solve_triangular(np.linalg.cholesky(V), np.eye(len(D)), lower=True)
    X = np.column_stack([np.ones(len(D))] + [D[c].to_numpy(float) for c in TERMS])
    Xw = Li @ X; yw = Li @ D.ybar.to_numpy(float)
    XtXi = np.linalg.inv(Xw.T @ Xw); bh = XtXi @ Xw.T @ yw; res = yw - Xw @ bh
    dof = len(D) - Xw.shape[1]; se = np.sqrt(np.diag(XtXi) * (res @ res / dof))
    print(f"reduction reproduces the R fit (max |diff| {check(G, D, bh, MT):.1e})", flush=True)
    ols = lambda A, b: np.linalg.lstsq(A, b, rcond=None)[0]

    rng = np.random.default_rng(0); rows = []
    for j, nm in enumerate(["(Intercept)"] + TERMS):
        if nm == "(Intercept)": continue
        keep = [k for k in range(Xw.shape[1]) if k != j]
        br = ols(Xw[:, keep], yw); fit0 = Xw[:, keep] @ br; er = yw - fit0
        t_obs = bh[j] / se[j]; cnt = 0
        for _ in range(NP):
            ys = fit0 + er[rng.permutation(er.size)]
            bs = XtXi @ Xw.T @ ys; rs = ys - Xw @ bs
            cnt += abs(bs[j] / np.sqrt(XtXi[j, j] * (rs @ rs / dof))) >= abs(t_obs)
        rows.append({"term": nm, "estimate": f"{bh[j]:+.5f}", "t": f"{t_obs:+.3f}",
                     "Wald p": f"{2 * stats.norm.sf(abs(t_obs)):.4g}", "PERMUTATION p": f"{(cnt + 1) / (NP + 1):.4g}"})
        print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(f"{PA}/perm_main_effects{MT}.csv", index=False)

    H = Xw @ XtXi @ Xw.T
    rs = res / np.sqrt(np.clip(1 - np.diag(H), 1e-9, None)); rs = rs - rs.mean()
    SC = pd.read_csv(f"{PA}/pooled_rate_scale_x_obio1cobio1cbio1c_all6{MT}.csv").set_index("context")
    PV = {f"sv_{c}": 100 / (SC.loc[c, "sd_rate"] * SC.loc[c, "med_called"]) for c in SC.index}
    rng = np.random.default_rng(1); fit = Xw @ bh
    BS = np.array([XtXi @ Xw.T @ (fit + rs[rng.integers(0, rs.size, rs.size)]) for _ in range(NB)])
    rows = []
    for j, nm in enumerate(["(Intercept)"] + TERMS):
        if nm == "(Intercept)": continue
        k = PV.get(nm, 1.0); lo, hi = np.percentile(BS[:, j], [2.5, 97.5])
        f = (lambda v: f"{v * k:+.3f}") if nm in PV else (lambda v: f"{v:+.4f}")
        rows.append({"term": nm, "estimate": f(bh[j]), "Wald 95% CI": f"[{f(bh[j] - 1.96 * se[j])}, {f(bh[j] + 1.96 * se[j])}]",
                     "BOOTSTRAP 95% CI": f"[{f(lo)}, {f(hi)}]", "boot SE / Wald SE": f"{BS[:, j].std(ddof=1) / se[j]:.3f}"})
    out = pd.DataFrame(rows); print(out.to_string(index=False))
    out.to_csv(f"{PA}/boot_main_effects{MT}.csv", index=False)
    print(f"[wrote] {PA}/perm_main_effects{MT}.csv, boot_main_effects{MT}.csv  (sv_* in % per carried event)")


if __name__ == "__main__":
    main()
