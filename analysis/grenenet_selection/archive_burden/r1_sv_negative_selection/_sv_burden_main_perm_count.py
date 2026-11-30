#!/usr/bin/env python
"""Main effects of the COUNT burden models (all6, cargo10, cargo12t, gte15) without asymptotics: Freedman-Lane
permutation p-values and residual-bootstrap 95% CIs.

Generalises `_sv_burden_main_perm.py` (rate fit, six-location model only) to any POOL_SET fitted with BURDEN_MODE=count,
CRTAG=_minor. Same method: on the founder-mean GLS reduction of the fit (burdens z-scored carried counts, covariates
snp_CDS count (z of carried minor coding SNPs: always the SV burdens' scale, as the R fit since 2026-10-16), cactus,
obio1c; V = s2_kin K + (s2_fid + s2_res / n_gardens) I + sum over garden slopes of
(s2_slope / n_gardens) x x^T, from the fit's variance components),
  Freedman-Lane: per term fit the model without it, permute the whitened residuals, refit, compare |t|;
  bootstrap:     resample the leverage-corrected whitened residuals of the full fit, refit; percentile 95% CIs and the
                 ratio of bootstrap SE to Wald SE.
Both condition on V (the fitted variance components), as the rate version does. The reduction is asserted to
reproduce the R fit's main effects before anything is resampled.
Usage (env basic): python _sv_burden_main_perm_count.py <all6|cargo10|cargo12t|gte15|gte18> [n_resamples]
Writes <final_models dir>/perm_main_effects_<pool>_count_minor.csv  (term, estimate per SD, t, Wald p, PERMUTATION p,
n_perm) and boot_main_effects_<pool>_count_minor.csv (term, estimate and SEs per SD, Wald and BOOTSTRAP 95% CIs per SD,
boot SE / Wald SE, n_boot).
"""
import os, sys
import numpy as np, pandas as pd
from scipy import stats, linalg

HERE = os.path.dirname(os.path.abspath(__file__))
G = f"{HERE}/results/sv_adaptive"
POOLS = {  # pool -> (final-models dir, burden table)
    "all6": ("final_models_pooled_all", "founder_burden_event_minor.csv"),
    "cargo10": ("final_models_cargo", "founder_burden_event_cargo_minor.csv"),
    "cargo12t": ("final_models_cargo", "founder_burden_event_cargo12t_minor.csv"),
    "gte15": ("final_models_cargo", "founder_burden_event_gte15_minor.csv"),
    "gte18": ("final_models_cargo", "founder_burden_event_gte18_minor.csv"),
    "cargo12h_loc6": ("final_models_cargo", "founder_burden_event_cargo12h_loc6_minor.csv"),   # exploratory, 2026-10-16
    "cargo11a_loc6": ("final_models_cargo", "founder_burden_event_cargo11a_loc6_minor.csv"),
}
SUF = "_x_obio1cobio1cbio1c_re0obio1cgarden_{pool}_refid_count_intall_minor"
SNP_SCALE = "count"   # the SNP burden always on the scale of the SV burdens, and these are count fits (rule 2026-10-16)


def main(pool, NP):
    fm, burden = POOLS[pool]; PA = f"{G}/{fm}"; suf = SUF.format(pool=pool)
    coef = pd.read_csv(f"{PA}/coef_M2p_reml{suf}.csv").set_index("term")
    sv = [t for t in coef.index if t.startswith("sv_") and ":" not in t]
    TERMS = ["snp_CDS"] + sv + ["cactus", "obio1c"]
    L = pd.read_csv(f"{G}/onestage_all/long.csv", dtype={"founder": str})
    K = pd.read_csv(f"{G}/onestage_all/kinship.csv", index_col=0); K.index = K.index.astype(str); K.columns = K.columns.astype(str)
    B = pd.read_csv(f"{G}/{burden}", dtype={"founder": str})
    zz = lambda v: (v - v.mean()) / v.std(ddof=1)
    P = pd.DataFrame({"founder": B.founder})
    for t in sv:
        c = t[3:]; P[t] = zz(B[f"ins_all_{c}_all"] + B[f"del_all_{c}_all"]).to_numpy()
    B0 = B if "snp_all_CDS_all" in B else pd.read_csv(f"{G}/founder_burden_event_minor.csv", dtype={"founder": str}).set_index("founder").loc[B.founder].reset_index()
    snp = B0.snp_all_CDS_all if SNP_SCALE == "count" else B0.snp_all_CDS_all / B0.called_snp_all_CDS_all
    P["snp_CDS"] = zz(snp).to_numpy()   # cargo tables carry no SNP columns: as the R fit, from the base table
    P["obio1c"] = (B.bio1 - B.bio1.mean()).to_numpy()
    L1 = L.drop_duplicates("founder").set_index("founder"); P["cactus"] = L1.cactus.reindex(P.founder).to_numpy()
    D = P.merge(L.groupby("founder").y.mean().rename("ybar").reset_index(), on="founder").set_index("founder")
    assert D[TERMS + ["ybar"]].notna().all().all(), "missing founder inputs"
    K = K.loc[D.index, D.index]; n_g = L.garden.nunique()
    vc = pd.read_csv(f"{PA}/varcomp_M2p_reml{suf}.csv")
    gv = lambda g: float(vc[vc.grp == g].vcov.iloc[0]) if (vc.grp == g).any() else 0.0
    V = gv("kin") * K.to_numpy() + (gv("fid") + gv("Residual") / n_g) * np.eye(len(D))
    # the random garden terms survive the average over gardens as rank-1 terms: a founder mean carries the MEAN of the 31
    # garden slopes (variance s2 / n_g) times its own value of that predictor (and the mean garden intercept, times 1).
    # They lie in the column space of X, so the GLS estimates are unchanged (Zyskind), but the SEs and the resampling
    # distributions are not: without them every term with a garden slope was too precise (obio1c SE 0.011 vs 0.020 in
    # the LMM). Added 2026-10-14; the SEs now match the LMM's (checked below).
    for _, r in vc[vc.grp.str.startswith("garden")].iterrows():
        x = np.ones(len(D)) if r.var1 == "(Intercept)" else D[r.var1].to_numpy(float)
        V = V + (r.vcov / n_g) * np.outer(x, x)
    Li = linalg.solve_triangular(np.linalg.cholesky(V), np.eye(len(D)), lower=True)
    X = np.column_stack([np.ones(len(D))] + [D[c].to_numpy(float) for c in TERMS])
    Xw = Li @ X; yw = Li @ D.ybar.to_numpy(float)
    XtXi = np.linalg.inv(Xw.T @ Xw); bh = XtXi @ Xw.T @ yw; res = yw - Xw @ bh
    dof = len(D) - Xw.shape[1]; se = np.sqrt(np.diag(XtXi) * (res @ res / dof))
    diff = max(abs(bh[i] - coef.loc[nm, "estimate"]) for i, nm in enumerate(["(Intercept)"] + TERMS) if nm in coef.index)
    print(f"{pool}: {len(D)} founders, {len(sv)} burden terms; reduction vs R fit max |diff| {diff:.1e}", flush=True)
    assert diff < 1e-6, f"reduction does not reproduce the R fit ({diff:.2e}); not permuting"
    sed = max(abs(se[i] / coef.loc[nm, "se"] - 1) for i, nm in enumerate(["(Intercept)"] + TERMS) if nm in coef.index)
    print(f"  SEs vs R fit: max relative difference {sed:.3f}", flush=True)
    assert sed < 0.05, f"reduction SEs differ from the R fit by {sed:.1%}; the covariance is missing a term"

    ols = lambda A, b: np.linalg.lstsq(A, b, rcond=None)[0]
    rng = np.random.default_rng(0); rows = []
    for j, nm in enumerate(["(Intercept)"] + TERMS):
        if nm == "(Intercept)": continue
        keep = [k for k in range(Xw.shape[1]) if k != j]
        fit0 = Xw[:, keep] @ ols(Xw[:, keep], yw); er = yw - fit0
        t_obs = bh[j] / se[j]; cnt = 0
        for _ in range(NP):
            ys = fit0 + er[rng.permutation(er.size)]
            bs = XtXi @ Xw.T @ ys; rs = ys - Xw @ bs
            cnt += abs(bs[j] / np.sqrt(XtXi[j, j] * (rs @ rs / dof))) >= abs(t_obs)
        rows.append({"term": nm, "estimate": round(float(bh[j]), 5), "t": round(float(t_obs), 3),
                     "Wald p": float(f"{2 * stats.norm.sf(abs(t_obs)):.4g}"), "PERMUTATION p": float(f"{(cnt + 1) / (NP + 1):.4g}"),
                     "n_perm": NP})
        print(rows[-1], flush=True)
    out = f"{PA}/perm_main_effects_{pool}_count_minor.csv"
    pd.DataFrame(rows).to_csv(out, index=False); print(f"[wrote] {out}")

    H = Xw @ XtXi @ Xw.T
    rl = res / np.sqrt(np.clip(1 - np.diag(H), 1e-9, None)); rl = rl - rl.mean()
    rng = np.random.default_rng(1); fit = Xw @ bh
    BS = np.array([XtXi @ Xw.T @ (fit + rl[rng.integers(0, rl.size, rl.size)]) for _ in range(NP)])
    rows = []
    for j, nm in enumerate(["(Intercept)"] + TERMS):
        if nm == "(Intercept)": continue
        lo, hi = np.percentile(BS[:, j], [2.5, 97.5]); bse = BS[:, j].std(ddof=1)
        rows.append({"term": nm, "estimate": round(float(bh[j]), 5), "se_wald": round(float(se[j]), 5),
                     "se_boot": round(float(bse), 5), "wald_lo": round(float(bh[j] - 1.96 * se[j]), 5),
                     "wald_hi": round(float(bh[j] + 1.96 * se[j]), 5), "boot_lo": round(float(lo), 5),
                     "boot_hi": round(float(hi), 5), "boot SE / Wald SE": round(float(bse / se[j]), 3), "n_boot": NP})
    out = f"{PA}/boot_main_effects_{pool}_count_minor.csv"
    B_ = pd.DataFrame(rows); print(B_.to_string(index=False)); B_.to_csv(out, index=False); print(f"[wrote] {out}")


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 20000)
