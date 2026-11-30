"""The founder-level inputs of the reported burden model (POOL_SET=all6), built from the SAME tables the R fit reads.

One source, used by every analysis that works on the founder-mean reduction of the model (the influence /
jackknife / delete-d diagnostics of `sv_burden_model.ipynb` and the main-effect permutation and bootstrap,
`_sv_burden_main_perm.py`):
  sv_<ctx>   z( carried / called ) per context, insertions + deletions, from founder_burden_event{MT}.csv
             (mode="count": z( carried ), as `_sv_burden_pooled_models.R` with BURDEN_MODE=count; fits tagged _count)
             (MT = "_minor": each event's minor allele counted, `_sv_burden_build.py COUNT=minor`)
  snp_CDS    z( SNP coding rate ) from the same table -- what `_sv_burden_pooled_models.R` fits when CRTAG=_minor
             (mode="count": z( carried minor coding SNPs ), the R default for count fits since 2026-10-16)
             (for MT = "" it is long.csv's snp_CDS, the same quantity counted on non-Col-0 alleles)
  cactus     assembly route (onestage_all/long.csv);  obio1c  founder origin bio1, centred
  ybar       founder mean of y over the gardens (onestage_all/long.csv)
and the variance of a founder mean, V = s2_kin K + (s2_fid + s2_res / n_gardens) I, from the fit's own variance
components. `check()` refits the reduction and asserts it reproduces the R fit's main effects.
"""
import os
import numpy as np, pandas as pd

CTX = ["CDS", "UTR", "intron", "TE", "promoter", "intergenic"]
TERMS = ["snp_CDS"] + [f"sv_{c}" for c in CTX] + ["cactus", "obio1c"]
SUF0 = "_x_obio1cobio1cbio1c_re0obio1cgarden_all6_refid_intall"
suf0 = lambda mode: SUF0.replace("_intall", "_count_intall") if mode == "count" else SUF0


def founder_table(G, MT="_minor", mode="rate"):
    """G = results/sv_adaptive. Returns (D, K, n_gardens): D indexed by founder with TERMS, ybar, is_cactus,
    carried_CDS; K the kinship matrix in D's founder order."""
    L = pd.read_csv(f"{G}/onestage_all/long.csv", dtype={"founder": str})
    K = pd.read_csv(f"{G}/onestage_all/kinship.csv", index_col=0)
    K.index = K.index.astype(str); K.columns = K.columns.astype(str)
    B = pd.read_csv(f"{G}/founder_burden_event{MT}.csv", dtype={"founder": str})
    zz = lambda v: (v - v.mean()) / v.std(ddof=1)
    P = pd.DataFrame({"founder": B.founder})
    for c in CTX:
        car = B[f"ins_all_{c}_all"] + B[f"del_all_{c}_all"]
        P[f"sv_{c}"] = zz(car if mode == "count" else car / (B[f"called_ins_all_{c}_all"] + B[f"called_del_all_{c}_all"])).to_numpy()
    P["obio1c"] = (B.bio1 - B.bio1.mean()).to_numpy()
    L1 = L.drop_duplicates("founder").set_index("founder")
    # snp_CDS always on the scale of the SV burdens (count with count, rate with rate; rule 2026-10-16), as the R fit
    if MT or mode == "count":
        P["snp_CDS"] = zz(B.snp_all_CDS_all if mode == "count" else B.snp_all_CDS_all / B.called_snp_all_CDS_all).to_numpy()
    else:
        P["snp_CDS"] = L1.snp_CDS.reindex(P.founder).to_numpy()   # long.csv's snp_CDS: z(non-Col-0 rate), the rate fits' term
    P["cactus"] = L1.cactus.reindex(P.founder).to_numpy()
    P["is_cactus"] = B.is_cactus.to_numpy()
    P["carried_CDS"] = (B.ins_all_CDS_all + B.del_all_CDS_all).to_numpy()
    D = P.merge(L.groupby("founder").y.mean().rename("ybar").reset_index(), on="founder").set_index("founder")
    assert D[TERMS + ["ybar"]].notna().all().all(), "missing founder inputs"
    return D, K.loc[D.index, D.index], L.garden.nunique()


def founder_V(G, D, K, n_g, MT="_minor", mode="rate"):
    """Variance of a founder mean from the fitted model's variance components."""
    vc = pd.read_csv(f"{G}/final_models_pooled_all/varcomp_M2p_reml{suf0(mode)}{MT}.csv")
    gv = lambda g: float(vc[vc.grp == g].vcov.iloc[0]) if (vc.grp == g).any() else 0.0
    return gv("kin") * K.to_numpy() + (gv("fid") + gv("Residual") / n_g) * np.eye(len(D)), gv


def check(G, D, b, MT="_minor", tol=1e-6, mode="rate"):
    """Assert that the reduction's coefficients b (intercept + TERMS) equal the R fit's main effects."""
    LMM = pd.read_csv(f"{G}/final_models_pooled_all/coef_M2p_reml{suf0(mode)}{MT}.csv").set_index("term")
    d = max(abs(b[i] - LMM.loc[nm, "estimate"]) for i, nm in enumerate(["(Intercept)"] + TERMS) if nm in LMM.index)
    assert d < tol, f"founder-mean reduction differs from the R fit by {d:.2e}: the inputs are not the fit's"
    return d
