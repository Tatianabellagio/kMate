#!/usr/bin/env python
"""Is a gene drought-responsive across published Arabidopsis drought RNA-seq? -- the VanBuren-lab compendium (kiaf653).

The AtGenExpress stress heatmap is one experiment, 2 replicates, no test. This uses the drought compendium assembled
for the VanBuren lab's cross-species drought study (data/vanburen2024, from the lab Drive folder "VanBuren2024"):
1,301 Arabidopsis RNA-seq runs quantified as TPM, labelled Control / Drought_stress, with BioProject, tissue and
ecotype (Arabidopsis_drought_labels.txt).

Per gene:
  study units  BioProject x tissue x ecotype class (Col-0 / not Col-0), so a drought effect is only ever estimated
               within one experiment, one tissue, one genetic background; units with 2 or more control and 2 or more
               drought samples are used
  per unit     d = mean log2(TPM + 1) drought - control; se^2 = var_d / n_d + var_c / n_c (floored, so a
               near-constant gene cannot claim infinite precision)
  pooled       DerSimonian-Laird random-effects meta-analysis: pooled log2 fold change, its 95% CI, z, p; tau^2 is the
               between-study variance (drought experiments differ in severity, duration, tissue)
  genome-wide  BH q over genes expressed in the compendium (mean TPM 1 or more), and the gene's percentile of z
  consistency  units where the gene is up / down at p < 0.05 within the unit (Welch t)

Writes results/drought_meta.csv (all genes) and results/drought_units.csv.gz (gene x unit effects, for the forest
panel). env: basic. Compute node, ~10 min, 32 GB.
"""
import os, sys
import numpy as np, pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))
import lib                                                       # noqa: E402

D = f"{lib.PROJ}/data/vanburen2024"
RES = f"{HERE}/results"
SE_FLOOR = 0.05


def main():
    L = pd.read_csv(f"{D}/Arabidopsis_drought_labels.txt")
    L = L[L.Treatment.isin(["Control", "Drought_stress"])].copy()
    L["unit"] = L.BioProject + "|" + L.Tissue.fillna("NA") + "|" + L.Ecotype.fillna("NA")
    X = pd.read_csv(f"{D}/Arabidopsis_TPM_8-14-23.tsv", sep="\t", index_col=0)
    X.index = X.index.astype(str).str.upper().str.replace(r"\..*$", "", regex=True)
    X = X.groupby(level=0).sum()                                  # transcripts -> gene, if the table has isoforms
    L = L[L.Run.isin(X.columns)]
    Y = np.log2(X[L.Run].to_numpy(float) + 1.0)
    print(f"{X.shape[0]:,} genes x {len(L):,} labelled runs", flush=True)

    units, ds, ses, ps, info = [], [], [], [], []
    for u, g in L.groupby("unit"):
        c = g.Treatment.eq("Control").to_numpy(); idx = np.flatnonzero(L.Run.isin(g.Run).to_numpy())
        yc, yd = Y[:, idx[c]], Y[:, idx[~c]]
        if yc.shape[1] < 2 or yd.shape[1] < 2: continue
        d = yd.mean(1) - yc.mean(1)
        se = np.sqrt(yd.var(1, ddof=1) / yd.shape[1] + yc.var(1, ddof=1) / yc.shape[1])
        se = np.maximum(se, SE_FLOOR)
        t = stats.ttest_ind(yd, yc, axis=1, equal_var=False)
        units.append(u); ds.append(d); ses.append(se); ps.append(np.nan_to_num(t.pvalue, nan=1.0))
        info.append(dict(unit=u, bioproject=g.BioProject.iloc[0], tissue=g.Tissue.iloc[0], ecotype=g.Ecotype.iloc[0],
                         n_control=int(c.sum()), n_drought=int((~c).sum())))
    Dm, Sm, Pm = np.array(ds).T, np.array(ses).T, np.array(ps).T        # genes x units
    print(f"{len(units)} study units", flush=True)

    w = 1 / Sm ** 2
    fe = (w * Dm).sum(1) / w.sum(1)
    Q = (w * (Dm - fe[:, None]) ** 2).sum(1); k = Dm.shape[1]
    C = w.sum(1) - (w ** 2).sum(1) / w.sum(1)
    tau2 = np.maximum(0, (Q - (k - 1)) / C)
    ws = 1 / (Sm ** 2 + tau2[:, None])
    mu = (ws * Dm).sum(1) / ws.sum(1); se_mu = np.sqrt(1 / ws.sum(1))
    z = mu / se_mu; p = 2 * stats.norm.sf(np.abs(z))
    # clustered: units of one BioProject (several tissues / ecotype classes, shared controls and conditions) are not
    # independent, so they are first combined within project (inverse variance), then DerSimonian-Laird across projects
    proj = np.array([i["bioproject"] for i in info]); P = sorted(set(proj))
    Dp = np.column_stack([((1 / Sm[:, proj == b] ** 2) * Dm[:, proj == b]).sum(1) / (1 / Sm[:, proj == b] ** 2).sum(1) for b in P])
    Sp = np.column_stack([np.sqrt(1 / (1 / Sm[:, proj == b] ** 2).sum(1)) for b in P])
    wp = 1 / Sp ** 2; fep = (wp * Dp).sum(1) / wp.sum(1); kp = Dp.shape[1]
    Qp = (wp * (Dp - fep[:, None]) ** 2).sum(1); Cp = wp.sum(1) - (wp ** 2).sum(1) / wp.sum(1)
    tau2p = np.maximum(0, (Qp - (kp - 1)) / Cp); wsp = 1 / (Sp ** 2 + tau2p[:, None])
    mup = (wsp * Dp).sum(1) / wsp.sum(1); sep = np.sqrt(1 / wsp.sum(1)); pp = 2 * stats.norm.sf(np.abs(mup / sep))
    print(f"{kp} BioProjects", flush=True)
    expressed = X.mean(1).to_numpy() >= 1.0
    q = np.full(len(p), np.nan)
    from statsmodels.stats.multitest import multipletests
    q[expressed] = multipletests(p[expressed], method="fdr_bh")[1]
    pct = pd.Series(z).rank(pct=True).to_numpy()
    q_bp = np.full(len(pp), np.nan); q_bp[expressed] = multipletests(pp[expressed], method="fdr_bh")[1]
    M = pd.DataFrame(dict(gene=X.index, mean_tpm=X.mean(1).to_numpy(), expressed=expressed, k_units=k, lfc=mu,
                          lo=mu - 1.96 * se_mu, hi=mu + 1.96 * se_mu, z=z, p=p, q=q, tau2=tau2, z_percentile=pct,
                          n_up=((Pm < 0.05) & (Dm > 0)).sum(1), n_down=((Pm < 0.05) & (Dm < 0)).sum(1),
                          k_bp=kp, lfc_bp=mup, lo_bp=mup - 1.96 * sep, hi_bp=mup + 1.96 * sep, p_bp=pp, q_bp=q_bp))
    M.to_csv(f"{RES}/drought_meta.csv", index=False)
    U = pd.DataFrame(info)
    long = pd.DataFrame(dict(gene=np.repeat(X.index, k), unit=np.tile(units, len(X)), d=Dm.ravel(), se=Sm.ravel(), p=Pm.ravel()))
    long.merge(U, on="unit").to_csv(f"{RES}/drought_units.csv.gz", index=False)
    print(f"wrote drought_meta.csv ({int((q < 0.05).sum()):,} expressed genes at q < 0.05 over units, "
          f"{int((q_bp < 0.05).sum()):,} over BioProjects) and drought_units.csv.gz")


if __name__ == "__main__":
    main()
