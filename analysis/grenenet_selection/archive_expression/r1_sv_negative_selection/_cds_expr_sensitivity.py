#!/usr/bin/env python
"""Sensitivity of the CDS-genes expression results (sv_cds_genes.ipynb sections 1-2) to how 1001T is processed.

Variants (`_export_1001t_cpm.R` options; outputs of `_cds_sv_carrier_expression.py` + `_cds_sv_expression_lmm.py`):
  production             batch MU dropped, batch offsets removed, log2(x + 1)      results/sv_adaptive/
  pseudo1_batch_MU       MU kept (the previous production)                         results/sv_adaptive/expr_sensitivity/<name>/
  pseudo1_nobatch_noMU   no batch correction
  pseudo0.1 / pseudo0.5  log2(x + 0.1), log2(x + 0.5)
"Gene on where it matches Col-0": mean >= log2(2^c - 1 + pseudo), i.e. the same expression level c (in log2(x + 1)
units) whatever the pseudocount; c = 0.5, 1 (the notebook's), 2.
Section 1: median log2 expression (founders without the minor allele) of genes with a TE-content coding SV, with only
non-TE coding SVs, and without a coding SV. Env: basic. Writes results/sv_adaptive/expr_sensitivity/summary.csv.
"""
import os
import numpy as np, pandas as pd
from scipy import stats

SA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results", "sv_adaptive")
VAR = [("production (noMU, batch, +1)", SA, 1.0), ("MU kept", f"{SA}/expr_sensitivity/pseudo1_batch_MU", 1.0),
       ("no batch correction", f"{SA}/expr_sensitivity/pseudo1_nobatch_noMU", 1.0),
       ("pseudocount 0.5", f"{SA}/expr_sensitivity/pseudo0.5_batch_noMU", 0.5),
       ("pseudocount 0.1", f"{SA}/expr_sensitivity/pseudo0.1_batch_noMU", 0.1)]


def pairs(d):
    P = pd.read_csv(f"{d}/cds_sv_carrier_expression_pairs.csv").dropna(subset=["diff_pa"])
    P = P[(P[["n_pres_expr", "n_abs_expr"]].min(axis=1) >= 1) & (P[["n_pres_expr", "n_abs_expr"]].max(axis=1) >= 5)]
    L = pd.read_csv(f"{d}/cds_sv_expression_lmm.csv"); P = P.merge(L[["key", "gene", "beta"]], on=["key", "gene"])
    ins = P.kind == "ins"
    P["ref"] = np.where(ins, P.mean_abs, P.mean_pres); P["d"] = np.where(ins, P.beta, -P.beta)
    P["cls"] = np.where(ins & (P.content == "TE"), "TE insertion", np.where(ins, "non-TE insertion",
                        np.where(P.content == "TE", "TE deletion", "non-TE deletion")))
    return P


def main():
    rows = []
    for name, d, ps in VAR:
        if not os.path.exists(f"{d}/cds_sv_expression_lmm.csv"):
            print("missing", name); continue
        P = pairs(d)
        G = pd.read_csv(f"{d}/cds_sv_gene_expression_noncarriers.csv")
        s1 = dict(variant=name, analysis="section 1 median",
                  TE=G[G.n_TE > 0].mean_noncarrier_founders.median(),
                  nonTE=G[G.hit & (G.n_TE == 0)].mean_noncarrier_founders.median(),
                  none=G[~G.hit].mean_noncarrier_founders.median(), n_genes_TE=int(G[G.n_TE > 0].mean_noncarrier_founders.notna().sum()))
        rows.append(s1)
        for c in (0.5, 1.0, 2.0):
            thr = np.log2(2 ** c - 1 + ps)
            for cl in ("TE insertion", "non-TE insertion", "non-TE deletion"):
                x = P[(P.cls == cl) & (P.ref >= thr)].d
                rows.append(dict(variant=name, analysis=f"pairs, gene on >= {c}", cls=cl, pairs=len(x), mean=x.mean(), median=x.median(),
                                 pct_lower=100 * (x < -0.1).mean(), p=stats.ttest_1samp(x, 0).pvalue if len(x) > 2 else np.nan))
    R = pd.DataFrame(rows); R.to_csv(f"{SA}/expr_sensitivity/summary.csv", index=False)
    pd.set_option("display.width", 200)
    print(R[R.analysis == "section 1 median"][["variant", "TE", "nonTE", "none", "n_genes_TE"]].round(2).to_string(index=False), "\n")
    T = R[R.analysis != "section 1 median"]
    for cl in ("TE insertion", "non-TE insertion", "non-TE deletion"):
        print(f"== {cl} (kinship-adjusted difference, carriers minus non-carriers, log2)")
        t = T[T.cls == cl].assign(cell=lambda z: z.apply(lambda r: f"{r['mean']:+.2f} (n={r.pairs}, p={r.p:.0e})", axis=1))
        print(t.pivot(index="variant", columns="analysis", values="cell").reindex([v for v, _, _ in VAR]).to_string(), "\n")


if __name__ == "__main__":
    main()
