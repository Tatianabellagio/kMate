#!/usr/bin/env python
"""v2 layer, corrected -- does carrying the unit change its target gene's expression? (carrier vs non-carrier, 1001 Transcriptomes)

Replaces layer_expression.py, whose two halves were measured on different scales: the target gene on RAW CPM (no batch correction)
and the lineage-control genes on TG.genes$d_log2_batch, which is NA wherever a gene is <= 1 CPM and so drops exactly the founders
where a gene is off. Its p_emp therefore compared unlike things (22% of its passing units had a fold of 0.84-1.19).

Here everything is read from ONE matrix, data/eqtl/TG_genes_log2cpm1_batch.tsv.gz (`r1_sv_negative_selection/_export_1001t_cpm.R`):
log2(length-normalised CPM + 1), batch MU dropped, per-gene batch offsets removed, every sample kept (off = 0, never NA); samples
averaged per accession -> 107 founders with expression.

Per (unit, target gene), carriers = founders carrying ANY member allele of the unit, non-carriers = founders called at the unit that do
not carry it (v2/units.py, as layer_expression.py):
  gene level       mean log2 in each group, diff = carriers - non-carriers, fold = 2^diff; share of founders with the gene off (< 1 log2);
                   Mann-Whitney p_gene on the log2 values
  kinship          expression = mu + beta * carrier + g + e, g ~ N(0, s_g^2 K) (K = founder kinship of the burden model; REML, as
                   _cds_sv_expression_lmm.py); beta, p_lmm
  lineage control  the SAME carrier split tested (Mann-Whitney) on N_CTL random genes expressed in the founders (median >= 1 log2), from
                   the same matrix; p_emp = (#control p <= p_gene + 1) / (N_CTL + 1)
Output: results/candidate_list_v2_events_cr50/v2_layer_expression_cpm.csv (layer_expression.py's file is left as it was).
env: kmate. Compute node.
"""
import os, sys
import numpy as np, pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__)); CONV = os.path.dirname(HERE)
GS = os.path.abspath(os.path.join(CONV, "..", ".."))
sys.path.insert(0, HERE); sys.path.insert(0, GS); sys.path.insert(0, f"{GS}/r1_sv_negative_selection")
import lib                                                      # noqa: E402
import units as UN                                              # noqa: E402
from _cds_sv_expression_lmm import reml_gls                     # noqa: E402

V2 = os.environ.get("V2_DIR", os.path.join(CONV, "results", "candidate_list_v2_events_cr50"))   # V2_DIR: run on another pool (e.g. hidden variants)
EQ = f"{lib.PROJ}/data/eqtl"
KIN = f"{GS}/r1_sv_negative_selection/results/sv_adaptive/onestage_all/kinship.csv"
MIN_N, N_CTL, OFF = 3, 1000, 1.0


def main():
    F = pd.read_csv(f"{V2}/v2_functional_units.csv")[["unit", "target_gene", "vclass", "ftier"]].drop_duplicates()
    S = pd.read_csv(f"{EQ}/TG_genes_log2_samples.csv"); S["accession"] = S.accession.astype(int).astype(str)
    X = pd.read_csv(f"{EQ}/TG_genes_log2cpm1_batch.tsv.gz", sep="\t", index_col=0)
    X = X.T.groupby(S.set_index("sample").accession.reindex(X.columns).values).mean().T     # genes x accessions
    founders, car, cal = UN.carrier_matrix(F.unit.values)
    K = pd.read_csv(KIN, index_col=0); K.index = K.index.astype(str); K.columns = K.columns.astype(str)
    FX = [f for f in founders if f in X.columns and f in K.index]
    fi = np.array([founders.index(f) for f in FX])
    X = X[FX]; K = K.loc[FX, FX].to_numpy(float); K = (K + K.T) / 2
    car, cal = car[fi], cal[fi]
    print(f"expression: {X.shape[0]:,} genes x {len(FX)} founders (NA cells {int(X.isna().sum().sum())}); "
          f"{len(F):,} (unit, target gene) pairs", flush=True)
    rng = np.random.default_rng(1)
    expressed = X.index[X.median(axis=1) >= OFF].to_numpy()
    C = X.loc[rng.choice(expressed, N_CTL, replace=False)].to_numpy(float)
    rows = []
    for j, r in enumerate(F.itertuples()):
        c, n = car[:, j], cal[:, j] & ~car[:, j]
        out = dict(unit=r.unit, gene=r.target_gene, n_carriers_panel=int(car[:, j].sum()), n_called_noncarrier_panel=int(n.sum()))
        if r.target_gene not in X.index:
            out["status"] = "gene not in 1001T"; rows.append(out); continue
        y = X.loc[r.target_gene].to_numpy(float); yc, yn = y[c], y[n]
        out.update(n_car_expr=len(yc), n_ref_expr=len(yn))
        if len(yc) < MIN_N or len(yn) < MIN_N:
            out["status"] = f"too few founders with expression ({len(yc)} carriers, {len(yn)} non-carriers)"; rows.append(out); continue
        d = yc.mean() - yn.mean()
        out.update(mean_car=yc.mean(), mean_ref=yn.mean(), med_car=np.median(yc), med_ref=np.median(yn), diff=d, fold=2 ** d,
                   frac_car_silent=float((yc < OFF).mean()), frac_ref_silent=float((yn < OFF).mean()))
        if np.ptp(y[c | n]) == 0:
            out.update(p_gene=1.0, p_emp=1.0, status="tested"); rows.append(out); continue
        out["p_gene"] = stats.mannwhitneyu(yc, yn).pvalue
        pc = stats.mannwhitneyu(C[:, c], C[:, n], axis=1).pvalue; pc = pc[np.isfinite(pc)]
        out["ctl_frac_p05"] = float((pc < 0.05).mean())
        out["p_emp"] = float((np.sum(pc <= out["p_gene"]) + 1) / (len(pc) + 1))
        ok = c | n; lam, U = np.linalg.eigh(K[np.ix_(ok, ok)])
        b, se, dl, df = reml_gls(y[ok], c[ok].astype(float), np.clip(lam, 0, None), U)
        out.update(beta_lmm=b, se_lmm=se, p_lmm=2 * stats.t.sf(abs(b / se), df), status="tested")
        rows.append(out)
        if (j + 1) % 300 == 0:
            print(f"  {j + 1:,}/{len(F):,}", flush=True)
    D = pd.DataFrame(rows)
    D.to_csv(f"{V2}/v2_layer_expression_cpm.csv", index=False)
    print(D.status.str.replace(r" \(.*", "", regex=True).value_counts().to_string())
    t = D[D.status == "tested"]
    print(f"\ntested {len(t):,} | p_gene <= 0.05 {(t.p_gene <= 0.05).mean():.1%} | p_emp <= 0.05 {(t.p_emp <= 0.05).mean():.1%} "
          f"| p_lmm <= 0.05 {(t.p_lmm <= 0.05).mean():.1%} | control genes at p < 0.05, median {t.ctl_frac_p05.median():.3f}")
    s = t[t.p_emp <= 0.05]
    print(f"passing p_emp <= 0.05: {len(s)}; of those |log2 fold| < 0.25: {(np.abs(s['diff']) < 0.25).mean():.1%}")
    print(f"wrote {V2}/v2_layer_expression_cpm.csv")


if __name__ == "__main__":
    main()
