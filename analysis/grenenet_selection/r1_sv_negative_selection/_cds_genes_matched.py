#!/usr/bin/env python
"""Length-matched nulls for `sv_cds_genes.ipynb`, precomputed so the notebook only reads tables and plots.

For each gene property, the expectation is its mean over random background genes drawn with the same CDS-length
distribution as the hit set (20 CDS-length quantile bins, 20,000 draws, one generator seeded 1 and used in the
order below); p is two-sided empirical. Gene table and sets: `_cds_genes_common.py`.

Writes results/sv_adaptive/:
  cds_matched_expression.csv        section 1: mean log2(CPM + 1) over the 556 non-MU 1001T samples, hit genes vs length-matched
  cds_matched_families.csv          section 3: share of hit genes per gene-family class, per SV set
  cds_matched_annotation_depth.csv  section 4: share with any plant-slim term and slim terms per gene, per SV set
  cds_matched_evolution.csv         section 6: diversity and TE-likeness measures, per SV set
  cds_matched_evolution_classes.csv section 6: TE-like / fast-evolving / both / neither, per SV set

Env: basic. Compute node (~8 min). Re-run after `_sv_cds_genes.py` or `_cds_gene_evolution.py`.
"""
import os, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(HERE))
import lib
from _cds_genes_common import FAMS, SETS, SETS3, load_genes, load_evolution, evo_measures, evo_classes

G = lib.SV_ADAPTIVE                      # the panel version's SV layer (KMATE_PANEL; arch3: results/sv_adaptive)
NDRAW, SEED = 20000, 1


def main():
    GN = load_genes(G)
    BINS = {b: np.flatnonzero(GN.lbin.to_numpy() == b) for b in np.unique(GN.lbin)}
    rng = np.random.default_rng(SEED)

    def matched(mask, values, nd=NDRAW):
        # length-matched expectation of the mean of `values` over the genes in `mask`
        hit = np.flatnonzero(mask); need = pd.Series(GN.lbin.to_numpy()[hit]).value_counts()
        v = np.asarray(values, float); obs = np.nanmean(v[hit]); null = np.empty(nd)
        for k in range(nd):
            pick = np.concatenate([rng.choice(BINS[b], n, replace=True) for b, n in need.items()]); null[k] = np.nanmean(v[pick])
        p = min(1, 2 * min((null >= obs).mean(), (null <= obs).mean()) + 1 / nd)
        return obs, null.mean(), p

    # section 1
    o, e, p = matched(GN.hit.to_numpy() & GN.mean_log2.notna().to_numpy(), GN.mean_log2)
    pd.DataFrame([dict(set="any coding SV", measure="mean log2 expression (556 non-MU samples)", obs=o, exp=e, diff=o - e, p=p)]
                 ).to_csv(f"{G}/cds_matched_expression.csv", index=False)
    print("section 1 done", flush=True)

    # section 3
    rows = []
    for lab, col in SETS:
        for f in FAMS:
            o, e, p = matched(GN[col].to_numpy(), (GN.family == f).astype(float))
            rows.append(dict(set=lab, family=f, n=int((GN[col] & (GN.family == f)).sum()), obs=100 * o, exp=100 * e,
                             ratio=o / e if e else np.nan, p=p))
    pd.DataFrame(rows).to_csv(f"{G}/cds_matched_families.csv", index=False)
    print("section 3 done", flush=True)

    # section 4
    GN["n_slim"] = GN.slim_bp.fillna("").map(lambda s: len([t for t in s.split(";") if t]))
    rows = []
    for lab, col in SETS:
        o, e, p = matched(GN[col].to_numpy(), (GN.n_slim > 0).astype(float)); o2, e2, p2 = matched(GN[col].to_numpy(), GN.n_slim.astype(float))
        rows.append(dict(set=lab, pct_with_slim=100 * o, expected=100 * e, p=p, slim_terms_per_gene=o2, expected_terms=e2, p_terms=p2))
    pd.DataFrame(rows).to_csv(f"{G}/cds_matched_annotation_depth.csv", index=False)
    print("section 4 done", flush=True)

    # section 6
    EV, GE, q90 = load_evolution(G, GN)
    rows = []
    for lab, col in SETS3:
        for mlab, v in evo_measures(GE):
            o, e, p = matched(GE[col].to_numpy(), v); rows.append(dict(set=lab, measure=mlab, obs=o, exp=e, ratio=o / e, p=p))
    pd.DataFrame(rows).to_csv(f"{G}/cds_matched_evolution.csv", index=False)
    rows = []
    for lab, col in SETS3:
        for clab, m in evo_classes(GE):
            o, e, p = matched(GE[col].to_numpy(), m.astype(float).where(GE.pnps.notna() | GE.te_like)); rows.append(dict(set=lab, cls=clab, obs=o, exp=e, p=p))
    pd.DataFrame(rows).to_csv(f"{G}/cds_matched_evolution_classes.csv", index=False)
    print(f"section 6 done; wrote {G}/cds_matched_*.csv", flush=True)


if __name__ == "__main__":
    main()
