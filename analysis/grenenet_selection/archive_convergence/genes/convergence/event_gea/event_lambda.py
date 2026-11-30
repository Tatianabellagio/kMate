#!/usr/bin/env python
"""Genomic inflation (lambda) of the EVENT-level GEA scans, per climate axis.

`run_lfmm_signed.R` (the event arm) writes p, B and z but, unlike `run_lfmm_nogif.R` (the record arm,
`_gif.txt`), not lfmm's own GIF. This recomputes lambda from the written RAW p-values the way
r2_gea_nonsnp/METHODS_lfmm.md verified it (median chi2(1 df) / 0.4549, within ~0.4% of lfmm's `$gif`).
lambda is recorded, never applied (project rule: raw p, no GIF correction).

usage: python event_lambda.py [unit_dir]      (default: cr50/)   -> <unit_dir>/lambda_by_axis.csv
env: kmate. Compute node.
"""
import os, sys
import numpy as np, pandas as pd
from scipy.stats import chi2

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(HERE, "cr50")
AXES = [f"bio{i}" for i in range(1, 20)] + ["pc1", "pc2", "pc3"]
rows = []
for cls in ("sv", "nonsnp"):
    for ax in AXES:
        p = pd.read_csv(f"{D}/lfmm_event_{cls}_gen9_{ax}.csv.gz", usecols=["pval"]).pval.to_numpy()
        lam = float(np.median(chi2.isf(np.clip(p, 1e-300, 1), 1)) / chi2.ppf(0.5, 1))
        rows.append(dict(scan=cls, axis=ax, n_units=len(p), lam=lam))
R = pd.DataFrame(rows)
R.to_csv(f"{D}/lambda_by_axis.csv", index=False)
print(R.pivot(index="axis", columns="scan", values="lam").reindex(AXES).round(3).to_string())
print(f"\nwrote {D}/lambda_by_axis.csv")
