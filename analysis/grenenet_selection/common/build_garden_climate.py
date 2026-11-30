#!/usr/bin/env python
"""The project's one garden-climate table: 30 gardens x 22 axes -> results/garden_climate.csv.

Gardens = the 30 sites with GEA data (lib.POOL_MATRICES/pool_gen9_nonsnp.meta.csv; site 33 excluded, lib.EXCLUDED_SITES).
bio1-19 = the ERA5 values the GEA used (identical to lib.load_climate for these sites).
pc1-3   = axis_clusters.site_climate(): PCs of the 19 standardised bioclim variables over the 30 gardens. The GEA's own PCs
          were computed over the 346 pool rows (build_class_matrices.py), which weights gardens by pool count; the two differ
          by at most 0.02 / 0.06 / 0.04 z per garden after standardising both (0.036 / 0.071 / 0.050 per pool; r >= 0.9997
          on arch3v2, 30 gardens, 346 pools).

Every plot that colours by garden climate takes its colour range from this table (lib.climate_range), so one variable
has one scale across the project. Run: PY build_garden_climate.py  (seconds).
"""
import os, sys
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "genes", "convergence"))
import axis_clusters as ac

A = ac.site_climate()
A.index = sorted(pd.read_csv(ac.POOLMETA).site.astype(int).unique())     # site_climate() is site-sorted (groupby)
A.index.name = "site"
A.to_csv(f"{HERE}/results/garden_climate.csv")
print(f"wrote {HERE}/results/garden_climate.csv: {A.shape[0]} gardens x {A.shape[1]} axes")
