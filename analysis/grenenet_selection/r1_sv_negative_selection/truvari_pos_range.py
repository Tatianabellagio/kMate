#!/usr/bin/env python
"""POS spread of the SV alleles inside one pangenome bubble, per type (insertion / deletion): how often Truvari's
refdist (500 bp) can bind. One row per (bubble, type) group with two or more alleles.

Inputs: the panel version's SV records and bubbles, read by `truvari_sweep.load_chrom` (lib, KMATE_PANEL).
Output: lib.SV_ADAPTIVE/truvari_bubble_pos_range.csv (chrom, type, n_alleles, pos_range_bp).
Env: kmate, compute node. Driver: _submit_truvari_sweep.sh.
"""
import os, sys
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(HERE))
import lib
import truvari_sweep as ts

lib.check_version_dir(ts.OUT, "SV layer dir")
rows = []
for ch in lib.CHROMS:
    cols, bub, R, ncar, groups = ts.load_chrom(ch)
    for g in groups:
        for ins in (True, False):
            m = [x for x in g if (R[cols[x]][2] - R[cols[x]][1] > 0) == ins]
            if len(m) > 1:
                p = [R[cols[x]][0] for x in m]
                rows.append((ch, "ins" if ins else "del", len(m), max(p) - min(p)))
    print(ch, flush=True)
pd.DataFrame(rows, columns=["chrom", "type", "n_alleles", "pos_range_bp"]).to_csv(
    f"{ts.OUT}/truvari_bubble_pos_range.csv", index=False)
print(f"[wrote] {ts.OUT}/truvari_bubble_pos_range.csv")
