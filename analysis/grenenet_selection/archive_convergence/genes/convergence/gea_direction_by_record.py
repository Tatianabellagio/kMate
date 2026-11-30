#!/usr/bin/env python
"""Warm or cold, by region: the direction table behind notebooks/gea_hit_landscape.ipynb §7.

For every tested non-SNP UNIT (gea_hit_landscape.csv.gz; since the 2026-09-30 re-run one row
is one truvari event for SVs and one record for short indels) this takes the GEA's own signed
result -- the z column of the production table results/multiaxis/tile_cr50, written by the same
fit that produced p -- on the nine temperature axes, picks the axis where the unit is MOST
significant, and records the sign there: z > 0 = the ALT allele (for a deletion, the deletion)
rose more in warmer gardens. One sign per unit, so a hit on several correlated temperature axes
is counted once. `temp_hit` = a GEA hit on at least one temperature axis.

Joined on the integer `unit` id, never on coordinates (14.1% of non-SNP records share a
(chrom, pos, ref_len, alt_len) key). Replaces the old lfmm_signed/ record-level route.

Temperature axes: bio1, bio5, bio6, bio8, bio9, bio10, bio11, pc1 (-> +bio1), pc3 (-> +bio10).
Writes results/gea_direction_by_record.csv.gz. env: kmate. Compute node.
"""
import os, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gea_direction as GD                                       # noqa: E402

OUT = f"{HERE}/results"
GEA = os.path.abspath(os.path.join(HERE, "..", ".."))
LFMM = f"{GEA}/r2_gea_nonsnp/phase1_replication/results/multiaxis/tile_cr50"
K4 = ["chrom", "pos", "ref_len", "alt_len"]


def main():
    U = pd.read_csv(f"{OUT}/gea_hit_landscape.csv.gz")
    assert U.unit.is_unique, "gea_hit_landscape is not one row per unit"
    U = U[U.kind.isin(["deletion", "insertion"])].copy()
    best_p = pd.Series(np.inf, index=U.index); best_z = pd.Series(np.nan, index=U.index)
    best_ax = pd.Series("", index=U.index)
    for ax in GD.TEMP:
        S = pd.read_csv(f"{LFMM}/lfmm_nonsnp_gen9_{ax}.csv", usecols=["unit", "pval", "z"])
        m = U[["unit"]].reset_index().merge(S, on="unit", how="left").set_index("index")
        assert len(m) == len(U), "the unit join is not 1:1"
        better = m.pval < best_p
        best_p[better], best_z[better], best_ax[better] = m.pval[better], m.z[better], ax
        print(f"  {ax}", flush=True)
    U["temp_axis"], U["temp_p"], U["temp_z"] = best_ax, best_p, best_z
    U["warm"] = U.temp_z > 0
    U["temp_hit"] = U.hit_axes.fillna("").str.split(",").map(lambda s: any(a in GD.TEMP for a in s))
    cols = ["unit"] + K4 + ["cls", "kind", "size", "MAF", "block", "tier_1kb", "hit", "temp_hit", "temp_axis",
                 "temp_p", "temp_z", "warm"]
    U[cols].to_csv(f"{OUT}/gea_direction_by_record.csv.gz", index=False)
    print(f"{len(U):,} units; {int(U.temp_hit.sum())} hits on a temperature axis; "
          f"warm share among them {U[U.temp_hit].warm.mean():.3f}, among all tested {U.warm.mean():.3f}")


if __name__ == "__main__":
    main()
