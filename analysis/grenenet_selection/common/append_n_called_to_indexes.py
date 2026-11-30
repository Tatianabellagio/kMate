#!/usr/bin/env python
"""Append the panel-support column `n_called` to the record indexes.

`n_called` = how many of the 231 founders carry a called (non-`./.`) genotype at a
record. It is a property of the PANEL, not of any sample -- verified identical across
af_store samples -- and it is the only quality axis these matrices have: kMate projects
every record's AF from the per-chrom founder mixture, so the matrices are fully dense
(zero NaN) and a record supported by 53 founders is otherwise indistinguishable from
one supported by all 231. It also regenerates the per-sample Wald SE exactly:

    se = sqrt(af * (1 - af) / n_called)

Source: `af_store/nc_{snp,nonsnp}/<sample>.npy` (uint8, panel record order). Every
mapping below is POSITIONAL -- `{kind}_column_index.csv` is verified equal to
`af_store/index_{kind}.npz` row-for-row, and `records.csv.col` is by construction the
record's index into its class. Nothing here joins on (chrom,pos), which would hit the
multiallelic trap: 8.19% of positions carry >1 record (arch3v2; 8.14% on arch3).

The column is APPENDED last, so row order and existing column positions are unchanged
and code already reading these files keeps working. Idempotent: files that already have
`n_called` are skipped. Writes via .tmp + os.replace so an interrupted run cannot leave
a truncated index behind.

Panel-aware (lib.PANEL): store, gen_matrices{lib.VSUF} and class_matrices{lib.VSUF} from lib.
Environment: kmate.

Usage:
  PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
  $PY analysis/grenenet_selection/common/append_n_called_to_indexes.py
"""
from __future__ import annotations
import argparse, glob, os, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import lib

GEA = lib.GEA
SV_MIN_BP = 50


def load_nc(store: str):
    """Panel n_called per class, in panel record order. Sample-invariant."""
    out = {}
    for kind in ("snp", "nonsnp"):
        f = sorted(glob.glob(f"{store}/nc_{kind}/*.npy"))
        if not f:
            raise SystemExit(f"no {store}/nc_{kind}/*.npy")
        out[kind] = np.load(f[0]).astype(np.int16)
    return out


def write(df: pd.DataFrame, path: str):
    df.to_csv(path + ".tmp", index=False)
    os.replace(path + ".tmp", path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gendir", default=f"{GEA}/common/results/gen_matrices{lib.VSUF}")
    ap.add_argument("--store", default=lib.AF_STORE)
    ap.add_argument("--classdir",
                    default=f"{GEA}/r2_gea_nonsnp/phase1_replication/results/class_matrices{lib.VSUF}")
    args = ap.parse_args()
    for d, what in ((args.gendir, "--gendir"), (args.store, "--store"), (args.classdir, "--classdir")):
        lib.check_version_dir(d, what)                  # never mix panel versions (KMATE_PANEL)

    nc = load_nc(args.store)
    print(f"n_called: snp {len(nc['snp']):,}  nonsnp {len(nc['nonsnp']):,}  "
          f"range [{nc['nonsnp'].min()}, {nc['nonsnp'].max()}]")

    # verify the raw indexes are positionally the af_store indexes before trusting them
    for kind in ("snp", "nonsnp"):
        z = np.load(f"{args.store}/index_{kind}.npz")
        c = pd.read_csv(f"{args.gendir}/{kind}_column_index.csv")
        if not (np.array_equal(z["pos"], c.pos.values)
                and np.array_equal(z["alt_len"], c.alt_len.values)
                and np.array_equal(z["ref_len"], c.ref_len.values)):
            raise SystemExit(f"{kind}_column_index.csv is NOT aligned to index_{kind}.npz")

    nonsnp_ix = pd.read_csv(f"{args.gendir}/nonsnp_column_index.csv")
    is_sv = ((nonsnp_ix.alt_len - nonsnp_ix.ref_len).abs() > SV_MIN_BP).values
    # per-class n_called for the raw column indexes
    raw = {"snp": nc["snp"], "nonsnp": nc["nonsnp"],
           "smallindel": nc["nonsnp"][~is_sv], "sv": nc["nonsnp"][is_sv]}

    for kind, vals in raw.items():
        p = f"{args.gendir}/{kind}_column_index.csv"
        d = pd.read_csv(p)
        if "n_called" in d.columns:
            print(f"skip {os.path.basename(p)} (already has n_called)"); continue
        if len(d) != len(vals):
            raise SystemExit(f"{p}: {len(d)} rows vs {len(vals)} n_called")
        # coordinate cross-check on the derived (masked) classes
        if kind in ("smallindel", "sv"):
            sub = nonsnp_ix[is_sv if kind == "sv" else ~is_sv].reset_index(drop=True)
            if not np.array_equal(sub.pos.values, d.pos.values):
                raise SystemExit(f"{p}: mask order does not match the file")
        d["n_called"] = vals
        write(d, p)
        print(f"appended n_called -> {os.path.basename(p)} ({len(d):,} rows)")

    # class_matrices: records.csv `col` is the record's index into its source class
    src = {"snp": "snp", "sv": "nonsnp", "smallindel": "nonsnp", "nonsnp": "nonsnp"}
    for p in sorted(glob.glob(f"{args.classdir}/*.records.csv")):
        cls = os.path.basename(p).split("_gen")[0]
        if cls not in src:
            print(f"skip {os.path.basename(p)} (unknown class)"); continue
        d = pd.read_csv(p)
        if "n_called" in d.columns:
            print(f"skip {os.path.basename(p)} (already has n_called)"); continue
        d["n_called"] = nc[src[cls]][d["col"].to_numpy()]
        write(d, p)
        print(f"appended n_called -> {os.path.basename(p)} ({len(d):,} rows)")


if __name__ == "__main__":
    main()
