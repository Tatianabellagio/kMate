#!/usr/bin/env python
"""Carve the SV-only raw per-sample AF matrices out of the non-SNP gen matrices.

`build_gen_matrices.py` emits snp / nonsnp / smallindel, where nonsnp = indel + SV
combined and smallindel = the non-SNP records with |alt_len - ref_len| <= SV_MIN_BP.
There is no clean sv-only file, so anyone wanting raw (unfiltered) SV frequencies has
to redo the length carve themselves. This script writes that missing complement:

    sv = non-SNP records with |alt_len - ref_len| > SV_MIN_BP

It is a pure column subset of `gen{g}_nonsnp_af.npy` -- no EM, no af_store re-read --
so the values are bit-identical to the nonsnp matrix they come from, and the split is
exactly the one `build_class_matrices.py` uses (SV_MIN_BP = 50).

Panel-aware (lib.PANEL): the default directory is lib's gen_matrices{lib.VSUF}; rows are
whatever build_gen_matrices.py wrote (site 33 already dropped there by lib.pool_table).

Outputs (--dir, in and out, default lib.GEA/common/results/gen_matrices{lib.VSUF}):
  gen{g}_sv_af.npy      float16 [n_samples_g x n_sv]  (NaN = missing)
  sv_column_index.csv   col,chrom,pos,ref_len,alt_len   (row-aligned to the columns;
                        `col` is 0..N-1 here, NOT the original non-SNP column index --
                        `orig_col` keeps that so you can map back into nonsnp)

Idempotent: skips a generation whose output already exists with the right shape.

Usage:
  PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
  $PY analysis/grenenet_selection/common/build_gen_matrix_sv.py
Environment: kmate.
"""
from __future__ import annotations
import argparse, os, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import lib

SV_MIN_BP = 50
DEFAULT_DIR = f"{lib.GEA}/common/results/gen_matrices{lib.VSUF}"
# nonsnp rows are read in blocks so a 4 GB nonsnp matrix never lands in RAM whole
ROW_CHUNK = 64


def sv_mask(gdir: str):
    """Boolean selector over the non-SNP columns: True for SVs."""
    ix = pd.read_csv(os.path.join(gdir, "nonsnp_column_index.csv"))
    if not (ix["col"].values == np.arange(len(ix))).all():
        raise SystemExit("nonsnp_column_index.csv is not in column order; refusing to subset")
    return ix, ((ix["alt_len"] - ix["ref_len"]).abs() > SV_MIN_BP).values


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=DEFAULT_DIR, help="gen_matrices directory (in and out)")
    ap.add_argument("--gens", type=int, nargs="+", default=[1, 2, 3])
    args = ap.parse_args()
    lib.check_version_dir(args.dir, "--dir")             # never mix panel versions (KMATE_PANEL)

    ix, mask = sv_mask(args.dir)
    cols = np.flatnonzero(mask)
    print(f"SV records: {cols.size} of {mask.size} non-SNP (|dlen| > {SV_MIN_BP} bp)")

    out_ix = os.path.join(args.dir, "sv_column_index.csv")
    if not os.path.exists(out_ix):
        sub = ix.loc[mask, ["col", "chrom", "pos", "ref_len", "alt_len"]].reset_index(drop=True)
        sub = sub.rename(columns={"col": "orig_col"})
        sub.insert(0, "col", np.arange(len(sub)))
        sub.to_csv(out_ix, index=False)
        print(f"wrote {out_ix} ({len(sub)} rows)")
    else:
        print(f"skip {out_ix} (exists)")

    for g in args.gens:
        src = os.path.join(args.dir, f"gen{g}_nonsnp_af.npy")
        dst = os.path.join(args.dir, f"gen{g}_sv_af.npy")
        a = np.load(src, mmap_mode="r")
        if os.path.exists(dst):
            b = np.load(dst, mmap_mode="r")
            if b.shape == (a.shape[0], cols.size):
                print(f"skip gen{g} (exists, shape {b.shape})")
                continue
            print(f"gen{g}: existing output has wrong shape {b.shape}; rebuilding")
        # plain sequential reads of ROW_CHUNK rows (memmap page faults on shared scratch stalled
        # for >30 min per generation); the SV output itself (~0.4 GB) is built in RAM
        assert not a.dtype.hasobject and a.flags.c_contiguous
        n_rows, n_cols, off = a.shape[0], a.shape[1], a.offset
        out = np.empty((n_rows, cols.size), dtype=a.dtype)
        with open(src, "rb") as fh:
            for i in range(0, n_rows, ROW_CHUNK):
                k = min(ROW_CHUNK, n_rows - i)
                fh.seek(off + i * n_cols * a.itemsize)
                blk = np.fromfile(fh, dtype=a.dtype, count=k * n_cols).reshape(k, n_cols)
                out[i:i + k] = blk[:, cols]
        np.save(dst + ".tmp.npy", out); del out
        os.replace(dst + ".tmp.npy", dst)
        print(f"wrote {dst} ({a.shape[0]} x {cols.size}, {a.dtype})")


if __name__ == "__main__":
    main()
