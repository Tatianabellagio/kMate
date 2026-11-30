#!/usr/bin/env python
"""Sensitivity and run time of the Truvari event collapse (`_build_event_map.py`) over a parameter grid.

Re-runs the same collapse code (`_build_event_map.truvari_events`) on one chromosome under a grid of parameters and
records, per setting: events (insertions, deletions), largest event, members per event, share of single-member events
and wall time. The default setting (pctseq = pctsize = 0.95, refdist 500 bp, keep = first) must reproduce the panel
version's arch3_event_map.npz exactly: asserted before anything is written.

Grid (one factor at a time around the default, plus a pctseq x pctsize grid):
  pctseq x pctsize in {0.99, 0.95, 0.9, 0.8, 0.7, 0.5}^2, refdist 500, keep first
  refdist in {50, 100, 500, 2000, 10000} at 0.95 / 0.95, keep first
  keep = common at 0.95 / 0.95 / 500

Inputs (panel version from lib, KMATE_PANEL): lib.SV_ADAPTIVE/arch3_bubble_map.npz (SV records and their bubbles) and
arch3_event_map.npz (the default collapse), lib.panel_vcf(chrom) (SV sequences), lib.var_pa_prefix(chrom).var_pa.npz
(carriers per record, for keep = common).
Output: lib.SV_ADAPTIVE/truvari_sweep_{chrom}.csv (one row per setting; `seconds` is wall time, so it differs run to run).
Env: kmate, compute node.  Usage: python truvari_sweep.py --chrom Chr4  (driver: _submit_truvari_sweep.sh)
"""
import os, sys, time, argparse
import numpy as np
import pandas as pd
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(HERE))
import lib
import _build_event_map as em

OUT = lib.SV_ADAPTIVE
GRID = (0.99, 0.95, 0.9, 0.8, 0.7, 0.5)
REFDISTS = (50, 100, 500, 2000, 10000)


def load_chrom(ch):
    """SV records of one chromosome: record indices, bubble ids, {record: (pos, ref_len, alt_len, seq)}, carriers per
    record, and the records grouped by bubble."""
    BM = np.load(f"{OUT}/arch3_bubble_map.npz")
    cols, bub = BM[f"{ch}_rec"], BM[f"{ch}_bubble"]
    R = em.sv_records(ch, set(cols.tolist()))
    vp = sp.load_npz(f"{lib.var_pa_prefix(ch)}.var_pa.npz").tocsc()
    ncar = np.asarray((vp[:, cols] > 0).sum(0)).ravel()
    order = np.argsort(bub, kind="stable")
    groups = np.split(order, np.flatnonzero(np.diff(bub[order])) + 1)
    return cols, bub, R, ncar, groups


def collapse(cols, R, ncar, groups, pctseq, pctsize, refdist, keep):
    """Event label per SV record under one setting (same numbering as _build_event_map.py) and summary numbers."""
    em.PCTSEQ, em.PCTSIZE, em.REFDIST, em.KEEP = pctseq, pctsize, refdist, keep
    ev = np.full(cols.size, -1, np.int64); nxt = 0; t0 = time.time()
    for grp in groups:
        for is_ins in (True, False):
            g = [x for x in grp if (R[cols[x]][2] - R[cols[x]][1] > 0) == is_ins]
            if not g:
                continue
            labs = em.truvari_events(g, R, cols, ncar)
            rc = {r: nxt + k for k, r in enumerate(sorted(set(labs)))}
            for a in range(len(g)):
                ev[g[a]] = rc[labs[a]]
            nxt += len(rc)
    secs = time.time() - t0
    isin = np.array([R[c][2] > R[c][1] for c in cols])
    size = np.bincount(ev)
    return dict(n_events=int(nxt), n_ins=int(np.unique(ev[isin]).size), n_del=int(np.unique(ev[~isin]).size),
                max_members=int(size.max()), frac_events_singleton=float((size == 1).mean()),
                mean_members=float(size.mean()), seconds=secs), ev


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True, choices=lib.CHROMS)
    ch = ap.parse_args().chrom
    lib.check_version_dir(OUT, "SV layer dir")
    cols, bub, R, ncar, groups = load_chrom(ch)
    n_bub = np.unique(bub).size
    print(f"[{lib.PANEL} {ch}] {cols.size:,} SV records, {n_bub:,} bubbles, largest bubble "
          f"{max(len(g) for g in groups):,} records", flush=True)
    settings = ([("default", 0.95, 0.95, 500, "first")]
                + [("grid", s, z, 500, "first") for s in GRID for z in GRID]
                + [("refdist", 0.95, 0.95, d, "first") for d in REFDISTS]
                + [("keep", 0.95, 0.95, 500, "common")])
    rows = []
    for tag, s, z, d, k in settings:
        r, ev = collapse(cols, R, ncar, groups, s, z, d, k)
        if tag == "default":
            EM = np.load(f"{OUT}/arch3_event_map.npz")
            assert np.array_equal(EM[f"{ch}_rec"], cols), "event map and bubble map list different SV records"
            assert np.array_equal(ev, EM[f"{ch}_bubble"]), "default setting does not reproduce arch3_event_map.npz"
            print("  default setting reproduces arch3_event_map.npz exactly", flush=True)
        r.update(chrom=ch, factor=tag, pctseq=s, pctsize=z, refdist=d, keep=k,
                 n_records=int(cols.size), n_bubbles=int(n_bub))
        rows.append(r)
        print(f"  {tag:8s} seq={s} size={z} ref={d} keep={k}: {r['n_events']:,} events ({r['seconds']:.1f}s)", flush=True)
    pd.DataFrame(rows).to_csv(f"{OUT}/truvari_sweep_{ch}.csv", index=False)
    print(f"[wrote] {OUT}/truvari_sweep_{ch}.csv")


if __name__ == "__main__":
    main()
