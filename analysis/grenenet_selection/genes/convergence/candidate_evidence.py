#!/usr/bin/env python
"""Garden-level gradient and founder-support helpers for one candidate variant (library).

  site_means(M, p0, cols, site)   sites x cols: per-garden mean change from the founding p0
                                  (gardens, not pools, so pool pseudo-replication is gone)
  corr_axes(G, A)                 signed r of every column of G (sites x vars) with every
                                  climate axis of A (sites x axes)
  founder_support(vf, ch, pos, rl, al)
                                  founder carriers / called, same-size split records merged
                                  (one SV event is often several same-size records; counting
                                  only the first undercounts -- the CRY2 bug)

Used by audit_candidate.py. Until 2026-10-18 this file also scored the frozen first list's
reviewed candidates (main() over screen_visual_review*.csv -> candidate_evidence.csv, read by
evidence_matrix.py); that scorer belongs to the frozen list (archive_convergence/).

env: kmate.
"""
from __future__ import annotations
import numpy as np, pandas as pd


def site_means(M, p0, cols, site):
    X = np.asarray(M[:, cols], dtype=np.float32) - p0[cols][None, :]
    S = pd.DataFrame(X); S["site"] = site
    return S.groupby("site").mean()                    # sites x cols


def corr_axes(G, A):
    """|r| of every column of G (sites x vars) with every axis of A (sites x axes)."""
    A = A.reindex(G.index)
    Gv = G.values - np.nanmean(G.values, 0)
    out = {}
    for ax in A.columns:
        c = A[ax].values; ok = np.isfinite(c)
        cc = c[ok] - c[ok].mean()
        Z = Gv[ok]
        out[ax] = (np.nansum(Z * cc[:, None], 0)
                   / np.sqrt(np.nansum(Z ** 2, 0) * np.sum(cc ** 2)))
    return pd.DataFrame(out, index=G.columns)          # vars x axes (signed r)


def founder_support(vf, ch, pos, rl, al):
    """Carriers / called with same-size split records merged."""
    size = al - rl
    tol = max(10, int(abs(size) * 0.05)) if abs(size) > 50 else 0
    car, called = set(), set()
    for r in vf.fetch(ch, pos - 1, pos):
        if r.pos != pos:
            continue
        for a in r.alts or ():
            s = len(a) - len(r.ref)
            if np.sign(s) != np.sign(size) or abs(s - size) > tol:
                continue
            for smp in vf.header.samples:
                g = r.samples[smp].get("GT", (None,))[0]
                if g is not None:
                    called.add(smp)
                if g == 1:
                    car.add(smp)
    return len(car), len(called)
