#!/usr/bin/env python
"""Audit (2026-10-15): how often does an SV event's pool frequency -- the sum of its member alleles' kMate frequencies --
exceed 1 before `_sv_garden_af.py` caps it? Passing SV events, seed-mix p0, the last-generation pools and generations 1-3.
Also: events where one founder carries two member alleles (nested records). Env: basic; run via sbatch."""
import os, sys
import numpy as np, pandas as pd, scipy.sparse as sp
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(H)); import lib
R = f"{H}/results/sv_adaptive"; PM = f"{lib.GEA}/common/results/pool_matrices"
D = pd.read_csv(f"{R}/sv_event_catalog.csv", usecols=["passes", "context"]); EU = np.load(f"{R}/nonsnp_event_units.npz")
svu = np.where(np.abs(EU["dlen"]) > 50)[0]; pr = np.where(D.passes)[0]; units = svu[pr]
ip, ix = EU["indptr"], EU["indices"]; mem = [ix[ip[u]:ip[u + 1]] for u in units]
need = np.unique(np.concatenate(mem)); col = {r: j for j, r in enumerate(need)}
M = sp.csr_matrix((np.ones(sum(map(len, mem))), np.concatenate([[col[r] for r in m] for m in mem]),
                   np.r_[0, np.cumsum([len(m) for m in mem])]), shape=(len(mem), need.size))
ctx = D.context.to_numpy()[pr]; multi = np.array([len(m) > 1 for m in mem])
print(f"passing SV events {len(mem):,}, with more than one member allele {multi.sum():,}", flush=True)
p0 = np.load(f"{lib.AF_STORE}/p0_nonsnp.npy")[need]; s0 = M @ np.nan_to_num(p0)
print(f"seed mix p0: events summing above 1: {(s0 > 1 + 1e-9).sum()}, max {s0.max():.4f}", flush=True)
for g in ("9", "1", "2", "3"):
    A = np.load(f"{PM}/pool_gen{g}_nonsnp_af.npy", mmap_mode="r"); X = np.empty((A.shape[0], need.size))
    for i in range(A.shape[0]): X[i] = A[i][need]                    # row by row: each pool row is contiguous on disk
    bad = np.isnan(X); S = (M @ np.where(bad, 0, X).T).T; S[(M @ bad.T.astype(float)).T > 0] = np.nan
    fin = np.isfinite(S); over = S > 1 + 1e-9; evo = (over & fin).any(0)
    print(f"gen {g}: {S.shape[0]} pools; pool x event values above 1: {over.sum():,} of {fin.sum():,} "
          f"({100 * over.sum() / fin.sum():.4f}%); events ever above 1: {evo.sum()} (CDS {(evo & (ctx == 'CDS')).sum()}, "
          f"single-member {(evo & ~multi).sum()}); max {np.nanmax(S):.4f}; 99.99th pct of above-1 values "
          f"{np.nanpercentile(S[over], 99.99) if over.any() else float('nan'):.4f}", flush=True)
