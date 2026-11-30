#!/usr/bin/env python
"""kMate pool frequencies for TE-class SV events of ANY carrier count (singletons included).

`_sv_garden_af.py` keeps only events with >= 2 minor-allele carriers and called in >= 90% of founders, so the 30,366
private (single-carrier) events -- most young TE copies, ONSEN among them -- have no pool frequency in
`sv_event_catalog_p_poolaf.npy`. This re-reads the same kMate pool matrix (gen 9, 352 pools) for every TE-class event
called in >= 50% of founders, built exactly as there: event frequency in a pool = sum of its member alleles' frequencies
capped at 1, NaN if any member is NaN; p0 = mean of the seed-mix runs.

Writes results/sv_adaptive/onsen_private_pool_af.npz:
  cat_row   catalog row of each event          p0     [events] founding frequency
  af        [pools x events] gen-9 pool freq    pool_site, pool_bio1  [pools]   (site id, garden bio1)
Env: kmate. Compute node (~10 min: one sequential pass over the 2.9 GB non-SNP pool matrix).
"""
import os, sys, importlib.util
import numpy as np, pandas as pd, scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import lib
_s = importlib.util.spec_from_file_location("gardenaf", os.path.join(HERE, "_sv_garden_af.py"))
ga = importlib.util.module_from_spec(_s); _s.loader.exec_module(ga)

OUT = f"{lib.GEA}/r1_sv_negative_selection/results/sv_adaptive"
PM, ST = ga.PM, ga.ST
CALL_MIN = 0.5


def main():
    D = pd.read_csv(f"{OUT}/sv_event_catalog.csv")
    GC = pd.read_csv(f"{OUT}/sv_event_gcargo.csv", usecols=["key", "cls"]).set_index("key").cls
    EU = np.load(f"{OUT}/nonsnp_event_units.npz")
    svu = np.where(np.abs(EU["dlen"]) > ga.SV_BP)[0]
    assert svu.size == len(D) and np.array_equal(EU["n"][svu], D.n_carriers.to_numpy())
    keep = np.where((D.key.map(GC).to_numpy() == "TE") & (D.n_called.to_numpy() >= CALL_MIN * ga.N))[0]
    print(f"TE-class events called in >= {CALL_MIN:.0%} of founders: {keep.size:,} of {len(D):,}", flush=True)
    units = svu[keep]; indptr, indices = EU["indptr"], EU["indices"]
    mem = [indices[indptr[u]:indptr[u + 1]] for u in units]; need = np.unique(np.concatenate(mem))
    col = {r: j for j, r in enumerate(need)}
    M = sp.csr_matrix((np.ones(sum(len(m) for m in mem)), np.concatenate([[col[r] for r in m] for m in mem]),
                       np.r_[0, np.cumsum([len(m) for m in mem])]), shape=(len(mem), need.size))
    meta = pd.read_csv(f"{PM}/pool_gen9_nonsnp.meta.csv")
    X = ga.pick_cols(f"{PM}/pool_gen9_nonsnp_af.npy", need).astype(np.float64)
    bad = np.isnan(X); Xz = np.where(bad, 0.0, X)
    ev = np.minimum(np.asarray(M @ Xz.T), 1.0).T
    ev[np.asarray(M @ bad.T.astype(np.float64)).T > 0] = np.nan
    p0 = np.minimum(M @ np.load(f"{ST}/p0_nonsnp.npy").astype(np.float64)[need], 1.0)
    np.savez_compressed(f"{OUT}/onsen_private_pool_af.npz", cat_row=keep, p0=p0.astype(np.float32), af=ev.astype(np.float32),
                        pool_site=meta.site.to_numpy(), pool_bio1=meta.bio1.to_numpy())
    print(f"[wrote] onsen_private_pool_af.npz: {keep.size:,} events x {len(meta)} pools; NaN share {np.isnan(ev).mean():.3f}", flush=True)


if __name__ == "__main__":
    main()
