#!/usr/bin/env python
"""Founder-carrier spectrum of SV ALLELES (panel records) vs SV EVENTS (Truvari collapse, 0.95 / 0.95 / 500 bp).

Per chromosome: an allele's carrier count = founders (of 231) carrying that record (var_pa column); an event's carrier
count = founders carrying ANY member allele (union rule, as `_build_event_units.py` and `_sv_event_catalog.py`). An
event's type is its members' type (the collapse is within type).

Inputs (panel version from lib, KMATE_PANEL): lib.SV_ADAPTIVE/arch3_event_map.npz (SV records and their event),
lib.var_pa_prefix(chrom).{var_pa,meta}.npz.
Output: lib.SV_ADAPTIVE/sv_sfs_alleles_vs_events.csv, one row per unit: unit (alleles | truvari_default), chrom,
type (ins | del), carriers, members (1 for an allele).
Asserts that every allele and event has a carrier, and that every event's carrier count and type equal n_carriers and
kind of the event catalogue (sv_event_catalog.csv, key `{chrom}|{first member record}`).
Env: kmate, compute node. Driver: _submit_truvari_sweep.sh.
"""
import os, sys
import numpy as np, pandas as pd, scipy.sparse as sp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import lib

OUT = lib.SV_ADAPTIVE
lib.check_version_dir(OUT, "SV layer dir")
EM = np.load(f"{OUT}/arch3_event_map.npz")
CAT = pd.read_csv(f"{OUT}/sv_event_catalog.csv", usecols=["key", "kind", "n_carriers"]).set_index("key")
rows = []
for ch in lib.CHROMS:
    cols, ev = EM[f"{ch}_rec"], EM[f"{ch}_bubble"]
    vp = sp.load_npz(f"{lib.var_pa_prefix(ch)}.var_pa.npz").tocsc()
    X = (vp[:, cols] > 0).astype(np.int8).tocsc()                 # founders x SV records
    meta = np.load(f"{lib.var_pa_prefix(ch)}.meta.npz", allow_pickle=True)
    isin = (meta["alt_len"].astype(np.int64) > meta["ref_len"].astype(np.int64))[cols]
    ac = np.asarray(X.sum(0)).ravel()
    assert (ac > 0).all(), f"{ch}: an SV record without carriers"
    for t, m in (("ins", isin), ("del", ~isin)):
        rows += [("alleles", ch, t, int(a), 1) for a in ac[m]]
    n_ev = ev.max() + 1
    M = sp.csr_matrix((np.ones(ev.size, np.int32), (np.arange(ev.size), ev)), shape=(ev.size, n_ev))
    carriers = np.asarray(((X @ M) > 0).sum(0)).ravel()            # founders carrying any member
    members = np.asarray(M.sum(0)).ravel()
    et = np.zeros(n_ev, bool); et[ev] = isin
    first = np.full(n_ev, ev.size); np.minimum.at(first, ev, np.arange(ev.size))   # the catalogue's key record
    cat = CAT.reindex([f"{ch}|{r}" for r in cols[first]])
    assert cat.notna().all().all() and np.array_equal(cat.n_carriers.to_numpy(), carriers), \
        f"{ch}: carriers differ from sv_event_catalog.csv"
    assert (cat.kind.to_numpy() == np.where(et, "ins", "del")).all(), f"{ch}: event types differ from sv_event_catalog.csv"
    for t, m in (("ins", et), ("del", ~et)):
        rows += [("truvari_default", ch, t, int(c_), int(k)) for c_, k in zip(carriers[m], members[m])]
    print(ch, flush=True)
df = pd.DataFrame(rows, columns=["unit", "chrom", "type", "carriers", "members"])
assert (df.carriers > 0).all()
df.to_csv(f"{OUT}/sv_sfs_alleles_vs_events.csv", index=False)
print(df.groupby("unit").agg(n=("carriers", "size"), singleton=("carriers", lambda x: (x == 1).mean())))
print(f"[wrote] {OUT}/sv_sfs_alleles_vs_events.csv")
