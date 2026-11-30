#!/usr/bin/env python
"""Equalised-count burden tables for the cargo model (content x location, POOL_SET=cargo10): every one of the ten terms
thinned to the same number of events -- by default the size of the smallest term (TE content in CDS, 334 passing events)
-- so the terms are measured on equal numbers of events. The counterpart of `_submit_equalised.sh` (six-context model,
every context thinned to ~1,200 events) for the content model.

Per seed: within each term, N events are drawn at random without replacement (insertions and deletions together, so each
term keeps its own ins / del mix in expectation); burdens are then built exactly as `_sv_burden_class_build.py` builds the
cargo10 table (minor allele carried / called per founder, from `sv_event_carriers.npz` + `sv_event_classes.csv`).
Seed 0 is not a thinning: it rebuilds the full table.

Output: founder_burden_event_cargo_thin{N}s{seed}_minor.csv (fit with POOL_SET=cargo10, BURDEN_FILE=<that file>,
CRTAG=_thin{N}s{seed}_minor; `_submit_cargo_thin.sh`).
Usage: python _sv_burden_cargo_thin.py SEED [N] [VARIANT]   (VARIANT cargo12t = burden model 2, the default; all6 = burden
model 1, every location thinned to N = 1,243 events, the smallest location (UTR), fitted with POOL_SET=all6,
BURDEN_FILE=founder_burden_event_cargo_all6_thin{N}s{seed}_minor.csv, CRTAG=_thin{N}s{seed}_minor -- since 2026-10-16
the one thinning method for both models, replacing `_sv_burden_build.py` SUBSAMPLE_N; cargo10 = the retired
five-location model). Built through `_sv_burden_class_build.py` (2026-10-14 interface). Env: basic.
"""
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _sv_burden_class_build as CB

seed = int(sys.argv[1]); N = int(sys.argv[2]) if len(sys.argv) > 2 and sys.argv[2] != "min" else None
V = sys.argv[3] if len(sys.argv) > 3 else "cargo12t"; VT = "" if V == "cargo10" else "_" + V   # output tag
# burden model 2 (cargo12t) = the content model on the six locations of model 1: `_sv_burden_class_build.py` cargo10 --loc6
CV = "all6" if V == "all6" else "cargo10"                   # the terms thinned: model 1's locations or model 2's classes
E, Mn, Qf, founders, LOCS = CB.load(V in ("cargo12t", "all6"))
T = CB.terms(E, CV, LOCS)
sizes = {name: int(mask.sum()) for name, mask, _, _ in T}
if N is None: N = min(sizes.values())
print(f"terms: {sizes}  -> each thinned to {N} events (seed {seed})")
if seed == 0:
    D = CB.build(E, Mn, Qf, founders, CV, LOCS)
    if V == "all6":                                            # seed 0 must be burden model 1's own table, term by term
        R = pd.read_csv(f"{CB.OUT}/founder_burden_event_minor.csv", dtype={"founder": str})
        cols = [c for c in D.columns if c.startswith(("ins_all_", "del_all_", "called_ins_all_", "called_del_all_"))]
        bad = [c for c in cols if not np.allclose(D[c], R[c])]
        assert not bad, f"all6 seed 0 differs from founder_burden_event_minor.csv: {bad}"
        print(f"all6 seed 0: {len(cols)} burden columns equal founder_burden_event_minor.csv")
else:
    rng = np.random.default_rng(seed)
    keep = np.zeros(len(E), bool)
    for name, mask, _, _ in T:
        idx = np.flatnonzero(mask.to_numpy())
        keep[rng.choice(idx, size=min(N, len(idx)), replace=False)] = True
    _orig = CB.terms
    CB.terms = lambda E_, v, L_: [(n, m & keep, w, c) for n, m, w, c in _orig(E_, v, L_)]     # the same terms, thinned
    D = CB.build(E, Mn, Qf, founders, CV, LOCS); CB.terms = _orig
    got = {n: int((m.to_numpy() & keep).sum()) for n, m, _, _ in T}
    assert all(v == min(N, sizes[n]) for n, v in got.items()), got
f = f"{CB.OUT}/founder_burden_event_cargo{VT}_thin{N}s{seed}{os.environ.get('THIN_TAG', '')}_minor.csv"   # THIN_TAG: a private copy per job
D.to_csv(f, index=False); print(f"wrote {os.path.basename(f)}")
