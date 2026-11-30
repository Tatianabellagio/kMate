#!/usr/bin/env python
"""What the RECORD-level GEA would have given, for every event the production GEA tests.

INVERTED 2026-09-30. This script used to ask the opposite question. Until the re-run the GEA
tested arch3 allele RECORDS and the event scan was the experiment, so the flags read
"allele_tested / allele_hit" -- did the then-production record GEA see this event at all. The
re-run made truvari EVENTS the production unit (the SV literature's unit, and already the
burden/purging unit), which leaves the record scan as the comparison arm. The flags therefore
now describe the record arm, and the names say so.

  rec_tested   >= 1 member record passed MAF 0.05 + call rate 0.50 on its own, so the
               record-level scan could test this event at all. False = the event is testable
               ONLY once its alleles are summed -- arch3 splits one SV across assembly paths,
               so each allele can sit below MAF while together they clear it.
  rec_hit      >= 1 member record cleared the record arm's own Bonferroni on >= 1 axis.
  n_rec        how many member records the record arm tested (>1 means the record scan spent
               several tests on one variant).

Record arm: results/multiaxis/lfmm_cr50 (same filters, same LFMM, unit = record).
Adds the three columns to <dir>/event_sv_hits.csv, which event_direction.py writes first.

Records are matched to events on INTEGER indices only -- the class matrix's `col` is the
record's index into af_store/index_nonsnp, and nonsnp_event_units.npz lists each unit's members
as those same indices. A (chrom,pos,ref_len,alt_len) join would be wrong: 21.7% of SV records
share such a key, so it would pair the wrong allele.

usage: python event_summary.py [unit_dir]        (default: cr50/, the call-rate-filtered re-run)
env: kmate. Compute node.
"""
import os, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)); CONV = os.path.dirname(HERE)
D = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(HERE, "cr50")
GEA = os.path.abspath(os.path.join(CONV, "..", ".."))
sys.path.insert(0, GEA)
import lib                                                      # noqa: E402

REC = f"{GEA}/r2_gea_nonsnp/phase1_replication/results/multiaxis/lfmm_cr50"
CM = f"{GEA}/r2_gea_nonsnp/phase1_replication/results/class_matrices_cr50"
UNITS = f"{GEA}/r1_sv_negative_selection/results/sv_adaptive/nonsnp_event_units.npz"
AXES = [f"bio{i}" for i in range(1, 20)] + ["pc1", "pc2", "pc3"]

E = pd.read_csv(f"{D}/event_sv_hits.csv")
U = np.load(UNITS); ptr, ind = U["indptr"], U["indices"]

# af_store record index -> was it tested / hit by the record-level SV scan?
rec = pd.read_csv(f"{CM}/sv_gen9.records.csv", usecols=["pos", "col"])
col = rec.col.to_numpy()
hit = np.zeros(len(rec), bool)
for ax in AXES:
    p = pd.read_csv(f"{REC}/lfmm_sv_gen9_{ax}.csv", usecols=["pos", "pval"])
    assert len(p) == len(rec) and np.array_equal(p.pos.to_numpy(), rec.pos.to_numpy()), \
        f"{ax}: lfmm_cr50 is not row-aligned with class_matrices_cr50/sv_gen9.records.csv"
    hit |= (p.pval.to_numpy() < 0.05 / len(p))
print(f"record arm: {len(rec):,} SV records tested, {int(hit.sum()):,} Bonferroni hits "
      f"(union over {len(AXES)} axes)", flush=True)

tested_rec = pd.Series(True, index=col)
hit_rec = pd.Series(hit, index=col)
members = [ind[ptr[u]:ptr[u + 1]] for u in E.unit]
E["n_rec"] = [int(tested_rec.reindex(m).fillna(False).sum()) for m in members]
E["rec_tested"] = E.n_rec > 0
E["rec_hit"] = [bool(hit_rec.reindex(m).fillna(False).any()) for m in members]
E.to_csv(f"{D}/event_sv_hits.csv", index=False)

new = ~E.rec_tested
print(f"\n{len(E):,} SV events tested by the production (event) GEA")
print(f"  only testable as events (no member record passes on its own): {int(new.sum()):,}")
print(f"  event hits: {int(E.hit.sum())}, of which newly testable: {int((E.hit & new).sum())} "
      f"(hit rate {100 * (E.hit & new).mean() / max(new.mean(), 1e-12):.2f}% vs "
      f"{100 * (E.hit & ~new).sum() / max((~new).sum(), 1):.2f}% among record-testable events)")
print(f"  events the record arm also called: {int(E.rec_hit.sum())}; "
      f"still a hit as an event: {int((E.hit & E.rec_hit).sum())}; "
      f"record-only (lost by collapsing): {int((~E.hit & E.rec_hit).sum())}")
print(f"  records the record arm spent per event: mean {E.n_rec.mean():.2f}, max {E.n_rec.max()}")
print(f"\nwrote {D}/event_sv_hits.csv")
