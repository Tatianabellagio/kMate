#!/usr/bin/env python
"""Annotate the event-level GEA's SV units with both context rules, for the cascade notebook.

The cascade (`r1_sv_negative_selection/_build_context_cascade_nb.py`) compares how the burden
model and the GEA arrive at different SV context compositions. Its GEA arm was written when
the GEA tested allele RECORDS; the GEA now tests truvari EVENTS, so the arm has to be
recomputed on units.

Each unit is classified at its representative record, under both rules:

  context            the burden rule, the project-wide location rule (`_sv_sfs_context.locate`):
                     an SV by the two bases flanking its variable segment (pos - 1, pos + ref_len),
                     CDS > UTR > intron > reference TE > promoter (<= 1 kb) > intergenic, gene models
                     without the TE-derived "protein-coding" genes (`_sv_sfs_context.layers`)
  tier_1kb/tier_2kb  the GEA rule (`screen_sig_blocks.classify`, which puts the promoter
                     above TE), at each promoter window, on the REF span

Run on the MAF-only unit set (27,009 SV events). The call-rate floor is applied in the
notebook by `unit` id -- an integer index into the same unit definition, so the before/after
split needs no join. (14-22% of non-SNP/SV records share a (chrom,pos,ref_len,alt_len) key,
so key joins are unsafe here.)

Out: event_gea/sv_units_context.csv.gz
env: kmate. Compute node.
"""
from __future__ import annotations
import os
import sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
GEA = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, GEA)
sys.path.insert(0, os.path.join(GEA, "genes", "dissection"))
sys.path.insert(0, os.path.join(GEA, "r1_sv_negative_selection"))
import screen_sig_blocks as S                                    # noqa: E402
import _sv_sfs_context as sc                                     # noqa: E402

UNITS = f"{HERE}/sv_gen9_units.csv"           # MAF-only event units (no call-rate floor)
CR50 = f"{HERE}/cr50/sv_gen9_units.csv"       # the same, after the 0.50 floor


def main() -> None:
    U = pd.read_csv(UNITS)
    print(f"{len(U):,} SV event units (MAF >= 0.05)", flush=True)

    # --- GEA rule, both promoter windows
    C = U[["chrom", "pos", "ref_len"]].copy()
    C["alt_len"] = C.ref_len                   # classify reads only the REF span
    for prom in (1000, 2000):
        S.PROM_BP = prom
        out, _ = S.classify(C.copy())
        U[f"tier_{prom // 1000}kb"] = out["tier"].to_numpy()
        print(f"  GEA rule, promoter {prom // 1000} kb: done", flush=True)

    # --- burden rule: SVs by their flanks
    IV = sc.layers()
    ctx = np.empty(len(U), dtype=object)
    for ch, idx in U.groupby("chrom").groups.items():
        i = np.asarray(idx)
        p = U.pos.to_numpy(np.int64)[i]
        r = U.ref_len.to_numpy(np.int64)[i]; a = U.alt_len.to_numpy(np.int64)[i]
        ctx[i] = np.array(sc.CTX)[sc.locate(IV, np.full(i.size, ch, dtype=object), p, r, a)]   # SVs by their flanks
    U["context"] = ctx
    print("  burden rule: done", flush=True)

    # --- which units survive the call-rate floor (by unit id, never by coordinates)
    keep = set(pd.read_csv(CR50, usecols=["unit"]).unit.to_numpy().tolist())
    U["passes_cr50"] = U.unit.isin(keep)
    print(f"  of these, {int(U.passes_cr50.sum()):,} clear the 0.50 call-rate floor "
          f"({100 * U.passes_cr50.mean():.1f}%)")

    U.to_csv(f"{HERE}/sv_units_context.csv.gz", index=False)
    print(f"\ncontext composition (burden rule), MAF-only vs + call rate:")
    a = U.context.value_counts(normalize=True) * 100
    b = U[U.passes_cr50].context.value_counts(normalize=True) * 100
    print(pd.DataFrame({"MAF only %": a.round(1), "+ cr>=0.50 %": b.round(1)}).to_string())
    print(f"\nwrote {HERE}/sv_units_context.csv.gz")


if __name__ == "__main__":
    main()
