#!/usr/bin/env python
"""Region-annotate every unit the non-SNP GEA tested, with the SAME classifier as the hits.

The GEA hits carry a region call from genes/dissection/screen_sig_blocks.classify, which is the project's one location
rule (`lib.locate`: an SV event by its two flanking bases, read from sv_event_catalog.csv by unit; anything else by its
REF span; CDS > UTR > intron > TE > promoter <= 1 kb > intergenic). The tested background is annotated the same way here,
one row per tested `unit` (the integer id of nonsnp_event_units.npz, the key every reader joins on; never chrom/pos/
ref_len, which 14% of non-SNP records share).

  tier_1kb   classify's call. The column keeps its name because downstream scripts read it; there is no other window.

Writes results/gea_universe_regions.csv.gz (unit, chrom, pos, ref_len, alt_len, tier_1kb). env: kmate. Compute node.
"""
import os, sys
from multiprocessing import Pool
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
GEA = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, GEA); sys.path.insert(0, os.path.join(GEA, "genes", "dissection"))
import lib                                                       # noqa: E402  (the panel version: KMATE_PANEL)
# 2026-09-30 re-run: MAF 0.05 + founder call rate 0.50, SV/non-SNP on truvari events.
LFMM = f"{GEA}/r2_gea_nonsnp/phase1_replication/results/multiaxis/tile_cr50{lib.VSUF}"
RES = f"{HERE}/results{lib.VSUF}"


def run(chunk):
    import screen_sig_blocks as S
    C, _ = S.classify(chunk.copy())
    return C[["unit", "chrom", "pos", "ref_len", "alt_len", "tier"]].rename(columns={"tier": "tier_1kb"})


def main(procs):
    U = pd.read_csv(f"{LFMM}/lfmm_nonsnp_gen9_bio1.csv", usecols=["unit", "chrom", "pos", "ref_len", "alt_len"])
    assert U.unit.is_unique
    edges = np.linspace(0, len(U), procs * 4 + 1).astype(int)
    with Pool(procs) as p:
        R = pd.concat(p.map(run, [U.iloc[a:b] for a, b in zip(edges[:-1], edges[1:])]), ignore_index=True)
    assert len(R) == len(U) and R.unit.is_unique and R.tier_1kb.ne("").all()
    print(R.tier_1kb.value_counts().to_dict(), flush=True)
    os.makedirs(RES, exist_ok=True)
    R.to_csv(f"{RES}/gea_universe_regions.csv.gz", index=False)
    print(f"wrote {len(R):,} units")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 4)
