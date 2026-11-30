#!/usr/bin/env python
"""How many significant blocks each variant class finds, and how many the SNPs miss.

One headline table for the paper, under ONE block rule:

  GEA -- raw LFMM, gen9, MAF > 0.05 AND founder call rate >= 0.50, 22 axes (bio1-19, pc1-3),
         SV and non-SNP on truvari EVENTS, SNP and small indel on records (= units for those
         two classes). Source: results/multiaxis/tile_cr50 (reblock_cr50.py).

The per-garden GWAS arm was removed on 2026-09-30: it has not been re-run under the
call-rate floor, so plotting it beside the new GEA would compare two different universes.
It is recoverable from git history (and from notebooks/old_lfmm/class_signal_gain.ipynb).

Unit = UNMERGED clq r2=0.9 tiling block (blocks_tiling.assign_tiling), re-assigned here on
both sides so a block id means the same interval in every class and both scans. A block is
significant for a class if its lead (min-p) record of that class clears that class's own
Bonferroni 0.05/n_records in >=1 axis. Sets are then unioned over axes.

Classes: snp, nonsnp (= smallindel + sv pooled, one Bonferroni over the pool), smallindel,
sv alone.

Overlap with SNP is reported under three rules, loosest last, because "new" depends on it:
  any_unit   -- SNP-significant in the same block in ANY axis
  same_unit  -- SNP-significant in the same block in the SAME axis as the class hit
  any_unit_pm1 -- as any_unit, but a SNP hit in the block or either neighbour counts
Plus a sub-threshold check: of the class-only blocks, how many have a SNP lead within
2 orders of magnitude of the SNP Bonferroni bar (near-misses, not SNP-blind).

Raw p, no inflation correction (project decision). Outputs -> results/
  class_signal_counts.csv   the headline table (one row per scan x class)
  class_signal_cells.csv    every significant (block, axis) cell of every class, with
                            the SNP lead's margin over the SNP bar in the same block+unit
  class_signal_blocks.csv   one row per (scan, class, significant block): how many units it is
                            significant in, and its SNP status under each overlap rule
Read by gea_results_numbers.py (the GEA Results numbers, incl. the any-class / not-SNP / SV-only counts),
notebooks/gea_draft.ipynb and gea_hit_landscape.ipynb section A. (The old class_signal notebook builder is in
archive_convergence/.) Run order: r2_gea_nonsnp/phase1_replication/_submit_gea.sh. env: kmate.
"""
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
GS = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, GS)
sys.path.insert(0, f"{GS}/blocks")
import lib                                                        # noqa: E402,F401
import blocks_tiling as bt                                        # noqa: E402

OUT = f"{HERE}/results{lib.VSUF}"                                 # the panel version's (KMATE_PANEL)
os.makedirs(OUT, exist_ok=True)
GEA_IN = f"{GS}/r2_gea_nonsnp/phase1_replication/results/multiaxis/tile_cr50{lib.VSUF}"
AXES = [f"bio{i}" for i in range(1, 20)] + ["pc1", "pc2", "pc3"]
NEAR = 2.0                        # near-miss window, orders of magnitude below SNP Bonferroni


def blk_index(b):
    ch, i = b.rsplit("_", 1)
    return ch, int(i)


def lead_table(blk, p):
    """Per block: lead -log10 p. blk/p aligned 1-D arrays; non-finite p dropped."""
    ok = np.isfinite(p) & (blk != "")
    s = pd.Series(-np.log10(np.clip(p[ok], 1e-300, 1)), index=blk[ok])
    return s.groupby(level=0).max()


# ------------------------------------------------------------------ collect per-unit leads
def gea_units():
    """{cls: {axis: (lead Series, bonf_nlp)}}, tested-block sets."""
    U, tested = {}, {}
    for cls in ["snp", "smallindel", "sv", "nonsnp"]:
        U[cls] = {}
        blk = None
        n_mismatch = 0
        for a in AXES:
            d = pd.read_csv(f"{GEA_IN}/lfmm_{cls}_gen9_{a}.csv",
                            usecols=["chrom", "pos", "MAF", "block", "pval"])
            d = d[d.MAF > 0.05]
            if blk is None:                       # positions identical across axes
                blk = np.asarray(bt.assign_tiling(d.chrom.to_numpy(), d.pos.to_numpy(), r2=0.9),
                                 dtype=object)
                n_mismatch = int((blk != d.block.astype(str).to_numpy()).sum())
                pos0 = d.pos.to_numpy()
            assert len(d) == len(pos0) and (d.pos.to_numpy() == pos0).all(), (cls, a)
            U[cls][a] = (lead_table(blk, d.pval.to_numpy(float)), -np.log10(0.05 / len(d)))
        tested[cls] = set(blk[blk != ""])
        print(f"  GEA {cls:>10}: {len(pos0):,} records, {len(tested[cls]):,} blocks "
              f"(stored block col disagrees with re-assigned tiling on {n_mismatch:,})", flush=True)
    return U, tested


# ------------------------------------------------------------------ summarise
def sig_cells(U_cls):
    """set of (block, unit) where the class lead clears its Bonferroni."""
    out = set()
    for u, (lt, bc) in U_cls.items():
        out.update((b, u) for b in lt.index[lt.values > bc])
    return out


def neighbours(blocks):
    out = set()
    for b in blocks:
        ch, i = blk_index(b)
        out.update({f"{ch}_{i - 1}", b, f"{ch}_{i + 1}"})
    return out


def summarise(scan, U, tested, classes):
    snp_cells = sig_cells(U["snp"])
    snp_blocks = {b for b, _ in snp_cells}
    snp_pm1 = neighbours(snp_blocks)
    # best SNP lead / SNP bar over all units, per block -> near-miss check
    snp_margin = {}
    for u, (lt, bs) in U["snp"].items():
        m = lt - bs
        for b, v in m.items():
            if v > snp_margin.get(b, -np.inf):
                snp_margin[b] = v
    rows = []
    for cls in classes:
        cells = sig_cells(U[cls])
        blocks = {b for b, _ in cells}
        r = dict(scan=scan, variant_class=cls,
                 n_units=len(U[cls]),
                 tested_blocks=len(tested[cls]),
                 tested_blocks_also_snp_tested=len(tested[cls] & tested["snp"]),
                 sig_block_unit_cells=len(cells),
                 sig_blocks=len(blocks))
        if cls != "snp":
            same_unit = {b for b, u in cells if (b, u) in snp_cells}
            only = blocks - snp_blocks
            r.update(
                shared_with_snp_any_unit=len(blocks & snp_blocks),
                class_only_any_unit=len(only),
                pct_class_only_any_unit=round(100 * len(only) / max(len(blocks), 1), 1),
                shared_with_snp_same_unit=len(same_unit),
                class_only_same_unit=len(blocks - same_unit),
                class_only_any_unit_pm1=len(blocks - snp_pm1),
                class_only_snp_near_miss=sum(snp_margin.get(b, -np.inf) > -NEAR for b in only),
                class_only_no_snp_tested=len(only - tested["snp"]),
                union_with_snp=len(blocks | snp_blocks),
                pct_gain_over_snp=round(100 * len(only) / max(len(snp_blocks), 1), 1),
            )
        rows.append(r)
    return pd.DataFrame(rows)


def detail_tables(scan, U, classes):
    """Per-cell and per-block tables behind the headline counts (see module docstring)."""
    snp = U["snp"]
    snp_cells = sig_cells(snp)
    snp_blocks = {b for b, _ in snp_cells}
    snp_pm1 = neighbours(snp_blocks)
    cells = []
    for cls in classes:
        for u, (lt, bc) in U[cls].items():
            slt, bs = snp[u]
            hit = lt[lt.values > bc]
            for b, v in hit.items():
                sm = slt.get(b, np.nan) - bs
                cells.append(dict(scan=scan, variant_class=cls, block=b, unit=u,
                                  nlp=round(v, 3), bar=round(bc, 3), margin=round(v - bc, 3),
                                  snp_margin_same_unit=round(sm, 3)))
    cells = pd.DataFrame(cells)
    snp_best = {}
    for u, (lt, bs) in snp.items():
        for b, v in (lt - bs).items():
            snp_best[b] = max(v, snp_best.get(b, -np.inf))
    blocks = (cells.groupby(["scan", "variant_class", "block"])
              .agg(n_units_sig=("unit", "nunique"), best_margin=("margin", "max"),
                   units=("unit", lambda x: ";".join(map(str, sorted(set(x))))))
              .reset_index())
    blocks["snp_best_margin"] = [round(snp_best.get(b, np.nan), 3) for b in blocks.block]
    blocks["snp_sig_any_unit"] = blocks.block.isin(snp_blocks)
    blocks["snp_sig_pm1"] = blocks.block.isin(snp_pm1)
    blocks["status"] = np.where(blocks.snp_sig_any_unit, "shared_with_snp",
                        np.where(blocks.snp_best_margin > -NEAR, "new_snp_near_miss",
                                 "new_snp_blind"))
    blocks.loc[blocks.variant_class == "snp", "status"] = "snp"
    return cells, blocks


CLASSES = ["snp", "nonsnp", "smallindel", "sv"]


def main():
    print("GEA ...", flush=True)
    Ug, Tg = gea_units()
    tab = summarise("GEA", Ug, Tg, CLASSES)
    os.makedirs(OUT, exist_ok=True)
    tab.to_csv(f"{OUT}/class_signal_counts.csv", index=False)
    cells, blocks = detail_tables("GEA", Ug, CLASSES)
    cells.to_csv(f"{OUT}/class_signal_cells.csv", index=False)
    blocks.to_csv(f"{OUT}/class_signal_blocks.csv", index=False)
    with pd.option_context("display.width", 250, "display.max_columns", 50):
        print(tab.T.to_string())
    print(f"[wrote] {OUT}/class_signal_counts.csv")


if __name__ == "__main__":
    main()
