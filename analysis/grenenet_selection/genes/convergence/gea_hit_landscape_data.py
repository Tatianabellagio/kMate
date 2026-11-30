#!/usr/bin/env python
"""One tidy table behind notebooks/gea_hit_landscape.ipynb: every record the non-SNP GEA
tested, what it is, where it lands, and on which axes the GEA called it.

Nothing is re-estimated. Inputs are the GEA's own outputs and annotations:

  tile_cr50/lfmm_{nonsnp,sv,smallindel}_gen9_<axis>.csv   per-unit LFMM p, MAF, block
  results/gea_universe_regions.csv.gz   region per unit, the hits' classifier (the project's location
                                        rule) on every tested unit (annotate_gea_universe.py)

REBUILT 2026-09-30 for the re-run GEA, which changed two things:
  * MAF >= 0.05 AND a founder call rate >= 0.50 (notebooks/flc_case.ipynb for why);
  * SV and non-SNP are tested as truvari EVENTS, so one SV is one row instead of one row per
    arch3 assembly path. Small indels are one unit per record either way.

Because of the second change the unit of this table is a GEA UNIT, and units carry an integer
`unit` id -- an index into r1_sv_negative_selection/results/sv_adaptive/nonsnp_event_units.npz.
The sv scan's units are a strict subset of the nonsnp scan's and share those ids, so the two
scans are matched exactly on `unit`. That retires the old (chrom, pos, ref_len, alt_len, MAF)
record key, which was only ever a workaround for the multiallelic trap (2.14% of arch3
positions carry more than one record, so a coordinate join matches the wrong allele).

The hit call is unchanged: per class x axis, MAF > 0.05 and a block, Bonferroni at 0.05 / n
units; a unit is a hit on an axis if it clears that bar in any of the three class scans (sv,
smallindel, pooled nonsnp).

Class: `sv` if the unit is an SV event (|dlen| > 50, the `is_sv` column the event matrix
carries), else `smallindel`. Type: deletion if REF is longer, insertion if ALT is; equal-length
MNPs are kept as `mnp` so nothing is silently dropped, and the notebook sets them aside.

Signed distance to the nearest TSS (strand-aware; negative = upstream) comes from the same
gene models as the classifier (lib.location_genes).

Writes results/gea_hit_landscape.csv.gz. env: kmate. Compute node.
"""
import os, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
GEA = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, GEA)
import lib                                                       # noqa: E402

LFMM = f"{GEA}/r2_gea_nonsnp/phase1_replication/results/multiaxis/tile_cr50{lib.VSUF}"   # every path: the panel version's
CMDIR = f"{GEA}/r2_gea_nonsnp/phase1_replication/results/class_matrices_cr50{lib.VSUF}"
UNITS_NPZ = f"{lib.SV_ADAPTIVE}/nonsnp_event_units.npz"
OUT = f"{HERE}/results{lib.VSUF}"
AXES = [f"bio{i}" for i in range(1, 20)] + ["pc1", "pc2", "pc3"]


def tested(cls, ax):
    """One scan's table for one axis, with its own Bonferroni applied.

    The nonsnp/sv tables are event units and carry `unit`; the smallindel table is
    record-level and does not, so `smallindel_unit()` attaches the matching ids once.
    """
    d = pd.read_csv(f"{LFMM}/lfmm_{cls}_gen9_{ax}.csv")
    d = d[(d.MAF > 0.05) & d.block.notna() & (d.block != "")].copy()
    d["sig"] = d.pval < 0.05 / len(d)
    return d


def smallindel_units(S, U):
    """`unit` id for every row of the record-level small-indel scan, matched on INTEGER ids.

    Short indels are one unit per record (verified below: every non-SV unit has n_alleles == 1),
    so the small-indel scan and the non-SV part of the nonsnp event scan cover the same records.
    They are NOT in the same row order, though -- the event table is ordered by unit id, the
    record table by af_store record order -- so the two have to be matched, and the only safe
    key is an integer index:

      * the class matrix's `col` column is the record's index into af_store/index_nonsnp
        (asserted against the store itself);
      * `nonsnp_event_units.npz` lists each unit's member records as those same indices.

    Matching on (chrom, pos, ref_len, alt_len) instead would be wrong: 14.1% of non-SNP records
    share such a key, so the join would silently pair a record with a different allele.
    """
    E = np.load(UNITS_NPZ)
    N = U[~U.is_sv]
    assert (N.n_alleles == 1).all(), "a non-SV unit holds >1 record; the 1:1 mapping is invalid"
    member = E["indices"][E["indptr"][N.unit.to_numpy()]]       # af_store index per non-SV unit
    unit_of = pd.Series(N.unit.to_numpy(), index=member)

    rec = pd.read_csv(f"{CMDIR}/smallindel_gen9.records.csv", usecols=["chrom", "pos", "col"])
    assert len(rec) == len(S), f"records.csv {len(rec):,} vs small-indel scan {len(S):,} rows"
    assert np.array_equal(rec.pos.to_numpy(), S.pos.to_numpy()), \
        "records.csv is not row-aligned with the small-indel LFMM table"
    out = unit_of.reindex(rec.col.to_numpy())
    assert out.notna().all(), f"{int(out.isna().sum()):,} small-indel records have no unit"
    return out.to_numpy().astype(np.int64)


def tss_distance(U):
    """Signed distance from the variant start to the nearest TSS, in gene orientation."""
    G = lib.location_genes().drop_duplicates("gene").copy()
    G["tss"] = np.where(G.strand == "+", G.start, G.end)
    out = np.full(len(U), np.nan); near = np.empty(len(U), dtype=object)
    for ch, g in G.groupby("chrom"):
        m = (U.chrom == ch).values
        if not m.any():
            continue
        g = g.sort_values("tss"); t = g.tss.values; s = g.strand.values; n = g.gene.values
        p = U.pos.values[m]
        i = np.clip(np.searchsorted(t, p), 1, len(t) - 1)
        j = np.where(np.abs(p - t[i - 1]) <= np.abs(p - t[i]), i - 1, i)
        d = p - t[j]
        out[m] = np.where(s[j] == "+", d, -d)      # negative = upstream of the TSS
        near[m] = n[j]
    return out, near


def main():
    U = tested("nonsnp", AXES[0])[["unit", "chrom", "pos", "ref_len", "alt_len", "MAF",
                                   "dlen", "n_alleles", "is_sv", "n_called", "block"]].copy()
    si_unit = smallindel_units(tested("smallindel", AXES[0]), U)
    U["cls"] = np.where(U.is_sv, "sv", "smallindel")
    U["kind"] = np.select([U.ref_len > U.alt_len, U.alt_len > U.ref_len],
                          ["deletion", "insertion"], "mnp")
    U["size"] = (U.ref_len - U.alt_len).abs()

    hits = {int(u): [] for u in U.unit}
    minp = pd.Series(1.0, index=U.unit.to_numpy())
    for ax in AXES:
        for cls in ("nonsnp", "sv", "smallindel"):
            d = tested(cls, ax)
            u = si_unit if cls == "smallindel" else d.unit.to_numpy()
            for k in u[d.sig.to_numpy()]:
                if ax not in hits[int(k)]:
                    hits[int(k)].append(ax)
            if cls == "nonsnp":
                pm = pd.Series(d.pval.to_numpy(), index=d.unit.to_numpy())
                minp = np.minimum(minp, pm.reindex(minp.index).fillna(1.0))
        print(f"  {ax}: running union {sum(bool(v) for v in hits.values()):,} hit units", flush=True)
    U["hit_axes"] = [",".join(hits[int(u)]) for u in U.unit]
    U["n_hit_axes"] = U.hit_axes.str.split(",").map(lambda x: len([a for a in x if a]))
    U["hit"] = U.n_hit_axes > 0
    U["min_p"] = minp.reindex(U.unit.to_numpy()).to_numpy()

    R = pd.read_csv(f"{OUT}/gea_universe_regions.csv.gz", usecols=["unit", "tier_1kb"])
    U = U.merge(R, on="unit", how="left", validate="1:1")
    assert U.tier_1kb.notna().all(), "a tested unit has no region"
    U["dist_tss"], U["nearest_tss_gene"] = tss_distance(U)

    U.to_csv(f"{OUT}/gea_hit_landscape.csv.gz", index=False)
    h = U[U.hit]
    print(f"\n{len(U):,} tested units; {int(U.hit.sum()):,} hits "
          f"({dict(h.cls.value_counts())}; types {dict(h.kind.value_counts())}); "
          f"{h.block.nunique():,} hit blocks")
    print(f"wrote {OUT}/gea_hit_landscape.csv.gz")


if __name__ == "__main__":
    main()
