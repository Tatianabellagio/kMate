#!/usr/bin/env python
"""What every tested GEA SV event carries -- the cargo layer for notebooks/lfmm/gea_hit_landscape.ipynb (section 2d).

One row per SV unit (truvari event) of results/gea_hit_landscape.csv.gz, with the burden analysis's own per-event
classes -- nothing is re-derived here, so the GEA and the burden models group SVs identically:

  cls8      the 8 content classes of `_sv_gcargo_classes.py` (sv_event_gcargo.csv, column `cls`), insertions AND
            deletions: TE / partial TE / known gene + TE / unannotated gene + TE / known gene, no TE /
            unannotated gene, no TE / simple repeat / nothing identified. Insertions read the gene layer from a
            carrier assembly (unplaced insertions are classed by TE content alone, as in the burden); deletions read
            the Col-0 genes inside the deleted span. TE >= 50% = TE, 10-50% = partial / "+ TE".
  cls5      the same with the four gene classes pooled (the main figures' groups)
  content   the 5 burden-model classes (geneTE, gene, TE, partialTE, other)
  loc       the burden models' location cascade (sv_event_classes.csv): CDS > UTR > intron > promoter (<= 1 kb) >
            intergenic, from the two bases flanking the variable segment
  span_te, gene_called, gene_kind   as in sv_event_gcargo.csv

Matching: a GEA unit's event key is `chrom|rec0` (rec0 = the panel record of its earliest member, in
r1_sv_negative_selection/results/sv_adaptive/nonsnp_event_units.npz), which is the key of sv_event_catalog.csv and
of every table built on it. Integer ids only, never coordinates.

Writes results/gea_sv_unit_cargo.csv.  env: kmate. Compute node.
"""
import os, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
GEA = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, GEA)
import lib                                                       # noqa: E402
SVA = lib.SV_ADAPTIVE                                            # the panel version's event layer (KMATE_PANEL)
RES = f"{HERE}/results{lib.VSUF}"
KIND = {"insertion": "ins", "deletion": "del"}


def main():
    U = pd.read_csv(f"{RES}/gea_hit_landscape.csv.gz", usecols=["unit", "cls", "kind", "size", "hit"])
    U = U[U.cls == "sv"].reset_index(drop=True)
    assert U.unit.is_unique
    E = np.load(f"{SVA}/nonsnp_event_units.npz")
    u = U.unit.to_numpy()
    U["key"] = np.char.add(np.char.add(E["chrom"][u].astype(str), "|"), E["rec0"][u].astype(str))

    GC = pd.read_csv(f"{SVA}/sv_event_gcargo.csv",
                     usecols=["key", "kind", "cls", "cls5", "content", "span_te", "gene_called", "gene_kind"])
    EC = pd.read_csv(f"{SVA}/sv_event_classes.csv", usecols=["key", "loc"])
    C = GC.merge(EC, on="key", how="left", validate="1:1").rename(columns={"cls": "cls8", "kind": "cat_kind"})
    U = U.merge(C, on="key", how="left", validate="1:1")
    assert U.cls8.notna().all(), f"{int(U.cls8.isna().sum())} GEA SV units without a burden class"
    bad = U.kind.map(KIND) != U.cat_kind
    assert not bad.any(), f"{int(bad.sum())} units whose insertion/deletion call differs from the catalog"
    U = U.drop(columns="cat_kind")

    out = f"{RES}/gea_sv_unit_cargo.csv"
    U.to_csv(out, index=False)
    print(f"{len(U):,} SV units ({int(U.hit.sum())} hits), all matched to a burden event class")
    print(U.groupby(["kind", "cls8"]).hit.agg(["size", "sum"]).rename(columns={"size": "tested", "sum": "hits"}).to_string())
    ins = U[U.kind == "insertion"]
    print(f"\ninsertions with no carrier-assembly placement (classed by TE content alone): "
          f"{int((~ins.gene_called.astype(bool)).sum()):,} of {len(ins):,}")
    print("wrote", out)


if __name__ == "__main__":
    main()
