#!/usr/bin/env python
"""Is the SV hit enrichment in reference TE regions (region_te_or) the same signal as the enrichment in TE-content SVs (content_TE_or)?
Same table, hit rule, strata and estimator as gea_results_numbers.enrichment_section (Mantel-Haenszel over size x MAF x kind, block
bootstrap, gea_region_by_axis.or_with_ci), first reproducing its two numbers, then splitting each by the other. Printed only.
env: kmate. KMATE_PANEL=arch3v2."""
import os, sys
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); G = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, G); sys.path.insert(0, f"{G}/genes/convergence")
import lib
import gea_region_by_axis as GR
assert lib.PANEL == "arch3v2"
RES = lib.CONV_RESULTS
U = pd.read_csv(f"{RES}/gea_hit_landscape.csv.gz", low_memory=False)
U["stratum"] = pd.cut(U["size"], GR.SIZE_BINS, labels=False).astype(str) + "|" + pd.cut(U.MAF, GR.MAF_BINS, labels=False, include_lowest=True).astype(str)
D = U[(U.cls == "sv") & U.kind.isin(["deletion", "insertion"])]
D = D.assign(stratum=D.stratum + "|" + D.kind, region_te=D.tier_1kb.eq("6_TE"))
CG = pd.read_csv(f"{RES}/gea_sv_unit_cargo.csv").set_index("unit")
D = D.assign(cls8=D.unit.map(CG.cls8)); assert D.cls8.notna().all()
D = D.assign(content_te=D.cls8.eq("TE"), any_te=D.cls8.isin(["TE", "partial TE", "known gene + TE", "unannotated gene + TE"]))


def orr(d, x, name):
    o, lo, hi, p = GR.or_with_ci(d.assign(_x=d[x]), "hit", "_x", np.random.default_rng(1))
    print(f"{name:66s} OR {o:5.2f}  CI {lo:4.2f}-{hi:4.2f}  p {p:.3f}  hits {int((d.hit & d[x]).sum())}/{int(d[x].sum())} vs {int((d.hit & ~d[x]).sum())}/{int((~d[x]).sum())}")


print(f"tested SV events {len(D)}, hits {int(D.hit.sum())}, blocks {D.block.nunique()}")
print("\nreproduce the manuscript (expect region 1.454, content 1.455)")
orr(D, "region_te", "reference TE region, all"); orr(D, "content_te", "TE content, all")
print("\ncross-table: tested, hits, hit rate (%)")
t = D.groupby(["region_te", "content_te"]).hit.agg(tested="size", hits="sum"); t["pct"] = (100 * t.hits / t.tested).round(2); print(t)
print(f"\nshare of TE-region events that are TE content {D[D.region_te].content_te.mean():.3f}; share of TE-content events in a TE region {D[D.content_te].region_te.mean():.3f}")
print(pd.crosstab([D.region_te, D.content_te], D.kind))
print("\neach split by the other")
orr(D[D.region_te], "content_te", "TE content, inside reference TE regions")
orr(D[~D.region_te], "content_te", "TE content, outside reference TE regions")
orr(D[D.content_te], "region_te", "reference TE region, among TE-content events")
orr(D[~D.content_te], "region_te", "reference TE region, among non-TE-content events")
print("\nby kind")
for k in ("insertion", "deletion"):
    e = D[D.kind == k]; orr(e, "content_te", f"TE content, {k}s"); orr(e, "region_te", f"reference TE region, {k}s")
print("\ncontent split by gene-related location, TE content vs not")
for name, tiers in (("promoter", ["3_promoter"]), ("intron", ["5_intron"]), ("UTR or ncRNA exon", ["2_UTR", "4_exon_noncoding"]), ("CDS", ["1_CDS"]), ("intergenic and desert", ["7_proximal_intergenic", "8_gene_desert"])):
    e = D[D.tier_1kb.isin(tiers)]; orr(e, "content_te", f"TE content within {name}")
print("\nany TE sequence (TE, partial TE, gene + TE) instead of the TE class alone")
orr(D, "any_te", "any TE sequence, all")
