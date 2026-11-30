#!/usr/bin/env python
"""Every number of the GEA Results section, in one table, from the GEA's master tables (nothing re-estimated).

Rows are (key, value, numerator, denominator, definition). Inputs, all made upstream (see
r2_gea_nonsnp/phase1_replication/README.md for the run order):

  results/class_signal_counts.csv, class_signal_blocks.csv   significant LD blocks per class (class_signal_counts.py):
        unmerged clq r2 = 0.9 tiling block; significant for a class when its lead unit of that class clears that
        class's own Bonferroni 0.05 / n on >= 1 of the 22 axes. Classes: snp, smallindel, sv (and pooled nonsnp).
  r2_gea_nonsnp/.../tile_cr50/lfmm_sv_gen9_<axis>.csv      the SV-event scan, for the SV hits under that same rule
  results/gea_hit_landscape.csv.gz                          one row per tested non-SNP unit (gea_hit_landscape_data.py);
        `hit` = significant on any axis in ANY of the sv, smallindel and pooled nonsnp scans (the candidate pool's rule)
  results/gea_sv_unit_cargo.csv                             each tested SV event's content class (gea_sv_cargo_data.py,
        from r1_sv_negative_selection's sv_event_gcargo.csv / sv_event_classes.csv; rebuild it after those change)

Two hit rules are reported side by side where they differ, because the Results text used both: `svscan` = the SV
event scan alone (the rule of every block count here, incl. blocks_any_class / blocks_not_snp), `pool` = any of the
three scans (the candidate pool). They differ by one SV event (unit 1633085, significant only in the pooled non-SNP
scan) as of 2026-10-20; do not mix block counts with `pool` numbers in one sentence.

Region and content enrichment: Mantel-Haenszel odds ratio of being a hit over size x MAF x type strata, 95% CI from
1,000 resamples of LD blocks (gea_region_by_axis.or_with_ci), SV deletions + insertions pooled, `pool` hits, regions
from tier_1kb (the project's location rule via screen_sig_blocks.classify). Seeded (numpy default_rng(1)), regions in
the order below, so the region rows reproduce notebooks/gea_draft.ipynb's printed table exactly.

Centromere: within 1 Mb of the centromere midpoints of build_sv_hit_dossier.CEN; a block's position is the median
position of its tested SV events. Reported per block (the Results text) and per event (the fair comparison: blocks
near a centromere hold ~3x more tested SV events each, so they get more chances to be hit).

Writes results/gea_results_numbers.csv. env: kmate (imports build_sv_hit_dossier, which needs Biopython). ~2 min.
"""
import os, sys
import numpy as np, pandas as pd
from scipy.stats import chi2_contingency, fisher_exact

HERE = os.path.dirname(os.path.abspath(__file__))
GS = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
import gea_region_by_axis as GR                                   # noqa: E402  or_with_ci, SIZE_BINS, MAF_BINS
from build_sv_hit_dossier import CEN                              # noqa: E402  centromere midpoints (Mb)

import lib                                                       # noqa: E402  (imported by class_signal_counts too)
RES = f"{HERE}/results{lib.VSUF}"                                 # the panel version's (KMATE_PANEL)
TILE = f"{GS}/r2_gea_nonsnp/phase1_replication/results/multiaxis/tile_cr50{lib.VSUF}"
AXES = [f"bio{i}" for i in range(1, 20)] + ["pc1", "pc2", "pc3"]
from class_signal_counts import NEAR                               # noqa: E402  near-miss window (orders of magnitude)
REGION = {"1_CDS": "CDS", "2_UTR": "UTR / ncRNA exon", "4_exon_noncoding": "UTR / ncRNA exon", "5_intron": "intron",
          "3_promoter": "promoter", "6_TE": "TE", "7_proximal_intergenic": "intergenic", "8_gene_desert": "gene desert"}
RORDER = ["CDS", "UTR / ncRNA exon", "intron", "promoter", "TE", "intergenic", "gene desert"]
CONTENT = ["TE", "partial TE", "known gene + TE", "unannotated gene + TE", "known gene, no TE",
           "unannotated gene, no TE", "simple repeat", "nothing identified"]       # _sv_gcargo_classes.CLS8 order

rows = []
def put(key, value, num=np.nan, den=np.nan, definition=""):
    rows.append(dict(key=key, value=value, numerator=num, denominator=den, definition=definition))


def blocks_section():
    T = pd.read_csv(f"{RES}/class_signal_counts.csv").set_index("variant_class")
    B = pd.read_csv(f"{RES}/class_signal_blocks.csv")
    S = {c: set(B.block[B.variant_class == c]) for c in ("snp", "smallindel", "sv", "nonsnp")}
    for c in ("snp", "smallindel", "sv", "nonsnp"):
        n, t = len(S[c]), int(T.loc[c, "tested_blocks"])
        assert n == int(T.loc[c, "sig_blocks"]), c
        put(f"sig_blocks_{c}", round(100 * n / t, 2), n, t, f"% of blocks with a tested {c} unit that are significant for {c}")
    anyc = S["snp"] | S["smallindel"] | S["sv"]
    ns = (S["smallindel"] | S["sv"]) - S["snp"]
    put("blocks_any_class", len(anyc), definition="blocks significant for SNP, short indel or SV")
    put("blocks_not_snp", round(100 * len(ns) / len(anyc), 1), len(ns), len(anyc),
        "% of any-class blocks significant for short indels or SVs but not SNPs")
    put("blocks_sv_only", len(S["sv"] - S["snp"] - S["smallindel"]), definition="significant for SV events only")
    put("blocks_smallindel_only", len(S["smallindel"] - S["snp"] - S["sv"]), definition="significant for short indels only")
    put("blocks_sv_and_smallindel_not_snp", len((S["sv"] & S["smallindel"]) - S["snp"]))
    m = B.drop_duplicates("block").set_index("block").snp_best_margin          # best SNP -log10 p minus SNP bar, any axis
    mm = m.reindex(sorted(ns))
    put("blocks_not_snp_snp_near_miss", round(100 * (mm > -NEAR).mean(), 1), int((mm > -NEAR).sum()), len(ns),
        f"% of not-SNP blocks whose best SNP is within {NEAR:g} orders of magnitude of the SNP Bonferroni bar "
        "(denominator includes blocks with no tested SNP)")
    put("blocks_not_snp_no_snp_tested", int(mm.isna().sum()), definition="not-SNP blocks without any tested SNP")


def sv_section():
    U = pd.read_csv(f"{RES}/gea_hit_landscape.csv.gz")
    sv = U[(U.cls == "sv")].copy()
    assert sv.kind.isin(["deletion", "insertion"]).all()
    scan = set()
    for ax in AXES:
        d = pd.read_csv(f"{TILE}/lfmm_sv_gen9_{ax}.csv", usecols=["unit", "pval"])
        assert len(d) == len(sv) and d.unit.isin(sv.unit).all(), ax
        scan |= set(d.unit[d.pval < 0.05 / len(d)])
    sv["hit_svscan"] = sv.unit.isin(scan)
    assert not (sv.hit_svscan & ~sv.hit).any(), "an SV-scan hit missing from the pool"
    for rule, col in (("svscan", "hit_svscan"), ("pool", "hit")):
        h = sv[sv[col]]
        put(f"sv_hits_{rule}", len(h), len(h), len(sv), f"SV events significant ({rule} rule) of tested SV events")
        put(f"sv_hits_{rule}_deletions", int(h.kind.eq("deletion").sum()))
        put(f"sv_hits_{rule}_insertions", int(h.kind.eq("insertion").sum()))
        put(f"sv_hits_{rule}_blocks", h.block.nunique(), definition="distinct LD blocks holding them")
    # chromosome spread
    t = pd.crosstab(sv.chrom, sv.hit)
    put("sv_hits_chrom_chi2_p", float(chi2_contingency(t.to_numpy())[1]), definition="pool hits vs tested SV events across the 5 chromosomes")
    # centromere
    near = (sv.pos / 1e6 - sv.chrom.map(CEN)).abs() <= 1.0
    bl = sv.groupby("block").agg(chrom=("chrom", "first"), pos=("pos", "median"), n=("unit", "size"))
    bl["near"] = (bl.pos / 1e6 - bl.chrom.map(CEN)).abs() <= 1.0
    hb = set(sv.block[sv.hit])
    bh = bl[bl.index.isin(hb)]
    put("cen_blocks_hit", round(100 * bh.near.mean(), 1), int(bh.near.sum()), len(bh), "% of SV hit blocks (pool rule) within 1 Mb of a centromere")
    put("cen_blocks_tested", round(100 * bl.near.mean(), 1), int(bl.near.sum()), len(bl), "% of blocks with a tested SV event within 1 Mb of a centromere")
    put("cen_sv_per_block_near", round(bl[bl.near].n.mean(), 2), definition="tested SV events per block, near a centromere")
    put("cen_sv_per_block_far", round(bl[~bl.near].n.mean(), 2), definition="tested SV events per block, elsewhere")
    put("cen_events_hit", round(100 * near[sv.hit].mean(), 1), int(near[sv.hit].sum()), int(sv.hit.sum()), "% of SV hit events within 1 Mb of a centromere")
    put("cen_events_tested", round(100 * near.mean(), 1), int(near.sum()), len(sv), "% of tested SV events within 1 Mb of a centromere")
    o, p = fisher_exact(pd.crosstab(near, sv.hit).to_numpy())
    put("cen_events_fisher_or", round(float(o), 3), definition="per event, near vs elsewhere"); put("cen_events_fisher_p", float(p))
    return U


def enrichment_section(U):
    U = U.copy()
    U["region"] = U.tier_1kb.map(REGION)
    U["stratum"] = (pd.cut(U["size"], GR.SIZE_BINS, labels=False).astype(str) + "|"
                    + pd.cut(U.MAF, GR.MAF_BINS, labels=False, include_lowest=True).astype(str))
    D = U[(U.cls == "sv") & U.kind.isin(["deletion", "insertion"])]
    D = D.assign(stratum=D.stratum + "|" + D.kind)
    rng = np.random.default_rng(1)
    for r in RORDER:
        e = D.assign(_x=D.region.eq(r))
        o, lo, hi, p = GR.or_with_ci(e, "hit", "_x", rng)
        k = {"UTR / ncRNA exon": "utr", "gene desert": "gene_desert"}.get(r, r.lower())
        put(f"region_{k}_or", round(o, 3), int((e.hit & e._x).sum()), int(e._x.sum()), f"SV hits in {r}: MH OR (hits / tested in region)")
        put(f"region_{k}_ci_lo", round(lo, 3)); put(f"region_{k}_ci_hi", round(hi, 3)); put(f"region_{k}_p", round(p, 3))
    # intergenic at any distance (proximal + gene desert), for the defense slide; drawn last so the rows above keep their draws
    e = D.assign(_x=D.region.isin(["intergenic", "gene desert"]))
    o, lo, hi, p = GR.or_with_ci(e, "hit", "_x", rng)
    put("region_intergenic_any_or", round(o, 3), int((e.hit & e._x).sum()), int(e._x.sum()),
        "SV hits in intergenic at any distance (intergenic + gene desert): MH OR (hits / tested in region)")
    put("region_intergenic_any_ci_lo", round(lo, 3)); put("region_intergenic_any_ci_hi", round(hi, 3))
    put("region_intergenic_any_p", round(p, 3))
    CG =pd.read_csv(f"{RES}/gea_sv_unit_cargo.csv").set_index("unit")
    D = D.assign(cls8=D.unit.map(CG.cls8))
    assert D.cls8.notna().all(), "an SV unit without a content class: rebuild gea_sv_unit_cargo.csv"
    rng = np.random.default_rng(1)
    for c in CONTENT:
        e = D.assign(_x=D.cls8.eq(c))
        # a class with no hit keeps its rows (shares; OR undefined), so the shares sum to 100%
        o, lo, hi, p = GR.or_with_ci(e, "hit", "_x", rng) if (e.hit & e._x).any() else (np.nan,) * 4
        k = c.replace(" + ", "_").replace(", ", "_").replace(" ", "_")
        put(f"content_{k}_hit_share", round(100 * e[e.hit]._x.mean(), 1), int((e.hit & e._x).sum()), int(e.hit.sum()), f"% of SV hits whose content is {c}")
        put(f"content_{k}_tested_share", round(100 * e._x.mean(), 1), int(e._x.sum()), len(e), f"% of tested SV events whose content is {c}")
        put(f"content_{k}_or", round(o, 3)); put(f"content_{k}_ci_lo", round(lo, 3)); put(f"content_{k}_ci_hi", round(hi, 3))
        put(f"content_{k}_p", round(p, 3))


def main():
    blocks_section()
    U = sv_section()
    enrichment_section(U)
    R = pd.DataFrame(rows)
    assert R.key.is_unique
    R.to_csv(f"{RES}/gea_results_numbers.csv", index=False)
    with pd.option_context("display.width", 200, "display.max_colwidth", 90, "display.max_rows", 200):
        print(R.to_string(index=False))
    print(f"[wrote] {RES}/gea_results_numbers.csv")


if __name__ == "__main__":
    main()
