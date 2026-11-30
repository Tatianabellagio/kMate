#!/usr/bin/env python
"""Who carries the old GrENE-Net SNPs that the new panel does not have?

`panel_vs_grenenet.py` finds 761k old-panel SNPs absent from the production panel, 92% of
them carried by none of the 135 assemblies. Two explanations predict different carriers:

  old-panel error      the SNP is as likely to be "carried" by an assembly founder as by
                       anyone else -- and for the 78 assembly founders, their own assembly
                       says it is not there
  graph blind spot     real variation private to the 153 short-read founders: PanGenie
                       only genotypes alleles already in the graph, so it can never
                       recover these

Each old SNP gets one category (shared / old-only in graph / old-only not in graph) and its
old-panel carrier counts split by production source (78 cactus vs 153 PanGenie; 5772 and
9947 are PanGenie in production). Carrier = old-panel ALT dose 2 (hom); dose 1 counted
separately.

Also, per founder: how many old-panel minor-allele hom SNPs fall in each category -- for a
short-read founder, the "not in graph" share is variation of its own that no graph genotyper
can recover; for an assembly founder (whose haplotype IS in the graph) it can only be
old-panel error, so the cactus founders give the error floor.

Out: old_only_snps.csv.gz (one row per old SNP: chrom, pos, cat, ac_cactus, ac_pg, het)
     old_only_snps_per_founder.csv (founder, source, n_minor_hom per category)
env: kmate. ~5 min.
"""
from __future__ import annotations
import json
import os
import sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from loo_qc_stages_grenenet import load_grenenet               # noqa: E402
from panel_vs_grenenet import query, catalog_snp_keys, ARCH3, SNP, P   # noqa: E402

PG_IN_PRODUCTION = {"5772", "9947"}   # assemblies dropped; short-read genotypes used instead


def main():
    fam, A1, A2, GN, key = load_grenenet()
    cactus = set(json.load(open(f"{P}/data/founder_split_cactus_pg.json"))["cactus"]) - PG_IN_PRODUCTION
    is_c = np.array([s in cactus for s in fam])
    print(f"old-panel founders: {is_c.sum()} cactus, {(~is_c).sum()} PanGenie", flush=True)
    out, per = [], {}
    for c in range(1, 6):
        new = set(query(["-i", SNP, "-f", "%POS:%REF:%ALT\n",
                         f"{ARCH3}/chr{c}/merged_231_chr{c}_final.vcf.gz"]).splitlines())
        cat = catalog_snp_keys(c)
        pos = np.fromiter(key[f"Chr{c}"].keys(), dtype=np.int64)
        rows = np.fromiter(key[f"Chr{c}"].values(), dtype=np.int64)
        k1 = [f"{p}:{A2[r]}:{A1[r]}" for p, r in zip(pos, rows)]   # REF=A2, ALT=A1
        k2 = [f"{p}:{A1[r]}:{A2[r]}" for p, r in zip(pos, rows)]
        in_new = np.array([a in new or b in new for a, b in zip(k1, k2)])
        in_cat = np.array([a in cat or b in cat for a, b in zip(k1, k2)])
        g = GN[rows]                                               # A1 dose
        # orient on the minor allele in the old panel, so "carrier" means carrying the rarer allele
        a1 = np.where(g >= 0, g, 0).sum(1); an = 2 * (g >= 0).sum(1)
        flip = a1 > an / 2
        d = np.where(flip[:, None], 2 - g, g); d[g < 0] = -1
        catv = np.where(in_new, "shared", np.where(in_cat, "old_only_in_graph", "old_only_not_in_graph"))
        for k in np.unique(catv):
            per[k] = per.get(k, 0) + (d[catv == k] == 2).sum(0)
        out.append(pd.DataFrame(dict(
            chrom=c, pos=pos,
            cat=catv,
            ac_cactus=(d[:, is_c] == 2).sum(1), ac_pg=(d[:, ~is_c] == 2).sum(1),
            het=(d == 1).sum(1))))
        print(f"Chr{c}: " + out[-1]["cat"].value_counts().to_dict().__repr__(), flush=True)
    D = pd.concat(out, ignore_index=True)
    D.to_csv(f"{HERE}/old_only_snps.csv.gz", index=False)
    F = pd.DataFrame(dict(founder=fam, source=np.where(is_c, "cactus", "pangenie"),
                          **{f"n_{k}": v for k, v in per.items()}))
    F.to_csv(f"{HERE}/old_only_snps_per_founder.csv", index=False)
    tot = F.filter(like="n_").sum(1)
    print((F.assign(frac_not_in_graph=F.n_old_only_not_in_graph / tot)
            .groupby("source").frac_not_in_graph.describe().round(4)).to_string())


if __name__ == "__main__":
    main()
