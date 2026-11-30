#!/usr/bin/env python
"""Where did PanGenie fail to genotype, and what sits there?

The 231-founder panel is `bcftools merge --merge none` of two sides: cactus_78 (the 78
long-read assemblies) and pg_153 (the other 153, genotyped by PanGenie against the
135-assembly 1001G+ graph). Where PanGenie emits nothing, the merge fills the 153 with
`./.`, and those records reach the analysis as the `panel_subset_78` stratum -- allele
frequencies estimated from a third of the panel (kMate's MAR projection drops the uncalled
founders from the denominator, so this costs precision, not bias).

FLC is one such place: PanGenie stops at Chr5:3,163,565 and resumes past 3.2 Mb, a ~36 kb
hole over the whole gene, starting exactly at a 46,241 bp bubble in the graph. This asks
how much of the genome looks like that, and which genes are in it.

Method: bin both sides' records at BIN bp. A bin is a DROPOUT if the cactus side has
>= MIN_CACTUS records and the PG side has none -- i.e. there is variation there, and
PanGenie called none of it. Adjacent dropout bins merge into one region. Gene overlap from
the local TAIR10 GFF.

env: kmate. Compute node. ~2 min (bcftools query over 10 VCFs).
"""
from __future__ import annotations
import os, subprocess, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "grenenet_selection")))
import lib                                                       # noqa: E402

BCF = "/global/home/users/tbellg/miniforge3/envs/kmate/bin/bcftools"
PANEL = f"{lib.PROJ}/panel/arch3"
CHROMS = ["Chr1", "Chr2", "Chr3", "Chr4", "Chr5"]
BIN = 10_000
MIN_CACTUS = 20          # a bin with real variation on the assembly side
OUT = HERE


def positions(vcf: str) -> np.ndarray:
    r = subprocess.run([BCF, "query", "-f", "%POS\n", vcf], capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(r.stderr[:400])
    return np.fromstring(r.stdout, sep="\n", dtype=np.int64)


def main() -> None:
    genes = lib.load_genes()
    rows, binrows = [], []
    for c in CHROMS:
        lo = c.lower()
        pc = positions(f"{PANEL}/{lo}/cactus_78_{lo}_haploid.vcf.gz")
        pg = positions(f"{PANEL}/{lo}/pg_153_{lo}_haploid.vcf.gz")
        n = int(max(pc.max(), pg.max())) // BIN + 1
        hc = np.bincount(pc // BIN, minlength=n)
        hp = np.bincount(pg // BIN, minlength=n)
        drop = (hc >= MIN_CACTUS) & (hp == 0)
        print(f"{c}: cactus {len(pc):>9,} records, PG {len(pg):>9,}  "
              f"({100*len(pg)/len(pc):.1f}%) | dropout bins {drop.sum():,} of "
              f"{(hc >= MIN_CACTUS).sum():,} informative", flush=True)
        binrows.append(pd.DataFrame(dict(chrom=c, bin=np.arange(n), n_cactus=hc,
                                         n_pg=hp, dropout=drop)))
        # merge adjacent dropout bins into regions
        d = np.where(drop)[0]
        if not len(d):
            continue
        brk = np.where(np.diff(d) > 1)[0]
        for seg in np.split(d, brk + 1):
            s, e = int(seg[0]) * BIN, (int(seg[-1]) + 1) * BIN
            g = genes[(genes.chrom == c) & (genes.end >= s) & (genes.start <= e)]
            rows.append(dict(chrom=c, start=s, end=e, kb=(e - s) / 1e3,
                             n_cactus=int(hc[seg].sum()), n_genes=len(g),
                             genes=",".join(g.gene.astype(str)[:40])))
    R = pd.DataFrame(rows).sort_values("kb", ascending=False)
    B = pd.concat(binrows, ignore_index=True)
    R.to_csv(f"{OUT}/pg_dropout_regions.csv", index=False)
    B.to_csv(f"{OUT}/pg_bin_counts.csv.gz", index=False)
    tot = R.kb.sum()
    print(f"\n{len(R):,} dropout regions, {tot/1e3:.2f} Mb total "
          f"({100*tot*1e3/119.7e6:.2f}% of the genome), {int(R.n_genes.sum()):,} genes")
    print("\nsize distribution (kb):")
    print(R.kb.describe(percentiles=[.5, .9, .99]).round(1).to_string())
    print("\n20 largest:")
    print(R.head(20)[["chrom", "start", "end", "kb", "n_cactus", "n_genes"]].to_string(index=False))
    print(f"\nwrote {OUT}/pg_dropout_regions.csv, pg_bin_counts.csv.gz")


if __name__ == "__main__":
    main()
