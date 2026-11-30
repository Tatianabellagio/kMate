#!/usr/bin/env python
"""Same plants, two short-read pipelines: PanGenie vs the classical GrENE-Net SNP panel.

For each assembly founder, three genotypings of the same plant line:
  truth      its own long-read assembly (cactus side, arch3 catalog SNP records)
  PanGenie   short reads, founder REMOVED from the graph (true leave-one-out), production QC
  classical  the old GrENE-Net phase-1 panel: reads aligned to TAIR10, SNPs called, Beagle-
             imputed (no missing genotypes); its own catalog of 3.2 M SNP sites
Both are scored against the same truth, on the same plant. Heterozygous calls -> missing in
both (inbred lines), as in production.

Reported per founder, for filter in {none, baseline (production record: >= 2 carriers,
call rate >= 50%)}:
  shared sites   catalog SNPs that BOTH pipelines genotype -> precision, recall, nRD, missing for
                 each (the head-to-head on equal footing)
  completeness   over every SNP the assembly carries: share each pipeline calls correctly (the
                 classical pipeline is limited to its catalog, PanGenie to the graph)
  classical-only calls  carrier calls at GrENE-Net sites that no assembly in the graph carries
                 (no catalog record): likely false, but not verifiable against the graph

Out: classical/<ecotype>.csv
usage: classical_vs_pangenie.py prepare <chrom>   (catalog SNP alleles -> cache)
       classical_vs_pangenie.py score <ecotype>
env: kmate.
"""
from __future__ import annotations
import os
import pickle
import sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from score_loo_arch3 import ARCH3, CACHE, GQ_MIN, filter_masks, pg_doses, stream   # noqa: E402

Z = "/global/scratch/projects/fc_moilab/projects/grenenet-phase1/zenodo/greneNet_final_v1.1"
PG = "/global/scratch/projects/fc_moilab/tbellg/kmate/panel/pangenie_genotyping/data/trueloo_genotyped"
REF_FA = "/global/scratch/users/tbellg/pang/pang_1001gplus/20260209_Exposito-Alonso/chr_only/TAIR10.chr.fa"


def prepare(c: int):
    idx, pos, ref, alt = [], [], [], []
    for i, (p, r, a) in enumerate(stream(["-f", "%POS\t%REF\t%ALT\n",
                                          f"{ARCH3}/chr{c}/chr{c}_135_annotated_biallelic.sorted.vcf.gz"])):
        if len(r) == 1 and len(a) == 1:
            idx.append(i); pos.append(int(p)); ref.append(r); alt.append(a)
    np.savez_compressed(f"{CACHE}/snps_chr{c}.npz", idx=np.array(idx), pos=np.array(pos),
                        ref=np.array(ref), alt=np.array(alt))
    print(f"Chr{c}: {len(idx):,} catalog SNPs", flush=True)


def grenenet_column(sample: str):
    """bim table + this sample's A1 dose (0/1/2, -1 missing), read without loading the matrix."""
    fam = pd.read_csv(Z + ".fam", sep=r"\s+", header=None)[0].astype(str).tolist()
    j = fam.index(sample)
    bim = pd.read_csv(Z + ".bim", sep="\t", header=None, names=["chr", "id", "cm", "pos", "a1", "a2"])
    nb = (len(fam) + 3) // 4
    raw = np.fromfile(Z + ".bed", dtype=np.uint8, offset=3).reshape(len(bim), nb)[:, j // 4]
    code = (raw >> (2 * (j % 4))) & 3
    bim["d1"] = np.array([2, -1, 1, 0], dtype=np.int8)[code]          # PLINK: 00 hom A1, 01 miss, 10 het, 11 hom A2
    return bim


def score(eco: str):
    global FA
    import pysam
    FA = pysam.FastaFile(REF_FA)
    os.makedirs(f"{HERE}/classical", exist_ok=True)
    bim = grenenet_column(eco)
    rows = []
    for c in range(1, 6):
        with open(f"{CACHE}/chr{c}.pkl", "rb") as fh:
            K = pickle.load(fh)
        S = np.load(f"{CACHE}/snps_chr{c}.npz")
        t_all = K["truth"][:, K["samples"].index(eco)]
        raw, gq, _ = pg_doses(c, f"{PG}/{eco}_genotyping.vcf.gz", K["amap"], len(K["cls"]))
        pgd = np.where(raw == 1, -1, raw); pgd = np.where((gq < GQ_MIN) & (pgd >= 0), -1, pgd)
        FM = filter_masks(c)
        b = bim[bim.chr == c]
        bkey = dict(zip(b.pos.values, range(len(b))))
        # classical genotype at each catalog SNP, as ALT dose on the catalog allele
        gn = np.full(len(S["idx"]), -9, dtype=np.int8)                 # -9 = no GrENE-Net site
        bi = np.array([bkey.get(p, -1) for p in S["pos"]])
        has = bi >= 0
        a1 = np.where(has, b.a1.values[np.clip(bi, 0, None)], ""); a2 = np.where(has, b.a2.values[np.clip(bi, 0, None)], "")
        d1 = np.where(has, b.d1.values[np.clip(bi, 0, None)], -1)
        fwd = has & (a1 == S["alt"]) & (a2 == S["ref"]); rev = has & (a1 == S["ref"]) & (a2 == S["alt"])
        alt_d = np.where(fwd, d1, np.where(rev, np.where(d1 >= 0, 2 - d1, -1), -1))
        gn[fwd | rev] = np.where(alt_d[fwd | rev] == 1, -1, alt_d[fwd | rev])  # het -> missing
        matched_bim = set(bi[fwd | rev].tolist())
        t, p = t_all[S["idx"]], pgd[S["idx"]]
        for fl in ("none", "baseline"):
            keep = (t >= 0) & FM[fl][S["idx"]]
            shared = keep & (gn != -9) & (p != -9)
            r = dict(ecotype=eco, chrom=c, filter=fl, truth_snps=int((keep & (t == 1)).sum()),
                     shared_sites=int(shared.sum()), shared_truth=int((shared & (t == 1)).sum()))
            for name, d in (("pangenie", p), ("classical", gn)):
                s = shared
                r[f"{name}_tp"] = int((s & (t == 1) & (d == 2)).sum())
                r[f"{name}_fp"] = int((s & (t == 0) & (d == 2)).sum())
                r[f"{name}_ref"] = int((s & (t == 1) & (d == 0)).sum())
                r[f"{name}_missing"] = int((s & (d == -1)).sum())
                nonref = s & (d >= 0) & ((t == 1) | (d == 2))
                r[f"{name}_nr"] = int(nonref.sum()); r[f"{name}_nrd"] = int((nonref & (d != 2 * t)).sum())
                r[f"{name}_complete"] = int((keep & (t == 1) & (d == 2)).sum())   # over ALL truth SNPs
            if fl == "none":
                # classical ALT calls at GrENE-Net sites with no catalog record (no assembly carries a
                # variant there). PLINK allele order is NOT a reliable REF/ALT (A1 = ALT at only ~92%
                # of matched sites), so the TAIR10 base decides which allele is the reference.
                unm = np.ones(len(b), bool); unm[list(matched_bim)] = False
                refb = np.array([FA.fetch(f"Chr{c}", int(p) - 1, int(p)).upper() for p in b.pos.values])
                a1r, a2r = b.a1.values == refb, b.a2.values == refb
                alt_hom = np.where(a2r, b.d1.values == 2, np.where(a1r, b.d1.values == 0, False))
                r["classical_alt_calls"] = int(alt_hom.sum())
                r["classical_offgraph_alt"] = int((unm & alt_hom).sum())
                r["classical_sites_no_ref_allele"] = int((~a1r & ~a2r).sum())
            rows.append(r)
        print(f"  {eco} Chr{c}", flush=True)
    pd.DataFrame(rows).to_csv(f"{HERE}/classical/{eco}.csv", index=False)


if __name__ == "__main__":
    if sys.argv[1] == "prepare":
        prepare(int(sys.argv[2]))
    else:
        score(sys.argv[2])
