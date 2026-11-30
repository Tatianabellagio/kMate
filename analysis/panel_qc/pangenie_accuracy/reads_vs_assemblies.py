#!/usr/bin/env python
# NOTE: complements identity_check.py (another session: assembly vs every GrENE-Net accession).
# This one: the founder's SHORT READS vs every one of the 135 assemblies.
"""Are a founder's short reads and its long-read assembly the same individual?

Accuracy must only be scored on founders whose reads and assembly are the same plant line;
otherwise a labelling problem is charged to the genotyper. The test compares the founder's
short-read genotypes with EVERY one of the 135 assemblies in the graph (SNP atomic
variants, arch3 catalog genotypes) and asks whether its own assembly is the best match,
with a clear gap to the next-closest accession. That is relative, so it does not select
on PanGenie accuracy: genotyping noise makes a sample look worse against everything, not
more like a different accession.

Short-read genotypes: the full-graph PanGenie run (`loo_genotyped/`), hom calls only
(het masked), GQ >= 20 -- the founder's haplotype is in that graph, which makes a true
match maximally sharp.

Discordance vs assembly a = share of SNPs where the two disagree, among SNPs where either
carries the ALT and both are called (nRD with haploid truth).

usage:
  reads_vs_assemblies.py prepare <chrom>      # cache SNP genotypes of the 135 assemblies
  reads_vs_assemblies.py score <ecotype> <vcf> # -> identity/<ecotype>.csv (disc vs each assembly)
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
from score_loo_arch3 import ARCH3, BCF, CACHE, GQ_MIN, pg_doses, stream   # noqa: E402
import subprocess                                                         # noqa: E402


def prepare(c: int):
    """rows of the biallelic catalog that are SNPs (catalog order == atomic index) x 135 GTs."""
    f = f"{ARCH3}/chr{c}/chr{c}_135_annotated_biallelic.sorted.vcf.gz"
    samples = subprocess.run([BCF, "query", "-l", f], capture_output=True, text=True, check=True).stdout.split()
    idx, G = [], []
    for i, (ref, alt, gts) in enumerate(stream(["-f", "%REF\t%ALT\t[%GT,]\n", f])):
        if len(ref) == 1 and len(alt) == 1:
            g = np.array(gts.rstrip(",").split(","))
            idx.append(i)
            G.append(np.where(g == "1", 1, np.where(g == "0", 0, -1)).astype(np.int8))
    np.savez_compressed(f"{CACHE}/identity_chr{c}.npz", idx=np.array(idx), G=np.vstack(G),
                        samples=np.array(samples))
    print(f"Chr{c}: {len(idx):,} SNP atomic variants x {len(samples)} assemblies", flush=True)


def score(eco: str, vcf: str):
    os.makedirs(f"{HERE}/identity", exist_ok=True)
    nr = disc = None
    for c in range(1, 6):
        with open(f"{CACHE}/chr{c}.pkl", "rb") as fh:
            K = pickle.load(fh)
        Z = np.load(f"{CACHE}/identity_chr{c}.npz")
        dose, gq, _ = pg_doses(c, vcf, K["amap"], len(K["cls"]))
        d, q = dose[Z["idx"]], gq[Z["idx"]]
        ok = ((d == 0) | (d == 2)) & (q >= GQ_MIN)
        alt = (d == 2)[ok][:, None]
        T = Z["G"][ok]
        called = T >= 0
        either = called & (alt | (T == 1))
        n1 = either.sum(0); d1 = (either & (alt != (T == 1))).sum(0)
        nr = n1 if nr is None else nr + n1
        disc = d1 if disc is None else disc + d1
        samples = Z["samples"]
        print(f"  {eco} Chr{c}", flush=True)
    pd.DataFrame(dict(ecotype=eco, assembly=samples, nr=nr, disc=disc, nRD=disc / np.maximum(nr, 1))) \
        .to_csv(f"{HERE}/identity/{eco}.csv", index=False)


if __name__ == "__main__":
    if sys.argv[1] == "prepare":
        prepare(int(sys.argv[2]))
    else:
        score(sys.argv[2], sys.argv[3])
