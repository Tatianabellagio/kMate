#!/usr/bin/env python
"""The same PanGenie leave-one-out check against the OTHER yardstick, before and after QC.

`loo_qc_stages.py` scores the LOO founders against their own long-read assembly. This scores
the same founders' same PanGenie calls against the **GrENE-Net 231-founder SNP panel** — an
independent short-read genotyping of the same accessions — at the same three QC stages
(raw / het-masked / het + GQ>=20).

Why both yardsticks are needed: the assembly is the better truth but exists for only these
founders and can itself be mislabelled (five LOO founders are poor against their assembly and
fine against GrENE-Net -- see the pangenie_accuracy notebook). GrENE-Net covers SNPs only and
is Beagle-imputed, so it is an independent *genotyping*, not an independent *calling* at every
site. Agreement of the two is what makes the accuracy estimate trustworthy.

SNP records only (GrENE-Net carries no SVs), matched on (chrom, pos) with an explicit
REF/ALT-to-A1/A2 allele check, so a strand/allele mismatch is dropped rather than counted as a
discordance.

env: kmate. Compute node, ~1 h for 75 founders.
"""
from __future__ import annotations
import glob
import os
import subprocess
import sys
import numpy as np
import pandas as pd

BCF = "/global/home/users/tbellg/miniforge3/envs/kmate/bin/bcftools"
PROJ = "/global/scratch/projects/fc_moilab/tbellg/kmate"
VCF = f"{PROJ}/panel/pangenie_genotyping/data/loo_genotyped"
Z = "/global/scratch/projects/fc_moilab/projects/grenenet-phase1/zenodo/greneNet_final_v1.1"
HERE = os.path.dirname(os.path.abspath(__file__))
GQ_MIN = 20


def load_grenenet():
    """(pos_index per chrom, A1, A2, genotype matrix as A1 dosage int8 with -1 missing)."""
    fam = pd.read_csv(Z + ".fam", sep=r"\s+", header=None)[0].astype(str).to_numpy()
    bim = pd.read_csv(Z + ".bim", sep="\t", header=None,
                      names=["chr", "id", "cm", "pos", "a1", "a2"])
    n_snp, n_s = len(bim), len(fam)
    nb = (n_s + 3) // 4
    lut = np.array([[{0: 2, 1: -1, 2: 1, 3: 0}[(b >> (2 * k)) & 3] for k in range(4)]
                    for b in range(256)], dtype=np.int8)
    G = np.empty((n_snp, n_s), dtype=np.int8)
    with open(Z + ".bed", "rb") as fh:
        assert fh.read(3)[:2] == b"\x6c\x1b", "not a PLINK bed"
        for i in range(n_snp):
            G[i] = lut[np.frombuffer(fh.read(nb), dtype=np.uint8)].ravel()[:n_s]
    key = {}
    for c in range(1, 6):
        m = bim["chr"].values == c
        key[f"Chr{c}"] = dict(zip(bim.pos.values[m], np.where(m)[0]))
    return fam, bim.a1.values, bim.a2.values, G, key


def score(acc: str, samp_col: int, A1, A2, G, key, keep=None) -> list[dict]:
    """keep: optional {chrom: set((pos, ref, alt))} of production SNP records that pass a filter;
    when given, every stage is also scored on those sites only (rows with filter="baseline")."""
    p = subprocess.Popen(
        [BCF, "query", "-f", "%CHROM\t%POS\t%REF\t%ALT[\t%GT\t%GQ]\n", f"{VCF}/{acc}_genotyping.vcf.gz"],
        stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    FL = ("none",) if keep is None else ("none", "baseline")
    st = {(f, s): dict(n=0, conc=0, nr=0, nrd=0) for f in FL for s in ("raw", "het", "gq")}
    n_seen = n_allele_mismatch = 0
    for line in p.stdout:
        c, pos, ref, alt, gt, gq = line.rstrip("\n").split("\t")
        if len(ref) != 1 or len(alt) != 1 or "," in alt:
            continue
        row = key.get(c, {}).get(int(pos))
        if row is None:
            continue
        a1, a2 = A1[row], A2[row]
        d1 = G[row, samp_col]
        if d1 < 0:
            continue
        if a1 == alt:
            truth = int(d1)
        elif a2 == alt:
            truth = int(2 - d1)
        else:
            n_allele_mismatch += 1
            continue
        g = gt.replace("|", "/")
        if g in ("./.", "."):
            continue
        pgd = sum(1 for x in g.split("/") if x not in ("0", "."))
        gqv = int(gq) if gq not in (".", "") else -1
        n_seen += 1
        m = int(truth == pgd)
        nonref = (truth > 0 or pgd > 0)
        passes = keep is not None and (int(pos), ref, alt) in keep.get(c, ())
        for (f, s), ok in (((f, s), ok and (f == "none" or passes)) for f in FL
                           for s, ok in (("raw", True), ("het", pgd != 1), ("gq", pgd != 1 and gqv >= GQ_MIN))):
            if not ok:
                continue
            d_ = st[(f, s)]
            d_["n"] += 1; d_["conc"] += m
            if nonref:
                d_["nr"] += 1; d_["nrd"] += (1 - m)
    p.stdout.close(); p.wait()
    out = []
    for (f, s), d in st.items():
        r = dict(acc=acc, stage=s, n=d["n"], GC=d["conc"] / max(d["n"], 1),
                 nRD=d["nrd"] / max(d["nr"], 1), kept=d["n"] / max(st[(f, "raw")]["n"], 1),
                 allele_mismatch=n_allele_mismatch)
        if keep is not None:
            r["filter"] = f
        out.append(r)
    return out


def main():
    print("loading the GrENE-Net panel ...", flush=True)
    fam, A1, A2, G, key = load_grenenet()
    col = {s: i for i, s in enumerate(fam)}
    accs = sorted(os.path.basename(f).split("_genotyping")[0]
                  for f in glob.glob(f"{VCF}/*_genotyping.vcf.gz"))
    accs = [a for a in accs if a in col]
    if len(sys.argv) > 1:
        accs = accs[:int(sys.argv[1])]
    print(f"{len(accs)} LOO founders also in the GrENE-Net panel", flush=True)
    rows = []
    for i, a in enumerate(accs, 1):
        rows += score(a, col[a], A1, A2, G, key)
        print(f"  [{i}/{len(accs)}] {a}", flush=True)
    D = pd.DataFrame(rows)
    D.to_csv(f"{HERE}/loo_qc_stages_grenenet.csv", index=False)
    pd.set_option("display.width", 200)
    print("\nvs the GrENE-Net SNP panel, median over founders\n")
    print(D.groupby("stage")[["GC", "nRD", "kept", "n"]].median()
          .reindex(["raw", "het", "gq"]).round(4).to_string())
    print(f"\nwrote {HERE}/loo_qc_stages_grenenet.csv")


if __name__ == "__main__":
    main()
