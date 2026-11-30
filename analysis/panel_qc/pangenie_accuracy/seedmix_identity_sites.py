#!/usr/bin/env python
"""Which version of a founder was actually sown? Site selection for the seed-mix test.

For founders whose assembly and short reads disagree (7164, 6939; plus 9940, 9992 without
short reads), the GrENE-Net SNP panel cannot arbitrate -- it was called from the same 1001 G
resequencing as the short reads. The seed-mix pool sequencing (SEEDMIX_S1-S8, reads of the
actual sown seed mix) is independent. Two sets of diagnostic SNPs per founder:

  asm    SNPs the founder's ASSEMBLY carries and no other of the 135 assemblies does
         (production-panel carriers <= 1), where the short-read version (GrENE-Net genotype)
         is not ALT
  reads  SNPs the founder's SHORT-READ version (GrENE-Net, hom ALT) carries and no other
         GrENE-Net accession does (hom or het), where its assembly is not ALT

Only clean sites: no other graph bubble within +-15 bp (the SNP's own bubble must be a plain
1-bp SNP bubble), no N in the reference window. Up to MAX_SITES per set.

For every site, three central 31-mers are written: REF, ALT, and a THIRD base no one carries
(the noise floor). Counting them in the seed-mix reads (jellyfish) gives, per founder and set,
ALT / (ALT + REF): the sown version should sit near its seed share, the other near the floor.

Out: seedmix_identity/sites.csv, seedmix_identity/query_kmers.fa
env: kmate. ~10 min.
"""
import os
import subprocess
import sys
import numpy as np
import pandas as pd
import pysam

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from score_loo_arch3 import ARCH3, BCF, CACHE, stream          # noqa: E402

OUT = f"{HERE}/seedmix_identity"
REF_FA = "/global/scratch/users/tbellg/pang/pang_1001gplus/20260209_Exposito-Alonso/chr_only/TAIR10.chr.fa"
Z = "/global/scratch/projects/fc_moilab/projects/grenenet-phase1/zenodo/greneNet_final_v1.1"
P = "/global/scratch/projects/fc_moilab/tbellg/kmate"
FOUNDERS = ["7164", "6939", "9940", "9992",          # disputed
            "10002", "765", "6911",                  # verified controls
            "9606", "7298", "5772", "9947"]          # elevated / assemblies already dropped
K, FLANK, MAX_SITES = 31, 15, 20000
rng = np.random.default_rng(0)
COMP = str.maketrans("ACGT", "TGCA")


def canon(k: str) -> str:
    rc = k.translate(COMP)[::-1]
    return min(k, rc)


def main():
    os.makedirs(OUT, exist_ok=True)
    fa = pysam.FastaFile(REF_FA)
    m = pd.read_csv(f"{P}/data/sv_panel_to_accession_id.tsv", sep="\t", dtype=str)
    eco2asm = {e: a for a, e in zip(m.Assembly_ID, m.Accession_ID)}
    fam = pd.read_csv(Z + ".fam", sep=r"\s+", header=None)[0].astype(str).tolist()
    bim = pd.read_csv(Z + ".bim", sep="\t", header=None, names=["chr", "id", "cm", "pos", "a1", "a2"])
    nb = (len(fam) + 3) // 4
    bed = np.fromfile(Z + ".bed", dtype=np.uint8, offset=3).reshape(len(bim), nb)
    LUT = np.array([[{0: 2, 1: -1, 2: 1, 3: 0}[(x >> (2 * k)) & 3] for k in range(4)] for x in range(256)],
                   dtype=np.int8)
    rows = []
    for c in range(1, 6):
        ch = f"Chr{c}"
        # bubbles: start, end of every multi-allelic graph record
        bs, be = [], []
        for p, r in stream(["-f", "%POS\t%REF\n", f"{ARCH3}/chr{c}/chr{c}_135_annotated.sorted.vcf.gz"]):
            bs.append(int(p)); be.append(int(p) + len(r) - 1)
        bs, be = np.array(bs), np.array(be)
        one_bp = set(bs[bs == be].tolist())               # plain 1-bp (SNP) bubbles, by start
        bs_s, be_s = np.sort(bs), np.sort(be)

        def n_bubbles(lo, hi):                            # bubbles overlapping [lo, hi]
            return int(np.searchsorted(bs_s, hi, "right") - np.searchsorted(be_s, lo, "left"))

        # dict(...) materialises each array once -- indexing a lazy NpzFile inside a loop
        # re-decompresses the whole array on every access
        S = dict(np.load(f"{CACHE}/snps_chr{c}.npz")); I = dict(np.load(f"{CACHE}/identity_chr{c}.npz"))
        R = dict(np.load(f"{CACHE}/records_chr{c}.npz"))
        asm_cols = list(I["samples"]); G135 = I["G"]
        ncar = R["n_carriers"][S["idx"]]
        n_alt_asm = (G135 == 1).sum(1)
        # GrENE-Net genotypes on this chromosome, oriented on the TAIR10 base
        b = bim[bim.chr == c].reset_index()
        D = LUT[bed[b["index"].values]].reshape(len(b), -1)[:, :len(fam)]   # A1 dose
        refb = np.array([fa.fetch(ch, int(p) - 1, int(p)).upper() for p in b.pos.values])
        a1r, a2r = b.a1.values == refb, b.a2.values == refb
        alt_allele = np.where(a2r, b.a1.values, np.where(a1r, b.a2.values, ""))
        alt_dose = np.where(a2r[:, None], D, np.where(a1r[:, None], np.where(D >= 0, 2 - D, -1), -1))
        gn_carriers = (alt_dose >= 1).sum(1)
        cat_key = {(int(p), a): i for i, (p, a) in enumerate(zip(S["pos"], S["alt"]))}
        gnmap = {int(p): k for k, p in enumerate(b.pos.values)}
        for eco in FOUNDERS:
            asm = eco2asm[eco]; ja = asm_cols.index(asm); jg = fam.index(eco)
            # assembly-private: only this assembly carries it; short-read version not ALT
            cand = np.where((G135[:, ja] == 1) & (n_alt_asm == 1) & (ncar <= 1))[0]
            for i in cand:
                p = int(S["pos"][i]); k = gnmap.get(p)
                if k is not None and alt_allele[k] == S["alt"][i] and alt_dose[k, jg] >= 1:
                    continue
                rows.append(dict(founder=eco, set="asm", chrom=ch, pos=p, ref=S["ref"][i], alt=S["alt"][i]))
            # short-read-private: GrENE-Net hom ALT only in this accession; assembly not ALT
            sel = np.where((alt_dose[:, jg] == 2) & (gn_carriers == 1) & (alt_allele != ""))[0]
            for k in sel:
                p = int(b.pos.values[k]); i = cat_key.get((p, alt_allele[k]))
                if i is not None and G135[i, ja] == 1:
                    continue
                rows.append(dict(founder=eco, set="reads", chrom=ch, pos=p, ref=refb[k], alt=alt_allele[k]))
        print(f"{ch}: {len(rows):,} candidate rows so far", flush=True)
        # flank filter (needs bubbles of this chrom)
        for r in rows:
            if r["chrom"] != ch or "ok" in r:
                continue
            lo, hi = r["pos"] - FLANK, r["pos"] + FLANK
            nbub = n_bubbles(lo, hi)
            own = int(r["pos"] in one_bp)                             # the SNP's own 1-bp bubble
            win = fa.fetch(ch, lo - 1, hi).upper()
            r["ok"] = (nbub - own == 0) and ("N" not in win) and len(win) == K and win[FLANK] == r["ref"]
            r["win"] = win
    D = pd.DataFrame(rows)
    D = D[D.ok].drop(columns="ok")
    D = D.sample(frac=1, random_state=0).groupby(["founder", "set"]).head(MAX_SITES).reset_index(drop=True)
    D["third"] = [next(x for x in "ACGT" if x not in (r, a)) for r, a in zip(D.ref, D.alt)]
    kmers = {}
    for allele in ("ref", "alt", "third"):
        D[f"k_{allele}"] = [canon(w[:FLANK] + x + w[FLANK + 1:]) for w, x in zip(D.win, D[allele])]
        kmers.update({k: 1 for k in D[f"k_{allele}"]})
    D.drop(columns="win").to_csv(f"{OUT}/sites.csv", index=False)
    with open(f"{OUT}/query_kmers.fa", "w") as fh:
        for n, k in enumerate(kmers):
            fh.write(f">{n}\n{k}\n")
    print(D.groupby(["founder", "set"]).size().unstack().to_string())
    print(f"{len(kmers):,} distinct query k-mers")


if __name__ == "__main__":
    main()
