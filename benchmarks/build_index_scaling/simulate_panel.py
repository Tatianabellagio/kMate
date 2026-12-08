"""Synthetic two-haplotype panel at the scale of kMate issue #15.

Issue #15 (Leptosiphon parviflorus, hap2 vs hap1): 2.197 Gbp over 709 sequences,
10,522,272 records clustering into 4,644,674 bubbles (2.3 records per bubble at
k = 31). This writes a reference FASTA and a haploid two-sample VCF (hap1 = all
REF, hap2 = ALT at every record, as the issue's Snakemake panel rule does) with
the same totals, so `kmate build-index` can be timed at that size without the
real data.

What is matched: genome size, sequence count, record count, records per bubble
(records closer than k - 1 bp share a bubble), no overlapping records. What is
assumed: the variant-type mix (SNP / short indel / SV), and a repeat fraction
(copies of a few hundred random "families" at ~5% divergence) so that some
k-mers occur more than once genome-wide, as in a real genome. `--scale`
shrinks genome and record counts together (sequence count scales too, min 1).

Usage:
  python simulate_panel.py --out DIR [--scale 1.0] [--seed 1]
Writes DIR/ref.fa(.fai) and DIR/panel.vcf.gz(.tbi); needs samtools, bgzip, tabix.
"""
from __future__ import annotations
import argparse
import os
import subprocess
import numpy as np

GENOME_BP = 2_197_000_000
N_SEQS = 709
N_RECORDS = 10_522_272
RECORDS_PER_BUBBLE = 10_522_272 / 4_644_674      # 2.265
K = 31
# assumed type mix (fractions of records) and length ranges
P_SNP, P_INDEL = 0.80, 0.18                      # remainder: SVs
INDEL_LEN = (1, 50)
SV_LEN = (51, 10_000)
REPEAT_FRAC = 0.15
ACGT = np.frombuffer(b"ACGT", dtype=np.uint8)


def contig_lengths(rng, total, n):
    w = rng.lognormal(0.0, 1.2, n)
    L = np.maximum((w / w.sum() * total).astype(np.int64), 200_000)
    L[np.argmax(L)] += total - L.sum()
    return L


def make_sequence(rng, n, fams):
    seq = ACGT[rng.integers(0, 4, n, dtype=np.uint8)]
    covered, target = 0, int(REPEAT_FRAC * n)
    while covered < target:
        f = fams[rng.integers(len(fams))]
        if len(f) >= n:
            break
        p = int(rng.integers(0, n - len(f)))
        cp = f.copy()
        mut = rng.random(len(cp)) < 0.05
        cp[mut] = ACGT[rng.integers(0, 4, int(mut.sum()), dtype=np.uint8)]
        seq[p:p + len(cp)] = cp
        covered += len(cp)
    return seq


def variants_for_contig(rng, seq, n_rec):
    """Positions in clusters (gaps < k-1 inside a bubble, >= k-1 between), no overlaps."""
    L = len(seq)
    n_bub = max(1, int(round(n_rec / RECORDS_PER_BUBBLE)))
    sizes = rng.geometric(1.0 / RECORDS_PER_BUBBLE, n_bub)
    starts = np.unique(rng.integers(K + 1, L - 20_000, n_bub))
    out = []                       # (pos0, ref, alt)
    prev_end = 0
    for s, m in zip(starts, sizes):
        p = max(int(s), prev_end + K)              # new bubble: gap >= k-1 from the last record
        for j in range(m):
            if p >= L - 20_000:
                break
            u = rng.random()
            if u < P_SNP:
                ref = seq[p:p + 1]
                alt = ACGT[(np.searchsorted(ACGT, ref[0]) + rng.integers(1, 4)) % 4:][:1]
            else:
                ln = int(rng.integers(*INDEL_LEN)) if u < P_SNP + P_INDEL else \
                    int(np.exp(rng.uniform(np.log(SV_LEN[0]), np.log(SV_LEN[1]))))
                if rng.random() < 0.5:             # deletion
                    ref = seq[p:p + ln + 1]
                    alt = seq[p:p + 1]
                else:                              # insertion
                    ref = seq[p:p + 1]
                    alt = np.concatenate([ref, ACGT[rng.integers(0, 4, ln, dtype=np.uint8)]])
            out.append((p, ref.tobytes().decode(), alt.tobytes().decode()))
            end = p + len(ref)
            prev_end = end
            p = end + int(rng.integers(1, K - 1))  # next record of the same bubble: gap 1..k-2
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--scale", type=float, default=1.0)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    os.makedirs(a.out, exist_ok=True)
    total = int(GENOME_BP * a.scale)
    n = max(1, int(round(N_SEQS * a.scale)))
    lens = contig_lengths(rng, total, n)
    fams = [ACGT[rng.integers(0, 4, int(x), dtype=np.uint8)]
            for x in rng.integers(300, 8_000, 300)]
    rec_per_bp = N_RECORDS / GENOME_BP
    fa_path = os.path.join(a.out, "ref.fa")
    vcf_path = os.path.join(a.out, "panel.vcf")
    n_rec = 0
    with open(fa_path, "w") as fa, open(vcf_path, "w") as vcf:
        vcf.write("##fileformat=VCFv4.2\n")
        vcf.write('##FILTER=<ID=PASS,Description="All filters passed">\n')
        for i, L in enumerate(lens):
            vcf.write(f"##contig=<ID=seq{i:04d},length={L}>\n")
        vcf.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        vcf.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\thap1\thap2\n")
        for i, L in enumerate(lens):
            name = f"seq{i:04d}"
            seq = make_sequence(rng, int(L), fams)
            fa.write(f">{name}\n")
            b = seq.tobytes()
            for j in range(0, len(b), 80):
                fa.write(b[j:j + 80].decode())
                fa.write("\n")
            recs = variants_for_contig(rng, seq, int(round(L * rec_per_bp)))
            vcf.writelines(f"{name}\t{p + 1}\t.\t{r}\t{al}\t60\tPASS\t.\tGT\t0\t1\n"
                           for p, r, al in recs)
            n_rec += len(recs)
            print(f"{name}: {L:,} bp, {len(recs):,} records", flush=True)
    subprocess.run(["samtools", "faidx", fa_path], check=True)
    subprocess.run(["bgzip", "-f", vcf_path], check=True)
    subprocess.run(["tabix", "-f", "-p", "vcf", vcf_path + ".gz"], check=True)
    print(f"total: {lens.sum():,} bp in {n} sequences, {n_rec:,} records")


if __name__ == "__main__":
    main()
