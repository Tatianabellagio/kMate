#!/usr/bin/env python3
"""Private alleles per assembly in the pang_135 graph VCF.

For every record of pang_1001gplus_all.vcf.gz (135 haploid assemblies, multi-allelic bubbles) and every ALT allele,
count the assemblies that carry it; an allele carried by exactly one assembly is private to it. Also counts, per
assembly, the records whose INFO/CONFLICT names it (more than one conflicting path through the bubble). Missing
genotypes are not carriers.

Output (tsv, one row per assembly, all five chromosomes summed): graph_name, private_alleles, conflict_records,
called_records, and the per-chromosome private counts. A summary of the private counts (median, the 1001G+ and pang_69
subsets; graph names that are all digits are counted as 1001G+) and the top 10 with their ratio to the 1001G+ median
are printed to stdout. Also runs on a renamed subset VCF (then all samples count as one set).

Usage: python private_alleles_per_assembly.py --vcf <graph.vcf.gz> --out <tsv>     env: kmate (bcftools on PATH or --bcftools)
"""
import argparse
import subprocess
import statistics
from concurrent.futures import ProcessPoolExecutor

CHROMS = ["Chr1", "Chr2", "Chr3", "Chr4", "Chr5"]


def samples(bcf, vcf):
    return subprocess.run([bcf, "query", "-l", vcf], capture_output=True, text=True, check=True).stdout.split()


def one_chrom(args):
    bcf, vcf, chrom, n = args
    priv = [0] * n
    conf = [0] * n
    called = [0] * n
    names = samples(bcf, vcf)
    idx = {s: i for i, s in enumerate(names)}
    p = subprocess.Popen([bcf, "query", "-r", chrom, "-f", "%CONFLICT[\t%GT]\n", vcf], stdout=subprocess.PIPE, text=True,
                         bufsize=1 << 20)
    for line in p.stdout:
        f = line.rstrip("\n").split("\t")
        if f[0] != ".":
            for s in f[0].split(","):
                if s in idx:
                    conf[idx[s]] += 1
        carriers = {}
        for i, g in enumerate(f[1:]):
            if g == "." or g == "":
                continue
            called[i] += 1
            if g != "0":
                carriers.setdefault(g, []).append(i)
        for a, who in carriers.items():
            if len(who) == 1:
                priv[who[0]] += 1
    if p.wait() != 0:
        raise RuntimeError(f"bcftools query failed on {chrom}")
    return chrom, priv, conf, called


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--bcftools", default="bcftools")
    a = ap.parse_args()
    names = samples(a.bcftools, a.vcf)
    n = len(names)
    with ProcessPoolExecutor(5) as ex:
        res = {c: (p, q, r) for c, p, q, r in ex.map(one_chrom, [(a.bcftools, a.vcf, c, n) for c in CHROMS])}
    tot = [sum(res[c][0][i] for c in CHROMS) for i in range(n)]
    conf = [sum(res[c][1][i] for c in CHROMS) for i in range(n)]
    called = [sum(res[c][2][i] for c in CHROMS) for i in range(n)]
    with open(a.out, "w") as o:
        o.write("graph_name\tprivate_alleles\tconflict_records\tcalled_records\t" + "\t".join(f"private_{c}" for c in CHROMS) + "\n")
        for i, s in enumerate(names):
            o.write(f"{s}\t{tot[i]}\t{conf[i]}\t{called[i]}\t" + "\t".join(str(res[c][0][i]) for c in CHROMS) + "\n")
    g1001 = [i for i, s in enumerate(names) if s.isdigit()]
    p69 = [i for i, s in enumerate(names) if not s.isdigit() and s != "TAIR10"]
    for lab, sub in (("all", list(range(n))), ("1001G+ (82)", g1001), ("pang_69 (53)", p69)):
        v = [tot[i] for i in sub]
        if not v:
            continue
        print(f"{lab}: n={len(v)} median={statistics.median(v):.0f} min={min(v)} max={max(v)}")
    med = statistics.median([tot[i] for i in (g1001 or range(n))])
    print("top 10 by private alleles (ratio to the 1001G+ median):")
    for i in sorted(range(n), key=lambda i: -tot[i])[:10]:
        print(f"  {names[i]}\t{tot[i]}\t{tot[i] / med:.2f}x\tconflict={conf[i]}")
    for s in ("101003", "100852", "100954"):
        if s in names:
            i = names.index(s)
            print(f"{s}: private={tot[i]} ({tot[i] / med:.2f}x 1001G+ median) conflict={conf[i]} called={called[i]}")


if __name__ == "__main__":
    main()
