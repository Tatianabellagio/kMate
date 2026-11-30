#!/usr/bin/env python
"""Prepare the test of a pangenome-derived TE library against our curated one.

Library: Kang et al. 2023 (Nat Commun 14:6259) pan-TE library, panEDTA over 32 A. thaliana assemblies seeded
with the RepBase Arabidopsis repeats; Figshare 21673895, file panEDTA.TElib.fasta, CC BY 4.0, 780 sequences.
504 carry RepBase/TAIR-style names (a de-duplicated subset of what our combined TAIR10 + RepBase library
already holds); 276 are EDTA de novo families (`TE_########...`). Only those 276 can add anything, so only
they are used: written to telib/kang2023/kang_denovo.lib.

Query: the sequence of every passing SV event (the burden model's 18,418), as classified -- the ALT of an
insertion, the REF of a deletion, of the event's representative (first) record, from sv_sites.vcf. One
FASTA per chromosome, IDs `{chrom}_{rec}` as everywhere else.

Masked by `_submit_kang_lib.sh` (RepeatMasker -s, GraffiTE container, same protocol as the classification),
compared by `_kang_lib_compare.py`. Env: basic.
"""
import os
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SA = f"{HERE}/results/sv_adaptive"
T = "/global/scratch/projects/fc_moilab/tbellg/kmate/telib"
OUT = f"{SA}/kang_lib_test"


def main():
    os.makedirs(OUT, exist_ok=True)
    n = 0; keep = False
    with open(f"{T}/kang2023/panEDTA.TElib.fasta") as fh, open(f"{T}/kang2023/kang_denovo.lib", "w") as o:
        for line in fh:
            if line[0] == ">":
                keep = line[1:].startswith("TE_"); n += keep
            if keep:
                o.write(line)
    print(f"de novo families written: {n}")
    C = pd.read_csv(f"{SA}/sv_event_catalog.csv", usecols=["key", "passes"])
    want = set(C[C.passes].key.str.replace("|", "_", regex=False))
    fhs = {}; got = 0
    for line in open(f"{SA}/graffite/sv_sites.vcf"):
        if line[0] == "#":
            continue
        c, p, i, r, a = line.split("\t", 5)[:5]
        if i not in want:
            continue
        if c not in fhs:
            os.makedirs(f"{OUT}/{c}", exist_ok=True); fhs[c] = open(f"{OUT}/{c}/query.fa", "w")
        fhs[c].write(f">{i}\n{a if len(a) > len(r) else r}\n"); got += 1
    for f in fhs.values():
        f.close()
    assert got == len(want), (got, len(want))
    print(f"query sequences: {got:,} passing events -> {OUT}/<chrom>/query.fa")


if __name__ == "__main__":
    main()
