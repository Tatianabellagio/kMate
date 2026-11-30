#!/usr/bin/env python
"""SyRI + plotsr on the GS-AOP locus: how the carrier haplotype is rearranged relative to Col-0, drawn so that inversions
and inverted duplications are visible (the panel graph and the tube map store the 22 kb event as an insertion, so its
internal orientation is invisible there).

Genomes, in plot order (each compared with the next): Col-0 (TAIR10), Gel-1 (alkenyl, Col-0 gene order), Ra-0 (event
carrier), Ler-1 (the +23,562 bp allele), Anz-0 (Caspian hydroxyalkyl, a different rearrangement). Sequences are the locus
cuts written by aop_locus_structure.py (scripts/out/fa/<asm>.locus.fa, Col-0 flank anchors, all in Col-0 orientation).
Pairs: minimap2 -ax asm5 --eqx, SyRI (-F B, --nosnp); plotsr with one marker per AOP1/2/3 copy (aop_copies.csv, >= 80% of
the gene). SyRI is designed for whole chromosomes; on a ~50-75 kb locus with paralogs (AOP1/2/3) its DUP / INVDP calls are
checked against the 1 kb window map (aop_windows.csv) before use.
Writes scripts/out/syri/ (BAM, SyRI output per pair) and 177_AOP1/aop_syri_plotsr.{png,pdf}. Env: syri (mamba).
"""
import os, subprocess
import pandas as pd, pysam
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = f"{HERE}/out"; SY = f"{OUT}/syri"; FOLD = os.path.dirname(HERE)
os.makedirs(SY, exist_ok=True)
ENV = "/global/home/users/tbellg/miniforge3/envs/syri/bin"
T = os.environ.get("SLURM_CPUS_PER_TASK", "4")
G = [("TAIR10", "Col-0"), ("100047", "Gel-1"), ("100988", "Ra-0"), ("100759", "Ler-1"), ("100728", "Anz-0")]
COL = {"AOP3": "#2E7D32", "AOP2": "#C0392B", "AOP1": "#E67E22"}

def run(cmd, **kw):
    print("+", " ".join(cmd), flush=True); return subprocess.run(cmd, check=True, **kw)

# one-sequence FASTAs with a shared chromosome ID (SyRI pairs chromosomes by name)
for a, n in G:
    s = pysam.FastaFile(f"{OUT}/fa/{a}.locus.fa").fetch(a)
    open(f"{SY}/{n}.fa", "w").write(f">GSAOP\n{s}\n")
    run([f"{ENV}/samtools", "faidx", f"{SY}/{n}.fa"])

# pairwise alignments and SyRI
for (_, r), (_, q) in zip(G[:-1], G[1:]):
    p = f"{SY}/{r}_{q}"
    with open(f"{p}.sam", "w") as o:
        run([f"{ENV}/minimap2", "-ax", "asm5", "--eqx", "-t", T, f"{SY}/{r}.fa", f"{SY}/{q}.fa"], stdout=o)
    run([f"{ENV}/samtools", "view", "-b", "-o", f"{p}.bam", f"{p}.sam"])
    run([f"{ENV}/syri", "-c", f"{p}.bam", "-r", f"{SY}/{r}.fa", "-q", f"{SY}/{q}.fa", "-F", "B", "--nosnp",
         "--dir", SY, "--prefix", f"{r}_{q}."])

# genome list and markers (one per AOP copy, labelled)
with open(f"{SY}/genomes.txt", "w") as f:
    f.write("#file\tname\ttags\n")
    for _, n in G: f.write(f"{SY}/{n}.fa\t{n}\tlw:1.5\n")
C = pd.read_csv(f"{OUT}/aop_copies.csv", dtype={"asm": str}); C = C[(C.qcov >= 0.8) & C.gene.isin(COL)]
with open(f"{SY}/markers.bed", "w") as f:
    for a, n in G:
        for r in C[C.asm == a].itertuples():
            m = (r.start + r.end) // 2
            f.write(f"GSAOP\t{m}\t{m + 1}\t{n}\tmt:v;mc:{COL[r.gene]};ms:4;tt:{r.gene};tp:0.02;ts:6;tc:{COL[r.gene]}\n")
srs = sum((["--sr", f"{SY}/{r}_{q}.syri.out"] for (_, r), (_, q) in zip(G[:-1], G[1:])), [])
run([f"{ENV}/plotsr", *srs, "--genomes", f"{SY}/genomes.txt", "--markers", f"{SY}/markers.bed", "-o", f"{FOLD}/aop_syri_plotsr.png",
     "-W", "8", "-H", "5", "-f", "8"])
run([f"{ENV}/plotsr", *srs, "--genomes", f"{SY}/genomes.txt", "--markers", f"{SY}/markers.bed", "-o", f"{FOLD}/aop_syri_plotsr.pdf",
     "-W", "8", "-H", "5", "-f", "8"])
# SyRI's structural calls per pair, for checking against the window map
for (_, r), (_, q) in zip(G[:-1], G[1:]):
    S = pd.read_csv(f"{SY}/{r}_{q}.syri.out", sep="\t", header=None, low_memory=False)
    S = S[S[10].isin(["SYN", "INV", "TRANS", "INVTR", "DUP", "INVDP"])]
    print(f"== {r} -> {q}"); print(S[[1, 2, 6, 7, 10]].rename(columns={1: "ref_s", 2: "ref_e", 6: "qry_s", 7: "qry_e", 10: "type"}).to_string(index=False))
