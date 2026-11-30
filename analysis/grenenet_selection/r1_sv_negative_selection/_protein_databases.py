#!/usr/bin/env python
"""The two protein sets the gene-content rules search against, and the Col-0 vs TE-protein search.

  te_prot.faa          TE proteins: Borredá, Leduque, Colot & Quadrana (Zenodo 10831665, seqs/prot.csv), the ORFs encoded
                       by transcribed Col-0 TEs, >= 30 aa (5,244 ORFs; ids TE<i>|<AGI TE id>)
  col0_prot.faa        Col-0 proteins: every TAIR10 protein-coding gene on Chr1-5 (first isoform), translated here from the
                       TAIR10 genome and GFF, >= 30 aa. TE genes (`transposable_element_gene`) are not protein-coding
                       genes in this GFF and are not included
  te_prot.*, col0_prot.*   their blastp databases
  col0_vs_te_prot.tsv  blastp of every Col-0 protein against the TE proteins (e <= 1e-10, 5 targets per query): the
                       protein rule of `_te_derived_genes.py`

Read by `_te_derived_genes.py` (col0_prot.faa, col0_vs_te_prot.tsv) and `_helixer_only_protein_check.py` (both
databases). Until 2026-10-19 the two FASTAs were written by `_helixer_only_protein_check.py` and the Col-0 search was run
by hand; this script reproduces all three files byte for byte.

Env: kmate (Biopython, pysam); blastp / makeblastdb from the novelseq env. Compute node (~3 min on 8 CPUs).
Writes results/sv_adaptive/helixer_protein_check/{te_prot,col0_prot}.faa (+ databases), col0_vs_te_prot.tsv.
"""
import os, subprocess, sys
from collections import defaultdict
import pandas as pd, pysam
from Bio.Seq import Seq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import lib

OUT = f"{HERE}/results/sv_adaptive/helixer_protein_check"
REF = "/global/scratch/users/tbellg/pang/pang_1001gplus/20260209_Exposito-Alonso/chr_only/TAIR10.chr.iupacN.fa"
BOR = "/global/scratch/projects/fc_moilab/tbellg/kmate/telib/borreda2024"
BIN = "/global/home/users/tbellg/miniforge3/envs/novelseq/bin"
THREADS = int(os.environ.get("KMATE_THREADS", "4"))
MIN_AA, COL0_TE_EVAL, COL0_TE_TARGETS = 30, 1e-10, 5


def protein(fa, chrom, cds, strand):
    """Translation of the CDS intervals (standard code), trailing stop removed, internal stops as X."""
    s = "".join(fa.fetch(chrom, a - 1, b) for a, b in sorted(cds)).upper()
    if strand == "-":
        s = str(Seq(s).reverse_complement())
    s = s[: len(s) - len(s) % 3]
    return str(Seq(s).translate()).rstrip("*").replace("*", "X")


def gff_models(path, op=open, want=None):
    """gene -> (chrom, strand, CDS intervals of its first transcript)."""
    gene_ok, first, cds, info = set(), {}, defaultdict(list), {}
    with op(path, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            a = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            if f[2] == "gene":
                gene_ok.add(a["ID"]); info[a["ID"]] = (f[0], f[6])
            elif f[2] == "mRNA":
                g = a["Parent"]
                if g in gene_ok and g not in first and (want is None or g in want):
                    first[g] = a["ID"]
            elif f[2] == "CDS":
                cds[a["Parent"].split(",")[0]].append((int(f[3]), int(f[4])))
    return {g: (info[g][0], info[g][1], cds[t]) for g, t in first.items() if cds.get(t)}


def main():
    os.makedirs(OUT, exist_ok=True)
    P = pd.read_csv(f"{BOR}/seqs/prot.csv")
    P = P[P.sequence.str.len() >= MIN_AA].reset_index(drop=True)
    with open(f"{OUT}/te_prot.faa", "w") as o:
        for i, r in P.iterrows():
            o.write(f">TE{i}|{r.elem}\n{r.sequence.rstrip('*')}\n")
    fa = pysam.FastaFile(REF); n = 0
    with open(f"{OUT}/col0_prot.faa", "w") as o:
        for gid, (ch, st, cds) in gff_models(lib.TAIR10_GENES_TE).items():
            if ch not in lib.CHROMS:
                continue
            p = protein(fa, ch, cds, st)
            if len(p) >= MIN_AA:
                o.write(f">{gid}\n{p}\n"); n += 1
    print(f"{len(P):,} TE proteins (Borredá et al.), {n:,} Col-0 protein-coding genes", flush=True)
    for db in ("te_prot", "col0_prot"):
        subprocess.run([f"{BIN}/makeblastdb", "-in", f"{OUT}/{db}.faa", "-dbtype", "prot", "-out", f"{OUT}/{db}"],
                       check=True, stdout=subprocess.DEVNULL)
    subprocess.run([f"{BIN}/blastp", "-query", f"{OUT}/col0_prot.faa", "-db", f"{OUT}/te_prot", "-evalue", str(COL0_TE_EVAL),
                    "-outfmt", "6 qseqid qlen sseqid slen pident length evalue bitscore qstart qend",
                    "-max_target_seqs", str(COL0_TE_TARGETS), "-num_threads", str(THREADS),
                    "-out", f"{OUT}/col0_vs_te_prot.tsv"], check=True)
    h = pd.read_csv(f"{OUT}/col0_vs_te_prot.tsv", sep="\t", header=None)
    print(f"wrote {OUT}/col0_vs_te_prot.tsv: {len(h):,} hits for {h[0].nunique():,} Col-0 proteins")


if __name__ == "__main__":
    main()
