#!/usr/bin/env python
"""What are the Helixer-only genes in insertions? A protein-level check against curated TE proteins.

A Helixer-only gene (`_insertion_asm_genes.py`: a Helixer gene model inside a placed insertion whose CDS overlaps
no Liftoff-TAIR10 CDS) can be a TE's own gene, a diverged copy of a known gene, a gene absent from Col-0, or a false
prediction. This compares its protein against the two protein sets of `_protein_databases.py` (run it first):

  TE proteins     Borredá, Leduque, Colot & Quadrana (Zenodo 10831665, seqs/prot.csv): ORFs encoded by transcribed
                  Col-0 TEs, each with its TE copy (AGI TE id) and, via the GTF, family / superfamily
  Col-0 proteins  every TAIR10 protein-coding gene (first isoform); TE genes (`transposable_element_gene`) are not
                  protein-coding genes in this GFF and are excluded

Each Helixer-only protein (from the CDS of its first transcript in the carrier assembly, translated with the standard
code; >= 30 aa) is searched with blastp (e <= 1e-5, 5 targets) against both. A hit counts when the alignment covers
>= 30% of the query. Call per gene, from the best-scoring hit in each set:
  TE protein       hits the TE set, and better (bit score) than any Col-0 protein
  gene paralogue   hits a Col-0 protein-coding gene better than any TE protein
  no hit           neither -- a gene absent from Col-0's annotation, an orphan, or a false prediction
A gene paralogue whose Col-0 hit is itself a TE-derived "protein-coding" gene (`tair10_te_derived_genes.csv`, `te_gene`;
the rule is in `_te_derived_genes.py`) is split off as a TE-like paralogue. Final `protein_class`:
non-TE paralogue / TE-like paralogue / TE protein / no hit. Only a non-TE paralogue counts as a gene downstream
(`_sv_gcargo_classes.py`, `sv_insertion_cargo_repeatmasker.ipynb` Part 1). REUSE_HITS=1 re-scores existing hits.

Uses the per-event call (`asm_genes/insertion_asm_genes_Chr*.csv`: the first carrier that places the event).
Env: kmate (Biopython, pysam); blastp from the novelseq env. Compute node.
Writes results/sv_adaptive/helixer_only_proteins.csv (one row per Helixer-only gene), and helixer_protein_check/
helixer_only.faa, hits_{te_prot,col0_prot}.tsv.
"""
import gzip, os, subprocess, sys
import numpy as np, pandas as pd, pysam

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import lib
from _protein_databases import protein, gff_models   # one copy of the translation (also the Col-0 set)

SA = lib.SV_ADAPTIVE                     # the panel version's SV layer (KMATE_PANEL; arch3: results/sv_adaptive)
OUT = f"{SA}/helixer_protein_check"      # helixer_only.faa and hits_*.tsv: depend on the insertions (versioned)
DB = f"{lib.SV_ADAPTIVE_SHARED}/helixer_protein_check"   # te_prot / col0_prot blastp databases (_protein_databases.py)
ASM = "/global/scratch/users/tbellg/pang/pang_1001gplus/20260209_Exposito-Alonso"
BOR = "/global/scratch/projects/fc_moilab/tbellg/kmate/telib/borreda2024"
BIN = "/global/home/users/tbellg/miniforge3/envs/novelseq/bin"
THREADS = int(os.environ.get("KMATE_THREADS", "4"))
MIN_QCOV, EVAL = 0.30, 1e-5


def main():
    os.makedirs(OUT, exist_ok=True)
    # ---- Helixer-only genes of placed insertion events --------------------------------------------------
    W = pd.concat([pd.read_csv(f"{SA}/asm_genes/insertion_asm_genes_Chr{i}.csv", dtype={"asm": str}) for i in range(1, 6)])
    W = W[(W.mapped == True) & (W.n_he_novel > 0)]
    rows = []
    with open(f"{OUT}/helixer_only.faa", "w") as o:
        for asm, g in W.groupby("asm"):
            want = {x for s in g.he_novel for x in str(s).split(";")}
            M = gff_models(f"{ASM}/13_annotation_helixer_v0.3.5/{asm}_helixer.gff3.gz", gzip.open, want)
            fa = pysam.FastaFile(f"{ASM}/chr_only/{asm}.chr.fa")
            for r in g.itertuples():
                for gid in str(r.he_novel).split(";"):
                    if gid not in M:
                        continue
                    ch, st, cds = M[gid]; p = protein(fa, ch, cds, st)
                    if len(p) < 30:
                        continue
                    o.write(f">{gid}\n{p}\n"); rows.append(dict(gene=gid, key=r.key, asm=asm, aa=len(p)))
    G = pd.DataFrame(rows)
    print(f"Helixer-only proteins (>= 30 aa): {len(G):,} in {G.key.nunique():,} insertion events", flush=True)
    # ---- databases: `_protein_databases.py` (te_prot / col0_prot FASTA and blastp databases) -----------------
    gtf = pd.read_csv(f"{BOR}/annots/TE_Functional_Annotation.Borreda2024.gtf", sep="\t", header=None, usecols=[2, 8])
    gtf = gtf[gtf[2] == "transcript"][8]
    fam = dict(zip(gtf.str.extract(r'te_id "([^"]+)"')[0], gtf.str.extract(r'transposon_family "([^"]+)"')[0]))
    sfam = dict(zip(gtf.str.extract(r'te_id "([^"]+)"')[0], gtf.str.extract(r'transposon_superfamily "([^"]+)"')[0]))
    res = {}
    for db in ("te_prot", "col0_prot"):
        if not (os.environ.get("REUSE_HITS") and os.path.exists(f"{OUT}/hits_{db}.tsv")):   # REUSE_HITS=1: re-score existing hits
            subprocess.run([f"{BIN}/blastp", "-query", f"{OUT}/helixer_only.faa", "-db", f"{DB}/{db}", "-evalue", str(EVAL),
                            "-outfmt", "6 qseqid sseqid pident length qlen slen evalue bitscore qstart qend",
                            "-max_target_seqs", "5", "-num_threads", str(THREADS), "-out", f"{OUT}/hits_{db}.tsv"], check=True)
        H = pd.read_csv(f"{OUT}/hits_{db}.tsv", sep="\t", header=None,
                        names=["q", "s", "pid", "alen", "qlen", "slen", "ev", "bits", "qs", "qe"])
        H = H[(H.qe - H.qs + 1) / H.qlen >= MIN_QCOV]
        res[db] = H.sort_values("bits", ascending=False).drop_duplicates("q").set_index("q")
    G["te_bits"] = G.gene.map(res["te_prot"].bits); G["te_pid"] = G.gene.map(res["te_prot"].pid)
    G["te_hit"] = G.gene.map(res["te_prot"].s)
    G["te_elem"] = G.te_hit.str.split("|").str[1]
    G["te_family"] = G.te_elem.map(fam); G["te_superfamily"] = G.te_elem.map(sfam)
    G["gene_bits"] = G.gene.map(res["col0_prot"].bits); G["gene_pid"] = G.gene.map(res["col0_prot"].pid)
    G["gene_hit"] = G.gene.map(res["col0_prot"].s)
    te, gn = G.te_bits.notna(), G.gene_bits.notna()
    G["call"] = np.select([te & (~gn | (G.te_bits >= G.gene_bits)), gn], ["TE protein", "gene paralogue"], "no hit")
    # a "gene paralogue" whose Col-0 hit is itself TE-derived (`tair10_te_derived_genes.csv`, te_gene) is a TE-like
    # paralogue -- the same flag used for Liftoff and deleted genes
    gaf = pd.read_csv(gzip.open(f"{lib.GEA}/r2_gea_nonsnp/phase1_replication/results/cache/tair.gaf.gz", "rt"), sep="\t",
                      comment="!", header=None, usecols=[1, 9], names=["gene", "name"], dtype=str).drop_duplicates("gene").set_index("gene").name
    G["gene_hit_name"] = G.gene_hit.map(gaf)
    TD = pd.read_csv(lib.TE_DERIVED_GENES)
    G["gene_hit_te_like"] = G.gene_hit.isin(set(TD.gene[TD.te_gene]))
    G["protein_class"] = np.select([(G.call == "gene paralogue") & ~G.gene_hit_te_like, G.call == "gene paralogue",
                                    G.call == "TE protein"], ["non-TE paralogue", "TE-like paralogue", "TE protein"], "no hit")
    G.to_csv(f"{SA}/helixer_only_proteins.csv", index=False)
    print(f"\nwrote {SA}/helixer_only_proteins.csv\n")
    print(G.protein_class.value_counts().to_string())


if __name__ == "__main__":
    main()
