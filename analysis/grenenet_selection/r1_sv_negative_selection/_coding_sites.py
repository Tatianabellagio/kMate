#!/usr/bin/env python
"""Coding sites and coding SNPs: the one annotation every analysis uses to call a coding SNP synonymous or
nonsynonymous, or a site 4-fold / 0-fold degenerate (Fig. 2A spectra, `_sv_classic_sfs.py`; piN/piS per gene,
`_cds_gene_evolution.py` and its checks).

Gene models: the TAIR10 representative model (`.1`) of every protein-coding gene; models whose CDS is not a whole number
of codons or holds non-ACGT bases are skipped. Callers choose whether the TE-derived "protein-coding" genes
(`tair10_te_derived_genes.csv`, `te_gene`) are included.
Per coding base: its gene, its codon (standard code, coding strand), its position in the codon and how many of the three
alternative bases keep the amino acid (`same`: 3 = 4-fold degenerate, 0 = 0-fold; same / 3 = its synonymous share of a
Nei-Gojobori site). A base in the CDS of more than one gene has two readings and is left out, for sites and SNPs alike.
A SNP (REF and ALT of one base) on a coding base is synonymous when the codon carrying its ALT base codes the same amino
acid (stop changes count as nonsynonymous).
Env: kmate or basic (the panel meta read by `coding_snps` needs numpy 2: kmate).
"""
import os, sys, gzip
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import lib

SA = f"{HERE}/results/sv_adaptive"
FA = f"{HERE}/results/ref/TAIR10.fa.gz"
CODE = dict(zip([a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"],
                "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
CIDX = {k: i for i, k in enumerate(CODE)}
COMP = str.maketrans("ACGT", "TGCA")
BIDX = {"A": 0, "C": 1, "G": 2, "T": 3}
SYN = np.zeros((64, 3, 4), bool)                         # [codon, position in codon, base]: the amino acid is kept
for _c, _ci in CIDX.items():
    for _j in range(3):
        for _b, _bi in BIDX.items():
            SYN[_ci, _j, _bi] = CODE[_c[:_j] + _b + _c[_j + 1:]] == CODE[_c]


def read_fasta():
    seq, name, buf = {}, None, []
    with gzip.open(FA, "rt") as fh:
        for line in fh:
            if line[0] == ">":
                if name: seq[name] = "".join(buf)
                name = line[1:].split()[0]; buf = []
            else:
                buf.append(line.strip().upper())
    seq[name] = "".join(buf)
    return {f"Chr{i}": seq[str(i)] for i in range(1, 6)}


def cds_models(te_genes):
    """CDS rows (chrom, start, end, strand, gene) of the `.1` model of every protein-coding gene; te_genes: keep the
    TE-derived ones"""
    g = pd.read_csv(lib.TAIR10_GENES_TE, sep="\t", header=None, comment="#",
                    names=["chrom", "src", "feat", "start", "end", "score", "strand", "frame", "attr"])
    cds = g[(g.feat == "CDS") & g.chrom.isin(lib.CHROMS)].copy()
    cds["tx"] = cds.attr.str.extract(r"Parent=([^;,]+)")[0]
    cds["gene"] = cds.tx.str.replace(r"\.\d+$", "", regex=True)
    TD = pd.read_csv(f"{SA}/tair10_te_derived_genes.csv").set_index("gene")
    keep = TD.index if te_genes else TD.index[~TD.te_gene]
    return cds[cds.tx.str.endswith(".1") & cds.gene.isin(keep)][["chrom", "start", "end", "strand", "gene"]]


def coding_bases(cds):
    """(gene list, per chromosome {gene: gene index or -1, cod: codon, pos: position in codon, neg: minus strand,
    same: synonymous alternatives}, per gene synonymous and nonsynonymous sites). Bases in more than one gene's CDS:
    gene -1 and no sites."""
    seq = read_fasta()
    GL = sorted(cds.gene.unique()); GI = {x: i for i, x in enumerate(GL)}
    B = {c: dict(gene=np.full(len(seq[c]) + 1, -1, np.int32), cod=np.full(len(seq[c]) + 1, -1, np.int8),
                 pos=np.zeros(len(seq[c]) + 1, np.int8), neg=np.zeros(len(seq[c]) + 1, bool),
                 same=np.full(len(seq[c]) + 1, -1, np.int8), n=np.zeros(len(seq[c]) + 1, np.int8)) for c in lib.CHROMS}
    nskip = 0
    for (c, gene), d in cds.groupby(["chrom", "gene"]):
        st = d.strand.iloc[0]; d = d.sort_values("start")
        posn = np.concatenate([np.arange(s, e + 1) for s, e in zip(d.start, d.end)])
        if st == "-": posn = posn[::-1]
        if posn.size % 3: nskip += 1; continue
        bases = "".join(seq[c][p - 1] for p in posn)
        if st == "-": bases = bases.translate(COMP)
        if set(bases) - set("ACGT"): nskip += 1; continue
        b = B[c]; gi = GI[gene]
        for i in range(0, posn.size, 3):
            cdn = bases[i:i + 3]; aa = CODE[cdn]
            for j in range(3):
                p = posn[i + j]
                b["n"][p] = min(b["n"][p] + 1, 2)
                b["gene"][p] = gi; b["cod"][p] = CIDX[cdn]; b["pos"][p] = j; b["neg"][p] = st == "-"
                b["same"][p] = sum(CODE[cdn[:j] + x + cdn[j + 1:]] == aa for x in "ACGT" if x != cdn[j])
    del seq
    S_sites, N_sites, nshared = np.zeros(len(GL)), np.zeros(len(GL)), 0
    for c, b in B.items():
        shared = b["n"] > 1; nshared += int(shared.sum())
        b["gene"][shared] = -1; b["same"][shared] = -1
        on = b["gene"] >= 0; s = b["same"][on] / 3
        S_sites += np.bincount(b["gene"][on], weights=s, minlength=len(GL)); N_sites += np.bincount(b["gene"][on], weights=1 - s, minlength=len(GL))
        del b["n"]
    print(f"coding sites: {len(GL) - nskip:,} of {len(GL):,} gene models used; {nshared:,} bases in two genes' CDS left out", flush=True)
    return GL, B, S_sites, N_sites


def coding_snps(C, meta, B):
    """(panel columns, gene index, synonymous?, synonymous alternatives of the site) of the SNP records of chromosome C
    on a coding base"""
    b = B[C]; pos = meta["pos"].astype(np.int64)
    pp = np.minimum(pos, b["gene"].size - 1)
    ii = np.flatnonzero((meta["ref_len"] == 1) & (meta["alt_len"] == 1) & (b["gene"][pp] >= 0)); q = pp[ii]
    alt = [a.translate(COMP) if ng else a for a, ng in zip(meta["alt"][ii], b["neg"][q])]
    ab = np.array([BIDX.get(a, -1) for a in alt]); m = ab >= 0
    ii, q, ab = ii[m], q[m], ab[m]
    return ii, b["gene"][q], SYN[b["cod"][q], b["pos"][q], ab], b["same"][q]
