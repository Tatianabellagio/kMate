#!/usr/bin/env python
"""Which TAIR10 "protein-coding" genes are TE-derived? One flag, used for every gene call in the SV classification.

TAIR10 types most TE genes as `transposable_element_gene`, but a number of TE-derived loci are annotated as ordinary
protein-coding genes (Ta11-like, transposase-like, RNase H, gypsy/copia polyprotein fragments). Without a check, an
insertion of an intact TE that carries its own transposase, a TE copy lifted over by Liftoff, or a deletion removing
such a locus is counted as "carrying a gene". This flags each TAIR10 protein-coding gene (CDS = union over its isoforms; protein = its `.1` isoform) as TE-derived
when ANY of (rule of 2026-10-19, audited against Araport11 and rosette expression; the 2026-10-07 rule flagged 428
genes, among them SUR1, QQS, PIF1-7, EF2, RPA70A and ELF4-LIKE 3):

  protein   its protein aligns to a curated TE-encoded protein (Borreda, Leduque, Colot & Quadrana; Zenodo 10831665,
            5,244 ORFs of transcribed Col-0 TEs) by hits at >= 80% identity covering >= 50% of its length (blastp
            e <= 1e-10): a copy of a TE ORF. Below 80% the hits are domain homology (EF2, U5 snRNP, RPA70A at 25-40%).
  name      its TAIR GO name is a TE-protein name (transposase, reverse transcriptase, gag / pol, retrotransposon,
            Mutator / MuDR, CACTA / En-Spm, hAT, Helitron, PIF / Harbinger, Tnp, Ta11-like, DUF4216 / 4218 / 4371;
            short words matched as whole words, longer stems as prefixes), not a host
            gene that shares the word (telomerase reverse transcriptase, the PIF transcription factors)
  LTR pair  it lies between two annotated fragments of the same LTR-retrotransposon family, each ending (5') or starting
            (3') within 100 bp of the gene: the internal region of an element whose LTRs are annotated but whose
            interior is not (e.g. AT2G40955 and AT4G15096, between ATGP9B LTRs)
  remnant   >= 50% of its CDS lies inside annotated TAIR10 TE sequence (`transposable_element` + `transposon_fragment`)
            or its protein matches a TE protein below 80% identity, AND either Araport11 retired the locus (no Araport11
            gene of any biotype with its AGI, Ensembl Plants release 63; 3,901 of TAIR10's 3,903 TE genes are absent
            there) or it is anonymous (no GO name, or "uncharacterized" / "transmembrane protein") and silent in rosettes
            (>= 1 CPM in < 10% of the 1001 Transcriptomes accessions, `lib.expression`). Lying inside a TE annotation
            alone does not make a gene a TE: TAIR10 lays TE features over real genes (SUR1, QQS, LFR, PIP2-8).

TE-derived genes that are host genes of TE origin are flagged `domesticated`: a known domesticated transposase name
(FAR1, FHY3, FRS*, DAYSLEEPER, MUG*, ...) or broad expression (>= 1 CPM in >= 50% of the 1001 Transcriptomes accessions),
unless the gene is a remnant. They are NOT counted as TE
genes: `te_gene` = te_derived and not domesticated is the flag used downstream: gene content
(`_helixer_only_protein_check.py`, `_sv_gcargo_classes.py`, `sv_insertion_cargo_repeatmasker.ipynb`) and gene LOCATION
(the te_gene loci are dropped from the TAIR10 gene models in `lib.gene_models` (the project location rule),
`_sv_cds_genes.py`, `_cds_sv_carrier_expression.py` and `_sv_classic_sfs.py`), so an SV in one is not a coding SV.

Inputs: helixer_protein_check/col0_prot.faa (TAIR10 proteins) and col0_vs_te_prot.tsv (blastp vs the TE proteins,
e <= 1e-10, 5 targets), both written by `_protein_databases.py` (run it first); ARAPORT11, the gene biotypes of Ensembl
Plants 63 (`araport11_biotypes`, which writes it from ENSEMBL_GFF when it is missing); the TAIR GO names (tair.gaf.gz);
the rosette expression matrix (`lib.expression`). Env: basic.
Writes results/sv_adaptive/tair10_te_derived_genes.csv (one row per TAIR10 protein-coding gene).
"""
import gzip, os, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import lib

SA = f"{HERE}/results/sv_adaptive"
PC = f"{SA}/helixer_protein_check"
TE_NAME = (r"\btranspos|reverse transcriptase|\bretrotrans|retroelement|\bgag\b|gag-pol|pol-like polyprotein|pol polyprotein|"
           r"\bgypsy\b|\bcopia\b|\bintegrase\b|\bMULE\b|\bMutator\b|MuDR|\bCACTA\b|En/Spm|\bhAT\b|Helitron|PIF/Harbinger|Harbinger|"
           r"\bTnp|\bTa11\b|Ta11-like|DUF4216|DUF4218|DUF4371")
HOST_NAME = r"telomerase|Transcription factor PIF"                    # host genes the TE words also name
ANON = r"Uncharacterized|Transmembrane protein|unknown|Putative uncharacterized"
PROT_COV, PROT_PID, SILENT, EXPRESSED = 0.5, 80, 0.10, 0.50
ARAPORT11 = f"{lib.ARA_KEYS}/Araport11_Ensembl63_gene_biotype.tsv"   # gene, biotype of Ensembl Plants 63 (Araport11 models)
ENSEMBL_GFF = ("https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-63/gff3/arabidopsis_thaliana/"
               "Arabidopsis_thaliana.TAIR10.63.gff3.gz")
LTR_FAM = r"^(ATGP|ATCOPIA|ATLANTYS|ATHILA|TA1|META|ATRE2|RomaniaT5|BRODYAGA|ENDOVIR|TSCL)"   # TAIR10 LTR-element families
LTR_WIN = 100
DOMESTICATED = r"FAR1|FHY3|FAR-RED|FRS\d|DAYSLEEPER|\bMUG\d|\bLOL\d|MAIL|SLEEPER"


def union(iv):
    iv = sorted(iv); out = []
    for s, e in iv:
        if out and s <= out[-1][1] + 1: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return out


def araport11_biotypes(gff=ENSEMBL_GFF):
    """gene -> biotype of every Araport11 gene (each GFF row with ID=gene:<AGI>, in file order), written to ARAPORT11 the
    first time (from the Ensembl Plants 63 GFF, a URL or a local .gff3.gz)."""
    if not os.path.exists(ARAPORT11):
        import urllib.request
        fh = urllib.request.urlopen(gff) if gff.startswith("http") else open(gff, "rb")
        with gzip.open(fh, "rt") as f, open(ARAPORT11, "w") as o:
            for line in f:
                a = line.rstrip("\n").split("\t")
                if len(a) == 9 and a[8].startswith("ID=gene:"):
                    kv = dict(x.split("=", 1) for x in a[8].split(";") if "=" in x)
                    o.write(f"{kv['ID'][5:]}\t{kv['biotype']}\n")
    return pd.read_csv(ARAPORT11, sep="\t", header=None, names=["gene", "biotype"]).set_index("gene").biotype


def main():
    g = pd.read_csv(lib.TAIR10_GENES_TE, sep="\t", header=None, comment="#", usecols=[0, 2, 3, 4, 8],
                    names=["chrom", "feat", "start", "end", "attr"])
    g = g[g.chrom.isin(lib.CHROMS)]
    cds = g[g.feat == "CDS"].copy()
    cds["gene"] = cds.attr.str.extract(r"Parent=([^;,]+)")[0].str.replace(r"\.\d+$", "", regex=True)
    genes = set(g[g.feat == "gene"].attr.str.extract(r"ID=([^;]+)")[0])
    cds = cds[cds.gene.isin(genes)]
    te = g[g.feat.isin(["transposable_element", "transposon_fragment"])]
    teu = {ch: np.array(union(list(zip(d.start, d.end)))) for ch, d in te.groupby("chrom")}
    rows = []
    for gid, d in cds.groupby("gene"):
        ch = d.chrom.iloc[0]; iv = union(list(zip(d.start, d.end))); tot = sum(e - s + 1 for s, e in iv)
        T = teu.get(ch); ins = 0
        if T is not None and len(T):
            for s, e in iv:
                j0 = np.searchsorted(T[:, 1], s); j1 = np.searchsorted(T[:, 0], e, side="right")
                for a, b in T[j0:j1]:
                    ins += max(0, min(e, b) - max(s, a) + 1)
        rows.append((gid, ch, tot, ins / tot))
    G = pd.DataFrame(rows, columns=["gene", "chrom", "cds_len", "cds_frac_in_te"])
    gaf = pd.read_csv(gzip.open(f"{lib.GEA}/r2_gea_nonsnp/phase1_replication/results/cache/tair.gaf.gz", "rt"),
                      sep="\t", comment="!", header=None, usecols=[1, 9], names=["gene", "name"], dtype=str) \
        .drop_duplicates("gene").set_index("gene").name
    G["name"] = G.gene.map(gaf)
    H = pd.read_csv(f"{PC}/col0_vs_te_prot.tsv", sep="\t", header=None,
                    names=["q", "qlen", "s", "slen", "pid", "alen", "ev", "bits", "qs", "qe"])
    def cov(h):                                            # share of each protein covered by the hits h
        return {q: sum(e - s + 1 for s, e in union(list(zip(d.qs, d.qe)))) / d.qlen.iloc[0] for q, d in h.groupby("q")}
    G["te_prot_cov"] = G.gene.map(cov(H)).fillna(0.0)                                   # by any hit
    G["te_prot_pid"] = G.gene.map(H.groupby("q").pid.max())
    G["te_prot_cov80"] = G.gene.map(cov(H[H.pid >= PROT_PID])).fillna(0.0)             # by hits at >= 80% identity
    G["by_protein"] = G.te_prot_cov80 >= PROT_COV          # >= 50% of the protein covered by hits at >= 80% identity
    G["by_location"] = G.cds_frac_in_te >= 0.5
    nm = G.name.fillna("")
    G["by_name"] = nm.str.contains(TE_NAME, case=False, regex=True) & ~nm.str.contains(HOST_NAME, case=False, regex=True)
    ens = araport11_biotypes()
    G["not_araport11"] = ~G.gene.isin(ens.index)
    X = lib.expression()
    G["expr_frac_1cpm"] = G.gene.map((X >= 1).mean(axis=1))              # NaN: not in the 1001 Transcriptomes matrix
    G["anonymous"] = G.name.isna() | nm.str.contains(ANON, case=False, regex=True)
    weak = G.by_location | (G.te_prot_cov >= PROT_COV)
    G["by_remnant"] = weak & (G.not_araport11 | (G.anonymous & (G.expr_frac_1cpm.fillna(0) < SILENT)))
    # LTR pair: same LTR-retrotransposon family on both sides, within LTR_WIN bp of the gene's ends
    tef = te[te.feat == "transposable_element"].assign(fam=lambda d: d.attr.str.extract(r"Alias=([^;]+)")[0])
    tef = tef[tef.fam.str.match(LTR_FAM, na=False)]
    gn = g[g.feat == "gene"].assign(gene=lambda d: d.attr.str.extract(r"ID=([^;]+)")[0])
    pair = set()
    for ch, d in gn[gn.gene.isin(G.gene)].groupby("chrom"):
        t = tef[tef.chrom == ch]; ts, tee, tf = t.start.to_numpy(), t.end.to_numpy(), t.fam.to_numpy()
        for r in d.itertuples():
            if set(tf[(tee >= r.start - LTR_WIN) & (tee <= r.start + LTR_WIN)]) & set(tf[(ts >= r.end - LTR_WIN) & (ts <= r.end + LTR_WIN)]):
                pair.add(r.gene)
    G["by_ltr_pair"] = G.gene.isin(pair)
    G["te_derived"] = G.by_protein | G.by_name | G.by_ltr_pair | G.by_remnant
    # host genes of TE origin: a known domesticated transposase name, or broadly expressed (>= 1 CPM in >= half of the
    # accessions; a transcribed, maintained host gene, not a remnant). Remnants (Araport11-retired / anonymous + silent)
    # are never domesticated.
    G["domesticated"] = G.te_derived & ~G.by_remnant & (nm.str.contains(DOMESTICATED, case=False, regex=True)
                                                         | (G.expr_frac_1cpm.fillna(0) >= EXPRESSED))
    G["te_gene"] = G.te_derived & ~G.domesticated            # the flag used downstream: TE-derived, domesticated excluded
    G.to_csv(f"{SA}/tair10_te_derived_genes.csv", index=False)
    print(f"TAIR10 protein-coding genes: {len(G):,}; TE-derived: {int(G.te_derived.sum()):,} "
          f"(protein {int(G.by_protein.sum())}, name {int(G.by_name.sum())}, LTR pair {int(G.by_ltr_pair.sum())}, "
          f"remnant {int(G.by_remnant.sum())}; inside TE annotation {int(G.by_location.sum())}); "
          f"of which likely domesticated transposases: {int(G.domesticated.sum())}")
    print("\noverlap of the four rules:")
    print(G[G.te_derived].groupby(["by_protein", "by_name", "by_ltr_pair", "by_remnant"]).size().to_string())
    print("\ndomesticated:"); print(G[G.domesticated][["gene", "name", "te_prot_cov"]].round(2).to_string(index=False))


if __name__ == "__main__":
    main()
