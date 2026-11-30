#!/usr/bin/env python
"""Classic GO enrichment of the genes hit by the non-SNP GEA, against the genes the GEA could have hit.

Units and hits: SNPs from tile_cr50/lfmm_snp_gen9_<axis>.csv (snp_units); non-SNPs from results/gea_hit_landscape.csv.gz -- every GEA unit tested (tile_cr50: MAF >= 0.05, founder call rate
>= 0.50, SVs as Truvari events, small indels as records), hit = raw LFMM Bonferroni on any of the 22 axes. MNPs are
set aside, as in the landscape notebook.

Variant -> gene, ONE rule for hits and background alike (position-based, never block-based -- the CARK lesson):
  gene body   the REF span [pos, pos + ref_len - 1] overlaps a TAIR10 gene (lib.load_genes) -> that gene (all of them
              for a span covering several)
  promoter    otherwise, the span overlaps the 1 kb upstream of a TSS (strand-aware, the project promoter rule) ->
              that gene
  else        no gene (intergenic / TE / desert variants do not enter the test)

Background = genes with >= 1 tested unit AND >= 1 GO annotation. Not the genome: common indels and SVs are depleted
from genes (the landscape notebook, 2b), so a genome background would call "genes that carry common structural
variation" enriched.

GO: TAIR GAF (GO Consortium mirror, the annotator's cache), NOT-qualified annotations dropped, every evidence code
kept; annotations propagated to all ancestors over is_a and part_of (go-basic.obo). Terms with 5-500 background genes.
Test: one-sided Fisher exact per term, BH within each ontology (BP / MF / CC).

Two caveats are measured rather than assumed, and printed:
  * GENE LENGTH / VARIANT LOAD. A gene with more tested units has more chances to be hit. For every term with
    BH q < 0.05 a resampling p is added: hit-gene sets of the same size drawn with probability matched on the
    number of tested units per gene (deciles), 2,000 draws (goseq's idea, without the spline).
  * LD / TANDEM ARRAYS. Neighbouring paralogues share GO terms and share haplotypes (the CRK cluster on Chr4 is
    the example), so one locus can carry a term. `n_loci` = hit genes in the term collapsed within 200 kb.

Sets: `all` (SNP + small-indel + SV hits), `snp`, `nonsnp` (SV + small indel) and `sv`; each against the genes
carrying a tested unit of the same classes. SNP hits are called from the production SNP scan with the same rule
(snp_units()). env: kmate. Compute node.
Writes results/gea_go_enrichment_{set}.csv and results/gea_go_gene_universe.csv.
"""
import os, sys, gzip, re
import numpy as np, pandas as pd
from scipy.stats import fisher_exact

HERE = os.path.dirname(os.path.abspath(__file__))
GEA = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, GEA)
import lib                                                       # noqa: E402

RES = lib.CONV_RESULTS
CACHE = f"{GEA}/r2_gea_nonsnp/phase1_replication/results/cache"
PROM = lib.PROM_BP                                 # the project promoter window
MIN_SIZE, MAX_SIZE = 5, 500
N_RESAMPLE = 2000
LOCUS_BP = 200_000
NS = {"biological_process": "BP", "molecular_function": "MF", "cellular_component": "CC"}


def load_obo(path):
    """term -> (name, namespace, parents over is_a + part_of); obsolete terms dropped."""
    T = {}
    for stanza in open(path).read().split("\n\n"):
        lines = stanza.strip().split("\n")
        if not lines or lines[0] != "[Term]":
            continue
        cur = dict(par=set(), alt=[])
        for line in lines[1:]:
            k, _, v = line.partition(": ")
            if k == "id": cur["id"] = v
            elif k == "name": cur["name"] = v
            elif k == "namespace": cur["ns"] = NS.get(v, v)
            elif k == "alt_id": cur["alt"].append(v)
            elif k == "is_a": cur["par"].add(v.split(" ")[0])
            elif k == "relationship" and v.startswith("part_of "): cur["par"].add(v.split(" ")[1])
            elif k == "is_obsolete" and v == "true": cur["obs"] = True
        if "id" in cur and not cur.get("obs"):
            T[cur["id"]] = cur
    return T


def ancestors(T):
    memo = {}
    def anc(t):
        if t in memo: return memo[t]
        out = {t}
        for p in T.get(t, {}).get("par", ()):
            if p in T: out |= anc(p)
        memo[t] = out
        return out
    sys.setrecursionlimit(10000)
    return {t: anc(t) for t in T}


def gene_go(T, A):
    """gene -> propagated GO terms, from the TAIR GAF (AGI from the synonym / object-name columns)."""
    agi = re.compile(r"\bAT[1-5MC]G\d{5}\b", re.I)
    alt = {a: t for t in T for a in T[t]["alt"]}                 # GAF rows can cite a merged term's old id
    G = {}
    with gzip.open(f"{CACHE}/tair.gaf.gz", "rt") as f:
        for line in f:
            if line.startswith("!"): continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 11 or "NOT" in c[3]: continue
            term = c[4] if c[4] in T else alt.get(c[4])
            if term is None: continue
            ids = {m.upper() for m in agi.findall("|".join([c[1], c[2], c[9], c[10]]))}
            for g in ids:
                G.setdefault(g, set()).update(A[term])
    return G


def assign_genes(U):
    """unit -> genes, gene body first, else 1 kb promoter (see docstring)."""
    G = lib.load_genes().drop_duplicates("gene")
    lo = U.pos.to_numpy(np.int64); hi = lo + np.maximum(U.ref_len.to_numpy(np.int64), 1) - 1
    out = [[] for _ in range(len(U))]
    body = np.zeros(len(U), bool)
    for ch, g in G.groupby("chrom"):
        m = np.flatnonzero(U.chrom.to_numpy() == ch)
        if not len(m): continue
        g = g.sort_values("start"); gs, ge, gn = g.start.to_numpy(), g.end.to_numpy(), g.gene.to_numpy()
        ps = np.where(g.strand == "+", gs - PROM, ge + 1); pe = np.where(g.strand == "+", gs - 1, ge + PROM)
        maxlen = int((ge - gs).max()) + 1
        for i in m:
            j0 = np.searchsorted(gs, lo[i] - maxlen); j1 = np.searchsorted(gs, hi[i], side="right")
            k = j0 + np.flatnonzero(ge[j0:j1] >= lo[i])
            if len(k):
                out[i] = list(gn[k]); body[i] = True
        o = np.argsort(ps); pss, pes, pgn = ps[o], pe[o], gn[o]
        for i in m:
            if body[i]: continue
            j1 = np.searchsorted(pss, hi[i], side="right"); j0 = np.searchsorted(pss, lo[i] - PROM - 1)
            k = j0 + np.flatnonzero(pes[j0:j1] >= lo[i])
            out[i] = list(pgn[k])
    return out, body


def loci(genes, gpos):
    """number of 200 kb loci among `genes` (single-linkage on gene start, per chromosome)."""
    p = gpos.reindex(list(genes)).dropna().sort_values(["chrom", "start"])
    n = 0
    for _, g in p.groupby("chrom"):
        s = g.start.to_numpy(); n += 1 + int((np.diff(s) > LOCUS_BP).sum())
    return n


def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p)
    q = np.empty(n); q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1)


def enrich(name, hit_genes, univ, GO, T, ntest, gpos, rng):
    bg = [g for g in univ if g in GO]
    hits = set(hit_genes) & set(bg)
    N, n = len(bg), len(hits)
    term_genes = {}
    for g in bg:
        for t in GO[g]:
            term_genes.setdefault(t, []).append(g)
    # resampling weights: P(gene is hit | its decile of tested-unit count), estimated over the background
    nt = pd.Series({g: ntest.get(g, 0) for g in bg})
    dec = pd.qcut(nt.rank(method="first"), 10, labels=False)
    rate = pd.Series([g in hits for g in bg], index=bg).groupby(dec).mean()
    w = dec.map(rate).to_numpy(float); w = w / w.sum()
    rows = []
    for t, gl in term_genes.items():
        if not (MIN_SIZE <= len(gl) <= MAX_SIZE): continue
        k = sum(g in hits for g in gl)
        if k == 0: continue
        p = fisher_exact([[k, n - k], [len(gl) - k, N - n - len(gl) + k]], alternative="greater")[1]
        rows.append(dict(set=name, ontology=T[t]["ns"], term=t, name=T[t]["name"], term_size=len(gl), hits=k,
                         expected=len(gl) * n / N, fold=k / (len(gl) * n / N), p=p,
                         hit_genes=";".join(sorted(g for g in gl if g in hits))))
    R = pd.DataFrame(rows)
    R["q"] = R.groupby("ontology").p.transform(bh)
    R = R.sort_values(["ontology", "p"]).reset_index(drop=True)
    # load-matched resampling for the BH-significant terms
    bgi = {g: i for i, g in enumerate(bg)}
    R["p_load_matched"] = np.nan; R["n_loci"] = np.nan
    sig = R.index[R.q < 0.05]
    if len(sig):
        draws = [rng.choice(N, n, replace=False, p=w) for _ in range(N_RESAMPLE)]
        for i in sig:
            members = np.array([bgi[g] for g in term_genes[R.at[i, "term"]]])
            mask = np.zeros(N, bool); mask[members] = True
            null = np.array([mask[d].sum() for d in draws])
            R.at[i, "p_load_matched"] = (1 + (null >= R.at[i, "hits"]).sum()) / (1 + N_RESAMPLE)
            R.at[i, "n_loci"] = loci(R.at[i, "hit_genes"].split(";"), gpos)
    print(f"\n=== {name}: {n:,} hit genes in a background of {N:,} annotated genes "
          f"({len(R):,} terms tested; BH q < 0.05: {int((R.q < 0.05).sum())})")
    return R


def snp_units():
    """Tested SNP records and their hit call, from the production SNP scan (tile_cr50/lfmm_snp_gen9_<axis>.csv): the
    landscape table's rule -- MAF > 0.05 and a block, Bonferroni 0.05 / n per axis, a hit on ANY of the 22 axes.
    Rows are matched across axes by ORDER (asserted identical), never by position: 2.14% of SNP positions carry more
    than one record. A SNP's gene depends only on its position, so the allele never matters downstream."""
    AXES = [f"bio{i}" for i in range(1, 20)] + ["pc1", "pc2", "pc3"]
    TILE = lib.GEA_TILE
    base, hit = None, None
    for ax in AXES:
        d = pd.read_csv(f"{TILE}/lfmm_snp_gen9_{ax}.csv", usecols=["chrom", "pos", "MAF", "block", "pval"])
        keep = (d.MAF > 0.05) & d.block.notna() & (d.block != "")
        if base is None:
            base = d.loc[keep, ["chrom", "pos"]].reset_index(drop=True); hit = np.zeros(len(base), bool); k0 = keep
        else:
            assert k0.equals(keep) and len(d) == len(k0), f"{ax}: SNP rows differ from bio1"
        p = d.pval[keep].to_numpy()
        hit |= p < 0.05 / len(p)
        print(f"  snp {ax}: running union {int(hit.sum()):,} hit records", flush=True)
    base["hit"] = hit
    base["unit"] = -1 - np.arange(len(base))                      # SNPs carry no unit id; negative, never colliding
    base["ref_len"] = 1; base["alt_len"] = 1; base["cls"] = "snp"; base["kind"] = "snp"
    return base


def main():
    U = pd.read_csv(f"{RES}/gea_hit_landscape.csv.gz",
                    usecols=["unit", "chrom", "pos", "ref_len", "alt_len", "cls", "kind", "hit"])
    U = U[U.kind.isin(["deletion", "insertion"])]
    U = pd.concat([U, snp_units()], ignore_index=True)
    U["genes"], U["in_body"] = assign_genes(U)
    E = U.explode("genes").dropna(subset=["genes"])
    print(f"{len(U):,} tested units (MNPs set aside); {int((U.genes.str.len() > 0).sum()):,} assigned to >= 1 gene "
          f"({int(U.in_body.sum()):,} gene body, the rest promoter)")
    print(U.groupby("cls").agg(tested=("hit", "size"), hits=("hit", "sum")).to_string())
    T = load_obo(f"{CACHE}/go-basic.obo"); A = ancestors(T); GO = gene_go(T, A)
    print(f"GO: {len(T):,} terms; {len(GO):,} annotated genes")
    gpos = lib.load_genes().drop_duplicates("gene").set_index("gene")[["chrom", "start"]]
    rng = np.random.default_rng(0); out = []
    for name, sel in [("all", E), ("snp", E[E.cls == "snp"]), ("nonsnp", E[E.cls != "snp"]), ("sv", E[E.cls == "sv"])]:
        univ = sorted(set(sel.genes)); hit = sorted(set(sel[sel.hit].genes))
        ntest = sel.groupby("genes").size().to_dict()
        R = enrich(name, hit, univ, GO, T, ntest, gpos, rng)
        R.to_csv(f"{RES}/gea_go_enrichment_{name}.csv", index=False)
        show = R[R.q < 0.05] if (R.q < 0.05).any() else R.groupby("ontology").head(8)
        print(show[["ontology", "term", "name", "term_size", "hits", "expected", "fold", "p", "q", "p_load_matched", "n_loci"]]
              .round({"expected": 1, "fold": 2}).to_string(index=False, formatters={"p": "{:.1e}".format, "q": "{:.2g}".format}))
    G = (E.groupby("genes").agg(n_tested=("unit", "size"), n_hit=("hit", "sum"),
                                classes=("cls", lambda s: ",".join(sorted(set(s)))))
         .rename_axis("gene").reset_index())
    G["annotated"] = G.gene.isin(GO)
    G.to_csv(f"{RES}/gea_go_gene_universe.csv", index=False)


if __name__ == "__main__":
    main()
