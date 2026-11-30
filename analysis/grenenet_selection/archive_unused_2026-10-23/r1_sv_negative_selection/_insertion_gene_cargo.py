#!/usr/bin/env python
"""Insertions against Col-0: copy number, and the ones that carry gene sequence.

Re-reads the dc-megablast hits of every inserted sequence against TAIR10 (`_insertion_vs_tair10.py`,
results/sv_adaptive/blast/Chr*.tsv; e <= 1e-10, identity >= 70%) for the representative record of every
insertion EVENT in `sv_event_catalog.csv`, and adds two things the old classification did not keep:

  copy number    HSPs covering >= 50% / >= 80% of the inserted sequence. An insertion is absent from Col-0
                 at its own site, so every such HSP is a copy elsewhere. Library-free repeat evidence:
                 a sequence present in many near-full copies is a repeat whatever any TE library says.
  coding bp      per HSP, bases of the Col-0 hit that fall in protein-coding CDS (union of all isoforms'
                 CDS; TE genes carry no CDS rows in this GFF); per event the maximum over its HSPs.

and, for events that carry a known gene (`sv_event_gcargo.csv` gene_kind == "known": a TAIR10 gene with >= 50%
of its CDS inside the insertion in a carrier's assembly, `_sv_gcargo_classes.py`), the Col-0 source gene:
  gene           the protein-coding gene under the best HSP's midpoint ("" when the best HSP is not in a
                 protein-coding gene, e.g. a known gene + TE event whose best hit is a TE copy)
  cds_cov        fraction of that gene's CDS covered by the union of the event's HSPs on it -- 1 = the
                 whole coding sequence is in the insertion, a whole-gene copy
  ins_cov        fraction of the inserted sequence aligned to that gene (union of query intervals)
  pident         identity of the best HSP
plus the gene's GAF name (TAIR GO annotation file, the copy `annotate_genes_tair_uniprot.py` caches),
plant GO-slim biological-process terms, and 1001 Genomes rosette expression breadth (frac_expr).

The content class is NOT computed here: `cls` is passed through from `sv_event_gcargo.csv` (the project's one
TE / content classification); the old BLAST-based `seq_class` is retired.

Env: basic. Writes results/sv_adaptive/insertion_gene_cargo.csv (one row per insertion event).
"""
import gzip, os, sys
from collections import defaultdict
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import lib
from _sv_cds_genes import read_obo, ancestors, CACHE

SA = f"{HERE}/results/sv_adaptive"
EXPR = f"{lib.PROJ}/data/eqtl/expr_1001T_gene_summary_cpm.csv"      # the one expression rule (`lib.expression`)
COLS = ["q", "qlen", "s", "ss", "se", "pident", "alen", "evalue", "bits"]


def union(iv):
    if not iv:
        return []
    iv = sorted(iv); out = [list(iv[0])]
    for s, e in iv[1:]:
        if s <= out[-1][1] + 1: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return out


def main():
    g = pd.read_csv(lib.TAIR10_GENES_TE, sep="\t", header=None, comment="#",
                    names=["chrom", "src", "feat", "start", "end", "score", "strand", "frame", "attr"])
    g = g[g.chrom.isin(lib.CHROMS)]
    cds = g[g.feat == "CDS"].copy()
    cds["gene"] = cds.attr.str.extract(r"Parent=([^;,]+)")[0].str.replace(r"\.\d+$", "", regex=True)
    genes = g[g.feat == "gene"].assign(gene=lambda d: d.attr.str.extract(r"ID=([^;]+)")[0])
    genes = genes[genes.gene.isin(set(cds.gene))]
    gcds = {gid: union(list(zip(d.start, d.end))) for gid, d in cds.groupby("gene")}
    clen = {gid: sum(e - s + 1 for s, e in iv) for gid, iv in gcds.items()}
    # per chrom: genome-wide CDS union as a cumulative-coverage function, for vectorised overlap
    cum = {}
    for ch, d in cds.groupby("chrom"):
        iv = np.array(union(list(zip(d.start, d.end))))
        cum[ch] = (iv[:, 0], iv[:, 1], np.concatenate([[0], np.cumsum(iv[:, 1] - iv[:, 0] + 1)]))
    def cov_before(ch, x):          # CDS bases at positions < x
        st, en, cs = cum[ch]
        j = np.searchsorted(st, x, side="right") - 1
        out = np.where(j >= 0, cs[np.maximum(j, 0)] + np.clip(x - st[np.maximum(j, 0)], 0,
                                                                en[np.maximum(j, 0)] - st[np.maximum(j, 0)] + 1), 0)
        return out
    gstart = {ch: d.sort_values("start") for ch, d in genes.groupby("chrom")}
    print(f"protein-coding genes {len(genes):,}", flush=True)

    C = pd.read_csv(f"{SA}/sv_event_catalog.csv")
    C = C[C.kind == "ins"].merge(pd.read_csv(f"{SA}/sv_event_gcargo.csv", usecols=["key", "cls", "gene_kind"]),
                                 on="key", how="left")
    want = set(C.key); gdup = set(C.key[C.gene_kind == "known"])
    agg = defaultdict(lambda: [0, 0, 0, 0, 0.0])          # n_hsp, copies50, copies80, max_cds_bp, best_bits
    keep = []
    for ch in lib.CHROMS:
        for chunk in pd.read_csv(f"{SA}/blast/{ch}.tsv", sep="\t", names=COLS, chunksize=2_000_000,
                                 dtype={"q": str, "s": str}):
            chunk = chunk[chunk.q.isin(want)]
            if chunk.empty:
                continue
            lo = np.minimum(chunk.ss, chunk.se).to_numpy(); hi = np.maximum(chunk.ss, chunk.se).to_numpy()
            cb = np.zeros(len(chunk), int)
            for s in chunk.s.unique():
                if s in cum:
                    m = (chunk.s == s).to_numpy()
                    cb[m] = cov_before(s, hi[m] + 1) - cov_before(s, lo[m])
            chunk = chunk.assign(lo=lo, hi=hi, cds_bp=cb)
            f = chunk.alen / chunk.qlen
            a = chunk.assign(c50=(f >= .5).astype(int), c80=(f >= .8).astype(int)).groupby("q").agg(
                n=("q", "size"), c50=("c50", "sum"), c80=("c80", "sum"), mx=("cds_bp", "max"), bb=("bits", "max"))
            for q, r in a.iterrows():
                v = agg[q]; v[0] += r.n; v[1] += r.c50; v[2] += r.c80; v[3] = max(v[3], r.mx); v[4] = max(v[4], r.bb)
            keep.append(chunk[chunk.q.isin(gdup)])
        print(f"  parsed {ch}", flush=True)
    H = pd.concat(keep, ignore_index=True)
    # query intervals need the query coordinates, which the old outfmt did not keep: approximate the
    # inserted fraction aligned to the gene by the union of subject intervals inside the gene, capped at qlen
    rows = []
    for q, d in H.groupby("q"):
        b = d.loc[d.bits.idxmax()]; mid = (b.lo + b.hi) // 2; gid = ""
        gs = gstart.get(b.s)
        if gs is not None:
            m = gs[(gs.start <= mid) & (gs.end >= mid)]
            if len(m): gid = m.gene.iloc[0]
        if not gid:
            rows.append(dict(key=q, gene="", pident=b.pident)); continue
        gr = genes[genes.gene == gid].iloc[0]
        dd = d[(d.s == b.s) & (d.hi >= gr.start) & (d.lo <= gr.end)]
        su = union(list(zip(dd.lo, dd.hi)))
        ovl = sum(max(0, min(e, ce) - max(s, cs) + 1) for s, e in su for cs, ce in gcds[gid])
        span = sum(min(e, gr.end) - max(s, gr.start) + 1 for s, e in su)
        rows.append(dict(key=q, gene=gid, cds_len=clen[gid], gene_len=gr.end - gr.start + 1,
                         cds_cov=min(ovl / clen[gid], 1), gene_cov=min(span / (gr.end - gr.start + 1), 1),
                         ins_cov=min(span / b.qlen, 1), pident=b.pident))
    G = pd.DataFrame(rows)

    terms = read_obo(f"{CACHE}/go-basic.obo"); anc = ancestors(terms)
    slim = {t["id"]: t["name"] for t in read_obo(f"{CACHE}/goslim_plant.obo").values()
            if "id" in t and t.get("ns") == "biological_process"}
    gaf = pd.read_csv(gzip.open(f"{CACHE}/tair.gaf.gz", "rt"), sep="\t", comment="!", header=None,
                      usecols=[1, 3, 4, 8, 9], names=["gene", "qual", "go", "aspect", "name"], dtype=str)
    gaf = gaf[~gaf.qual.fillna("").str.contains("NOT")]
    gname = gaf.drop_duplicates("gene").set_index("gene").name
    GS = defaultdict(set)
    for gid, go in zip(gaf.gene, gaf.go):
        for a in anc(go):
            if a in slim: GS[gid].add(slim[a])
    X = pd.read_csv(EXPR).set_index("gene").frac_expr_noMU
    G["gene_name"] = G.gene.map(gname); G["slim_bp"] = G.gene.map(lambda x: ";".join(sorted(GS.get(x, ()))))
    G["frac_expr"] = G.gene.map(X)

    A = pd.DataFrame([(k, *v) for k, v in agg.items()],
                     columns=["key", "n_hsp", "copies50", "copies80", "max_cds_bp", "best_bits"])
    out = C[["key", "chrom", "pos", "size_bp", "n_carriers", "n_called", "context", "gene",
             "cls", "passes", "carrier_bio1"]].rename(columns={"gene": "site_gene"}).merge(
        A, on="key", how="left").merge(G, on="key", how="left")
    for c in ("n_hsp", "copies50", "copies80", "max_cds_bp"):
        out[c] = out[c].fillna(0).astype(int)
    out.to_csv(f"{SA}/insertion_gene_cargo.csv", index=False)
    gd = out[out.key.isin(gdup)]
    print(f"\nwrote {SA}/insertion_gene_cargo.csv: {len(out):,} insertion events "
          f"({int(out.passes.sum()):,} passing)")
    print(f"known-gene events {len(gd):,}: source gene assigned {int((gd.gene.fillna('') != '').sum()):,}; "
          f"whole-CDS copies (cds_cov >= 0.9) {int((gd.cds_cov >= .9).sum()):,}")


if __name__ == "__main__":
    main()
