#!/usr/bin/env python
"""Which genes carry SVs in their coding sequence? Gene-level table + plant GO-slim enrichment.

Events: every passing SV event (Truvari event, called in >= 90% of founders, >= 2 carriers of the minor allele -- the burden
model's input) located in CDS (the catalogue's `context`, the project's location rule `lib.locate`: an SV sits where its two
flanking bases sit, the catalogue's flank_left / flank_right). Each event is assigned to every gene whose CDS (any
isoform) contains one of those flanking bases, so gene and location agree; the event x gene pairs are written to
cds_sv_event_genes.csv, the one assignment the later CDS scripts read. Gene models: `lib.gene_models()` (TAIR10 without
the TE-derived "protein-coding" genes of `tair10_te_derived_genes.csv`; TE genes have no CDS rows), the models of the
location rule, so neither can be hit. Content per event from the master table sv_event_classes.csv (`te`: at least half
of the SV's sequence masked as TE; `te_superfamily` / `te_family` for the LTR flag and the family list).

Background: every protein-coding gene (a `gene` feature with >= 1 CDS row) with at least one plant GO-slim
biological-process term (the enrichment's universe). A gene's CDS length = union of
its CDS intervals over all isoforms.

Annotation: TAIR GO annotations (GO Consortium GAF, the cached copy `annotate_genes_tair_uniprot.py` uses),
NOT-qualified annotations dropped, propagated up is_a / part_of in go-basic.obo and mapped to the plant GO
slim (goslim_plant.obo). Gene names / descriptions are the GAF's DB_Object_Name.

Enrichment is LENGTH-MATCHED: a gene with more coding sequence is a bigger target, so the null for each slim
term is the term's frequency among random background genes drawn with the same CDS-length distribution as
the hit genes (20 CDS-length quantile bins, 20,000 draws). A second null also matches ANNOTATION DEPTH (distinct GO
terms per gene, 5 bins, x 10 length bins): hit genes are much less studied, which on its own depletes every term;
the depth-matched null removes that, so what remains is term-specific. Column `null` says which. Reported: observed share, expected share, ratio,
two-sided empirical p, and Benjamini-Hochberg q over the slim terms tested.

Env: basic. Writes results/sv_adaptive/cds_sv_genes.csv (per gene) and cds_sv_goslim.csv (per term x set).
"""
import gzip, os, re, sys
from collections import defaultdict
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import lib

SA = lib.SV_ADAPTIVE                     # the panel version's SV layer (KMATE_PANEL; arch3: results/sv_adaptive)
CACHE = f"{lib.GEA}/r2_gea_nonsnp/phase1_replication/results/cache"
NB, NDRAW, SEED = 20, 20000, 1


def read_obo(path):
    terms, cur = {}, None
    for line in open(path):
        line = line.rstrip("\n")
        if line == "[Term]":
            cur = {"parents": set()}; continue
        if line.startswith("[") and line != "[Term]":
            cur = None; continue
        if cur is None:
            continue
        if line.startswith("id: GO:"):
            cur["id"] = line[4:]; terms[cur["id"]] = cur
        elif line.startswith("name: "):
            cur["name"] = line[6:]
        elif line.startswith("namespace: "):
            cur["ns"] = line[11:]
        elif line.startswith("is_a: "):
            cur["parents"].add(line[6:16])
        elif line.startswith("relationship: part_of "):
            cur["parents"].add(line[22:32])
        elif line.startswith("is_obsolete: true"):
            cur["obsolete"] = True
    return terms


def ancestors(terms):
    memo = {}
    def anc(t):
        if t in memo:
            return memo[t]
        out = {t}
        for p in terms.get(t, {}).get("parents", ()):
            out |= anc(p)
        memo[t] = out
        return out
    return anc


def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p)
    q = np.empty(n); q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1)


def main():
    # --- genes and their CDS ------------------------------------------------------------------------
    g = lib.gene_models()                      # the location rule's gene models: TE-derived "genes" removed
    cds = g[g.feat == "CDS"].copy()
    cds["gene"] = cds.attr.str.extract(r"Parent=([^;,]+)")[0].str.replace(r"\.\d+$", "", regex=True)
    genes = g[g.feat == "gene"].assign(gene=lambda d: d.attr.str.extract(r"ID=([^;]+)")[0])
    pc = set(cds.gene) & set(genes.gene)
    cds = cds[cds.gene.isin(pc)]
    clen = {}
    for gid, d in cds.groupby("gene"):
        iv = sorted(zip(d.start, d.end)); tot = 0; s0, e0 = iv[0]
        for s, e in iv[1:]:
            if s <= e0 + 1: e0 = max(e0, e)
            else: tot += e0 - s0 + 1; s0, e0 = s, e
        clen[gid] = tot + e0 - s0 + 1
    print(f"protein-coding genes: {len(pc):,}", flush=True)

    # --- passing SV events overlapping CDS ------------------------------------------------------------
    C = pd.read_csv(f"{SA}/sv_event_catalog.csv")
    C = C[C.passes & (C.context == "CDS")]
    K = pd.read_csv(f"{SA}/sv_event_classes.csv", usecols=["key", "te", "te_superfamily", "te_family"])
    E = C.merge(K, on="key", how="left", validate="1:1")
    assert len(E) == len(C) and E.te.notna().all(), "passing CDS events without a class in sv_event_classes.csv"
    E["lf"], E["rf"] = E.flank_left, E.flank_right                 # the two flanking bases (catalogue)
    E["content"] = np.where(E.te.astype(bool), "TE", "nonTE")
    E["ltr"] = E.te_superfamily.fillna("").str.startswith("LTR") & (E.content == "TE")
    E["top_superfamily"], E["top_family"] = E.te_superfamily, E.te_family
    hits = []
    for ch, d in E.groupby("chrom"):
        c = cds[cds.chrom == ch]
        for r in d.itertuples():
            m = c[((c.start <= r.lf) & (c.end >= r.lf)) | ((c.start <= r.rf) & (c.end >= r.rf))].gene.unique()
            for gid in m:
                hits.append((r.key, gid))
    H = pd.DataFrame(hits, columns=["key", "gene"]).merge(
        E[["key", "chrom", "pos", "kind", "size_bp", "content", "ltr", "top_superfamily", "top_family",
           "n_carriers", "n_called"]], on="key")
    H[["key", "gene"]].to_csv(f"{SA}/cds_sv_event_genes.csv", index=False)      # read by `_cds_sv_carrier_expression.py`
    nohit = set(E.key) - set(H.key)
    print(f"passing CDS events: {len(E):,}; mapped to a gene: {H.key.nunique():,}; not mapped: {len(nohit)} "
          f"(should be 0: L_CDS and the gene come from the same flanking bases)",
          flush=True)

    # --- annotation -------------------------------------------------------------------------------------
    terms = read_obo(f"{CACHE}/go-basic.obo"); anc = ancestors(terms)
    slim = {t["id"]: t["name"] for t in read_obo(f"{CACHE}/goslim_plant.obo").values()
            if "id" in t and t.get("ns") == "biological_process"}
    gaf = pd.read_csv(gzip.open(f"{CACHE}/tair.gaf.gz", "rt"), sep="\t", comment="!", header=None,
                      usecols=[1, 3, 4, 8, 9], names=["gene", "qual", "go", "aspect", "name"], dtype=str)
    gaf = gaf[~gaf.qual.fillna("").str.contains("NOT")]
    gname = gaf.drop_duplicates("gene").set_index("gene").name
    GS = defaultdict(set)
    for gid, go in zip(gaf.gene, gaf.go):
        if gid in pc:
            for a in anc(go):
                if a in slim:
                    GS[gid].add(a)
    ann = {gid for gid in pc if GS.get(gid)}
    ndepth = gaf.drop_duplicates(["gene", "go"]).groupby("gene").size()       # annotation depth: distinct GO terms, all aspects
    print(f"protein-coding genes with >= 1 plant-slim BP term: {len(ann):,}", flush=True)

    # --- per-gene table -----------------------------------------------------------------------------------
    gt = pd.DataFrame({"gene": sorted(pc)})
    gt["cds_len"] = gt.gene.map(clen); gt["name"] = gt.gene.map(gname)
    agg = H.groupby("gene").agg(n_events=("key", "nunique"), n_TE=("content", lambda s: int((s == "TE").sum())),
                                n_nonTE=("content", lambda s: int((s == "nonTE").sum())),
                                n_ins=("kind", lambda s: int((s == "ins").sum())),
                                n_del=("kind", lambda s: int((s == "del").sum())),
                                n_LTR=("ltr", "sum"),
                                families=("top_family", lambda s: ";".join(sorted(set(s.dropna().astype(str))))))
    gt = gt.merge(agg, on="gene", how="left").fillna({c: 0 for c in agg.columns if c != "families"})
    gt["slim_bp"] = gt.gene.map(lambda x: ";".join(sorted(slim[t] for t in GS.get(x, ()))))
    gt["n_go"] = gt.gene.map(ndepth).fillna(0).astype(int)
    gt.to_csv(f"{SA}/cds_sv_genes.csv", index=False)

    # --- length-matched slim enrichment -----------------------------------------------------------------
    B = gt[gt.gene.isin(ann)].reset_index(drop=True)
    B["lbin"] = pd.qcut(B.cds_len, NB, labels=False, duplicates="drop")
    # second null: strata of CDS length (10 bins) x annotation depth (5 bins of distinct GO terms per gene), so a term
    # is compared among genes equally long AND equally well studied -- hit genes are much less annotated
    B["dbin"] = pd.qcut(B.cds_len, 10, labels=False, duplicates="drop") * 10 + \
        pd.qcut(B.n_go.rank(method="first"), 5, labels=False)
    T = sorted({t for gid in B.gene for t in GS[gid]})
    M = np.array([[t in GS[gid] for t in T] for gid in B.gene], dtype=bool)        # genes x terms
    rng = np.random.default_rng(SEED)
    rows = []
    for setname, mask in (("any CDS SV", B.n_events > 0), ("TE content", B.n_TE > 0),
                          ("non-TE content", B.n_nonTE > 0), ("LTR (Copia/Gypsy) content", B.n_LTR > 0),
                          ("insertion", B.n_ins > 0), ("deletion", B.n_del > 0)):
        mask = mask.to_numpy(); hit = np.flatnonzero(mask)
        if len(hit) < 10:
            continue
        obs = M[hit].mean(0)
        for nullname, col in (("length", "lbin"), ("length + annotation depth", "dbin")):
            st = B[col].to_numpy(); bins = {b: np.flatnonzero(st == b) for b in np.unique(st)}
            need = pd.Series(st[hit]).value_counts()
            null = np.zeros((NDRAW, len(T)))
            for k in range(NDRAW):
                pick = np.concatenate([rng.choice(bins[b], n, replace=True) for b, n in need.items()])
                null[k] = M[pick].mean(0)
            exp = null.mean(0)
            p = np.minimum(1, 2 * np.minimum((null >= obs).mean(0), (null <= obs).mean(0)) + 1 / NDRAW)
            for j, t in enumerate(T):
                rows.append(dict(set=setname, null=nullname, n_genes=len(hit), term=slim[t], go=t, n_term_hit=int(M[hit, j].sum()),
                                 n_term_bg=int(M[:, j].sum()), obs=obs[j], exp=exp[j], ratio=obs[j] / exp[j] if exp[j] else np.nan,
                                 p=p[j]))
    S = pd.DataFrame(rows)
    S["q"] = S.groupby(["set", "null"]).p.transform(bh)
    S.to_csv(f"{SA}/cds_sv_goslim.csv", index=False)
    print(f"\nwrote {SA}/cds_sv_genes.csv ({len(gt):,} genes, {int((gt.n_events > 0).sum()):,} hit) and cds_sv_goslim.csv")
    for s, d in S[S.null == "length + annotation depth"].groupby("set", sort=False):
        d = d[(d.n_term_hit >= 5)].sort_values("p")
        print(f"\n== {s} ({d.n_genes.iloc[0]} genes) -- top terms by p")
        print(d.head(12)[["term", "n_term_hit", "obs", "exp", "ratio", "p", "q"]].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
