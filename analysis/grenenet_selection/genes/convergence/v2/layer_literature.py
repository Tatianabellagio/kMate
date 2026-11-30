#!/usr/bin/env python
"""v2 layer -- is there published work tying the candidate gene to stress response or climate adaptation?

Gene-level, two sources, both restricted to papers ABOUT the gene (no free-text symbol search: symbols such as SVP, PCN or APR2 are
ambiguous, and a text match is not a paper about the locus):

  A  GO (TAIR GAF, GO Consortium mirror; cached in r2_gea_nonsnp/phase1_replication/results/cache/): annotations of the gene to a term in
     one of the categories below, with an EXPERIMENTAL evidence code and the paper (PMID) behind it.
       functional  EXP IDA IPI IMP IGI HTP HDA HMP HGI   (mutant, interaction, direct assay)
       expression  IEP HEP                               (the gene's expression responds -- weaker: induction is not function)
     categories = the term or any descendant (is_a / part_of, go-basic.obo):
       abiotic     response to abiotic stimulus GO:0009628, response to oxidative stress GO:0006979, response to abscisic acid GO:0009737
       biotic      response to biotic stimulus GO:0009607
       phenology   vernalization response GO:0010048, photoperiodism GO:0009648, circadian rhythm GO:0007623, regulation of timing of
                   transition from vegetative to reproductive phase GO:0048510, vegetative to reproductive phase transition of meristem GO:0010228
  B  PubMed: the papers NCBI Gene links to the locus (gene -> pubmed, mostly TAIR-curated), filtered by term sets:
       abiotic     cold / freezing / heat / temperature / drought / dehydration / osmotic / salt / abiotic stress / oxidative stress / ... (TITLE)
       biotic      pathogen / immunity / defense / resistance to a pathogen or herbivore
       adaptation  climate / (local) adaptation / natural variation / latitude / altitude / GWAS / QTL / flowering time / vernalization (TITLE)
     n papers per set, and up to 3 example PMIDs + titles per set (most recent first). Every set also requires Arabidopsis (title/abstract
     or MeSH): the gene -> pubmed links include papers on homologs in other species.

L_lit (one line of evidence) = a GO-functional abiotic or phenology annotation, OR >= 1 gene-linked paper in the abiotic or adaptation set.
lit_level grades it: GO_functional+paper > GO_functional > paper_title. Terms are matched in the TITLE only (2026-10-11): in
title+abstract, papers that only mention a stress word counted.
Biotic is reported, not counted (the question is climate). A well-studied gene collects papers more easily than an uncharacterised one,
so the absence of L_lit is not evidence against a gene.

Output: results{lib.VSUF}/candidate_list_v2_events_cr50/v2_layer_literature.csv (KMATE_PANEL) (+ a JSON cache of NCBI replies beside it,
so a rerun resumes; a new folder starts from a copy of the arch3 list's cache). GO GAF / OBO caches are shared (panel-independent).
Needs outbound HTTPS (savio4 compute nodes). NCBI without an API key: <= 3 requests/s, so ~30 min for ~950 genes.
env: kmate.
"""
import os, sys, json, gzip, time, re, shutil, urllib.parse, urllib.request
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)); CONV = os.path.dirname(HERE)
GS = os.path.abspath(os.path.join(CONV, "..", ".."))
sys.path.insert(0, GS)
import lib                                                       # noqa: E402  (the panel guard; KMATE_PANEL)
V2 = os.environ.get("V2_DIR", os.path.join(CONV, f"results{lib.VSUF}", "candidate_list_v2_events_cr50"))  # the panel version's   # V2_DIR: run on another pool (e.g. hidden variants)
CACHE_DIR = f"{GS}/r2_gea_nonsnp/phase1_replication/results/cache"
GAF, OBO = f"{CACHE_DIR}/tair.gaf.gz", f"{CACHE_DIR}/go-basic.obo"
NCBI_CACHE = f"{V2}/_literature_ncbi_cache.json"
# NCBI replies are panel-independent: a new folder is seeded from the arch3 list's cache (copied, never written back), so a gene's
# literature differs between panel versions only if the gene does, not because PubMed was queried on another day
SEED_CACHE = f"{CONV}/results/candidate_list_v2_events_cr50/_literature_ncbi_cache.json"
EU = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
UA = {"User-Agent": "kmate-literature-layer/0.1 (academic research)"}

FUNC = {"EXP", "IDA", "IPI", "IMP", "IGI", "HTP", "HDA", "HMP", "HGI"}
EXPR = {"IEP", "HEP"}
ROOTS = {"abiotic": ["GO:0009628", "GO:0006979", "GO:0009737"],
         "biotic": ["GO:0009607"],
         "phenology": ["GO:0010048", "GO:0009648", "GO:0007623", "GO:0048510", "GO:0010228"]}
# NCBI's gene -> pubmed links include papers on homologs in other species (mango / pine SVP for AT2G22540): the paper must be an
# Arabidopsis paper -- Arabidopsis in the title, or in the abstract / MeSH with no other plant species named in the title
OTHER = ("rice Oryza maize Zea wheat Triticum barley Hordeum sorghum tomato Solanum potato tobacco Nicotiana soybean Glycine "
         "Medicago cotton Gossypium Brassica rapeseed canola Populus poplar Pinus pine mango Mangifera grape grapevine Vitis apple Malus "
         "Physcomitrella Physcomitrium moss Chlamydomonas Marchantia cassava cucumber pepper Capsicum citrus banana peanut Arachis")
ARA = "Arabidopsis[ti] OR ((Arabidopsis[tiab] OR Arabidopsis[mh]) NOT (" + " OR ".join(f"{w}[ti]" for w in OTHER.split()) + "))"
# 2026-10-11 tightening: terms must be in the TITLE (title+abstract matched papers that only mention the word -- a cell-wall network,
# Moco biosynthesis, an aquaporin interactome counted as "abiotic stress"); MeSH dropped for the same reason; "accessions" / "ecotypes"
# dropped from adaptation (they matched any paper that used several accessions)
_t = lambda *w: " OR ".join(f"{x}[ti]" for x in w)
TERMS = {
    "abiotic": _t("cold", "freezing", "chilling", '"low temperature"', "heat", "thermotolerance", '"high temperature"', "temperature",
                  "thermomorphogenesis", "drought", '"water deficit"', '"water stress"', "dehydration", "osmotic", "salt", "salinity",
                  '"abiotic stress"', '"oxidative stress"', "hypoxia", "submergence", "flooding", '"UV-B"', '"high light"', "frost"),
    "biotic": _t("pathogen*", "immunity", "immune", '"disease resistance"', "defense", "defence", "Pseudomonas", "Botrytis",
                 "herbivor*", "fungal", "bacterial"),
    "adaptation": _t("climate", '"local adaptation"', "adaptation", '"natural variation"', '"natural genetic variation"', "latitud*",
                     "altitud*", '"genome-wide association"', "GWAS", "QTL", '"flowering time"', "vernalization"),
}


# ---------------- A: GO ----------------
def go_closure():
    parents, names, cur = {}, {}, None
    for line in open(OBO):
        line = line.rstrip("\n")
        if line == "[Term]":
            cur = None
        elif line.startswith("id: GO:"):
            cur = line[4:]; parents[cur] = set()
        elif cur and line.startswith("name: "):
            names[cur] = line[6:]
        elif cur and line.startswith("is_a: "):
            parents[cur].add(line[6:16])
        elif cur and line.startswith("relationship: part_of "):
            parents[cur].add(line[22:32])
    cat = {}
    for t in parents:
        seen, stack = set(), [t]
        while stack:
            x = stack.pop()
            if x in seen:
                continue
            seen.add(x); stack.extend(parents.get(x, ()))
        for c, roots in ROOTS.items():
            if seen & set(roots):
                cat.setdefault(t, set()).add(c)
    return cat, names


def go_layer(genes):
    cat, names = go_closure()
    rows = []
    with gzip.open(GAF, "rt") as fh:
        for line in fh:
            if line.startswith("!"):
                continue
            f = line.rstrip("\n").split("\t")
            agi, qual, go, ref, ev = f[1].upper(), f[3], f[4], f[5], f[6]
            if agi not in genes or "NOT" in qual or go not in cat or (ev not in FUNC and ev not in EXPR):
                continue
            pm = [r for r in ref.split("|") if r.startswith("PMID:")]
            for c in cat[go]:
                rows.append(dict(gene=agi, cat=c, kind="functional" if ev in FUNC else "expression", term=names.get(go, go),
                                 pmid=";".join(p[5:] for p in pm)))
    A = pd.DataFrame(rows)
    out = {}
    for g, d in A.groupby("gene"):
        o = {}
        for c in ROOTS:
            for k in ("functional", "expression"):
                q = d[(d.cat == c) & (d.kind == k)]
                o[f"go_{c}_{k}"] = int(len(q.term.unique()))
                if k == "functional":
                    o[f"go_{c}_terms"] = "; ".join(sorted(q.term.unique())[:6])
                    o[f"go_{c}_pmids"] = ";".join(sorted({p for x in q.pmid for p in x.split(";") if p})[:6])
        out[g] = o
    return out


# ---------------- B: PubMed ----------------
_last = [0.0]


def eutil(path, params, cache):
    key = path + "?" + urllib.parse.urlencode(sorted(params.items()))
    if key in cache:
        return cache[key]
    for attempt in range(5):
        wait = 0.36 - (time.time() - _last[0])
        if wait > 0:
            time.sleep(wait)
        _last[0] = time.time()
        try:
            req = urllib.request.Request(f"{EU}/{path}", data=urllib.parse.urlencode({**params, "tool": "kmate_lit"}).encode(), headers=UA)
            with urllib.request.urlopen(req, timeout=60) as r:
                js = json.loads(r.read().decode())
            cache[key] = js
            return js
        except Exception as e:                                   # 429 / transient network: back off and retry
            time.sleep(2 ** attempt)
            err = e
    raise RuntimeError(f"NCBI failed for {key}: {err}")


def pubmed_layer(genes):
    os.makedirs(V2, exist_ok=True)
    if not os.path.exists(NCBI_CACHE) and os.path.exists(SEED_CACHE) and os.path.realpath(SEED_CACHE) != os.path.realpath(NCBI_CACHE):
        shutil.copy(SEED_CACHE, NCBI_CACHE)
    cache = json.load(open(NCBI_CACHE)) if os.path.exists(NCBI_CACHE) else {}
    out = {}
    for i, g in enumerate(genes):
        o = {}
        ids = eutil("esearch.fcgi", {"db": "gene", "term": f"{g}[sym] OR {g}[Gene Name]", "retmode": "json"}, cache)["esearchresult"]["idlist"]
        if not ids:
            o["pubmed_status"] = "no NCBI Gene record"; out[g] = o; continue
        ln = eutil("elink.fcgi", {"dbfrom": "gene", "db": "pubmed", "id": ids[0], "linkname": "gene_pubmed", "retmode": "json"}, cache)
        pm = [x for ls in ln.get("linksets", []) for d in ls.get("linksetdbs", []) for x in d.get("links", [])]
        o["pubmed_status"] = "ok"; o["n_papers_gene"] = len(pm)
        tops = {}
        for c, terms in TERMS.items():
            if not pm:
                o[f"lit_{c}_n"] = 0; continue
            r = eutil("esearch.fcgi", {"db": "pubmed", "term": f"({','.join(pm)}[uid]) AND ({ARA}) AND ({terms})", "retmax": "200",
                                       "sort": "pub_date", "retmode": "json"}, cache)["esearchresult"]
            o[f"lit_{c}_n"] = int(r["count"]); tops[c] = r["idlist"][:3]
        want = sorted({p for v in tops.values() for p in v})
        if want:
            sm = eutil("esummary.fcgi", {"db": "pubmed", "id": ",".join(want), "retmode": "json"}, cache)["result"]
            for c, v in tops.items():
                o[f"lit_{c}_examples"] = " | ".join(f"PMID {p} ({sm[p].get('pubdate', '')[:4]}): {sm[p].get('title', '')}" for p in v if p in sm)
        out[g] = o
        if (i + 1) % 50 == 0:
            json.dump(cache, open(NCBI_CACHE, "w")); print(f"  pubmed {i + 1}/{len(genes)}", flush=True)
    json.dump(cache, open(NCBI_CACHE, "w"))
    return out


def main():
    G = pd.read_csv(f"{V2}/v2_functional_units.csv").target_gene.dropna().str.upper().unique().tolist()
    print(f"{len(G)} candidate genes", flush=True)
    A = go_layer(set(G)); print(f"GO: {len(A)} genes with an experimental annotation in a category", flush=True)
    B = pubmed_layer(G)
    D = pd.DataFrame([{"gene": g, **A.get(g, {}), **B.get(g, {})} for g in G])
    for c in ROOTS:
        for k in ("functional", "expression"):
            D[f"go_{c}_{k}"] = D.get(f"go_{c}_{k}", pd.Series(0, index=D.index)).fillna(0).astype(int)
    for c in TERMS:
        D[f"lit_{c}_n"] = D.get(f"lit_{c}_n", pd.Series(0, index=D.index)).fillna(0).astype(int)
    go_f = (D.go_abiotic_functional > 0) | (D.go_phenology_functional > 0)
    pm_t = (D.lit_abiotic_n > 0) | (D.lit_adaptation_n > 0)
    D["L_lit"] = go_f | pm_t
    # strength: a curated experimental GO annotation (mutant / assay, with its paper) outranks a paper whose title matches
    D["lit_level"] = np.select([go_f & pm_t, go_f, pm_t], ["GO_functional+paper", "GO_functional", "paper_title"], "none")
    D.to_csv(f"{V2}/v2_layer_literature.csv", index=False)
    print(f"\nL_lit: {int(D.L_lit.sum())} of {len(D)} genes | GO functional abiotic {(D.go_abiotic_functional > 0).sum()}, "
          f"phenology {(D.go_phenology_functional > 0).sum()} | PubMed abiotic {(D.lit_abiotic_n > 0).sum()}, "
          f"adaptation {(D.lit_adaptation_n > 0).sum()}, biotic {(D.lit_biotic_n > 0).sum()} | no NCBI Gene record "
          f"{(D.get('pubmed_status') == 'no NCBI Gene record').sum()}")
    print(f"wrote {V2}/v2_layer_literature.csv")


if __name__ == "__main__":
    main()
