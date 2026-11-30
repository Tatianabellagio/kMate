#!/usr/bin/env python
"""Literature for each gene folder, from PubMed E-utilities and UniProt REST (public, no key), one file per folder in audit/lit/<name>.txt.
Two PubMed queries per gene, the AGI or symbol with Arabidopsis, then the same restricted to stress and climate terms; titles, years, PMIDs
and abstracts of the top hits. Symbols are ambiguous, so readers must check each hit is about this locus. Resumes where it stopped."""
import json, os, sys, time, urllib.parse, urllib.request
import pandas as pd
H = os.path.dirname(os.path.abspath(__file__)); OUT = f"{H}/lit2"; os.makedirs(OUT, exist_ok=True)
UA = {"User-Agent": "kmate-gene-audit/1.0 (academic; tbellg)"}
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
STRESS = "(stress OR heat OR cold OR freezing OR drought OR salt OR osmotic OR abscisic OR ABA OR flowering OR dormancy OR stomata OR temperature OR light OR herbivor* OR pathogen OR defense)"


def get(url, tries=4):
    for k in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=40) as r:
                return r.read().decode("utf8", "replace")
        except Exception as e:
            err = e; time.sleep(2 + 3 * k)
    return f"FETCH_ERROR {err}"


def esearch(term, n):
    s = get(f"{E}/esearch.fcgi?db=pubmed&retmode=json&sort=relevance&retmax={n}&term={urllib.parse.quote(term)}")
    time.sleep(.4)
    try:
        j = json.loads(s)["esearchresult"]
        return int(j["count"]), j["idlist"]
    except Exception:
        return -1, []


def abstracts(ids):
    if not ids:
        return "(no records)"
    s = get(f"{E}/efetch.fcgi?db=pubmed&rettype=abstract&retmode=text&id={','.join(ids)}")
    time.sleep(.4)
    return s


T = pd.read_csv(f"{H}/gene_audit_table_ordered.csv")
for r in T.itertuples():
    f = f"{OUT}/{r.name}.txt"
    if os.path.exists(f) and "FETCH_ERROR" not in open(f).read():
        continue
    agi, sym = str(r.gene) if str(r.gene) != "nan" else "", str(r.symbol)
    syms = [x for x in {sym, r.token} if x and x != "nan" and x.upper() != agi.upper()]
    # one query per token, then the union: a quoted token PubMed does not index empties a whole OR query
    toks = ([f"{agi}[All Fields]"] if agi else []) + [f'"{s}"[Title/Abstract]' for s in syms] or [f'"{r.token}"[All Fields]']
    n1 = n2 = 0; a = []; b = []
    for t in toks:
        k1, x = esearch(f"({t}) AND (Arabidopsis[All Fields])", 6); k2, y = esearch(f"({t}) AND (Arabidopsis[All Fields]) AND {STRESS}", 6)
        n1 += max(k1, 0); n2 += max(k2, 0); a += x; b += y
    ids = list(dict.fromkeys(b + a))[:8]
    u = get("https://rest.uniprot.org/uniprotkb/search?format=tsv&size=2&fields=accession,reviewed,protein_name,gene_names,cc_function,keyword,go_p&query=" + urllib.parse.quote(f"(gene:{agi or r.token}) AND (organism_id:3702)"))
    with open(f, "w") as fh:
        fh.write(f"# {r.name} symbol={sym} agi={agi}\n# PubMed: {n1} records summed over tokens for gene+Arabidopsis; {n2} also with stress or climate terms. Showing {len(ids)}. CHECK EACH IS THIS LOCUS.\n\n## UniProt\n{u[:3500]}\n\n## PubMed\n{abstracts(ids)[:16000]}\n")
    print(r.name, n1, n2, flush=True)
print("done", len(os.listdir(OUT)))
