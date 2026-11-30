#!/usr/bin/env python
"""Candidate genes by BIOLOGICAL THEME: which genes of the current catalog (genes/candidates/INDEX.csv, built by
v2/build_catalog.py; rank, section, folder, dossier status) have a curated role in flowering, circadian / light, temperature,
water / ABA / salt, oxidative stress or defense.

Themes are GO biological-process terms, matched on the gene's TAIR GO annotations propagated to every ancestor (is_a,
part_of), so "response to freezing" counts as cold and "photoperiodism, flowering" as flowering. Each theme hit is
marked EXPERIMENTAL if at least one annotation behind it carries an experimental evidence code (EXP IDA IPI IMP IGI IEP
and the high-throughput HTP HDA HMP HGI HEP), otherwise ELECTRONIC / inferred only (IEA ISS ISO ISA ISM IGC IBA RCA TAS
NAS IC ...): Arabidopsis GO carries much inference, and a theme resting on it alone is a weaker lead.
Name / symbol keywords (dissection/theme_filter.py's patterns) count only as "name only" support. The catalog's own
text-matched theme is carried alongside for comparison.

Per gene: the lead variant = the catalog's best unit (results/candidate_list_v2_events_cr50: v2_candidate_list best_unit
-> v2_unit_evidence, the same unit the dossiers use), with position, class, region, size, best axis, every GEA-significant axis, carriers / call rate; the pool's
evidence counts (n_independent, n_evidence, clusters, GWAS gardens); whether a full dossier exists in genes/figures/.

GO files: the annotator's cache (r2_gea_nonsnp/phase1_replication/results/cache/{tair.gaf.gz, go-basic.obo}); no network.
Writes results/theme_candidates.csv (one row per gene x theme) and prints each theme's genes, strongest first.
env: basic (pandas). Compute node; < 1 min.
"""
import gzip, os, re
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
GEA = os.path.abspath(os.path.join(HERE, "..", ".."))
CACHE = f"{GEA}/r2_gea_nonsnp/phase1_replication/results/cache"
INDEX = os.path.abspath(os.path.join(HERE, "..", "candidates", "INDEX.csv"))

THEMES = {   # theme -> GO BP roots; a gene is in the theme if any annotation's ancestors include one
    "flowering": ["GO:0009908", "GO:0009909", "GO:0048573", "GO:0010228", "GO:0010048", "GO:0048510"],
    "circadian_light": ["GO:0007623", "GO:0042752", "GO:0009648", "GO:0009416", "GO:0009640", "GO:0010017"],
    "temperature": ["GO:0009409", "GO:0050826", "GO:0009408", "GO:0009266"],
    "water_aba_salt": ["GO:0009414", "GO:0009737", "GO:0009738", "GO:0009651", "GO:0006970", "GO:0042631"],
    "oxidative": ["GO:0006979", "GO:0000302"],
    "defense": ["GO:0006952", "GO:0009620", "GO:0042742", "GO:0009617"],
}
EXP = {"EXP", "IDA", "IPI", "IMP", "IGI", "IEP", "HTP", "HDA", "HMP", "HGI", "HEP"}
KEYWORDS = {   # fallback name match, as dissection/theme_filter.py
    "flowering": r"flowering|florig|\bMADS\b|\bAGL\d|\bFLC\b|CONSTANS|\bSOC1\b|\bSVP\b|vernaliz|floral|photoperiod|"
                 r"\bFT\b|GIGANTEA|FRIGIDA|APETALA|LEAFY|\bMAF\d|AGAMOUS",
    "circadian_light": r"circadian|clock|\bCCA1\b|\bLHY\b|\bTOC1\b|pseudo-response regulat|\bPRR\d|EARLY FLOWERING|"
                       r"\bELF\d|\bLUX\b|zeitlupe|phytochrome|cryptochrome|photoreceptor|\bPIF\d|phototropin",
    "temperature": r"\bcold\b|\bheat\b|temperature|freezing|chilling|heat shock|\bHSP\d|\bHSF|\bCBF\d|\bDREB|C-repeat",
    "water_aba_salt": r"drought|abscisic|\bABA\b|osmotic|\bsalt\b|dehydr|desiccation|\bLEA\b|late embryogenesis|"
                      r"\bRD\d\d|aquaporin",
    "oxidative": r"oxidative|reactive oxygen|glutathione|peroxidas|catalase|superoxide|thioredoxin",
    "defense": r"disease resistance|defen[cs]|pathogen|\bNLR\b|\bTIR-NBS|\bCC-NBS",
}


def load_obo(path):
    T, cur = {}, None
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line == "[Term]": cur = {"parents": set(), "alt": []}; continue
            if line.startswith("[") and line.endswith("]"): cur = None; continue
            if cur is None or ":" not in line: continue
            k, v = line.split(": ", 1) if ": " in line else (line, "")
            if k == "id": T[v] = cur; cur["id"] = v
            elif k == "name": cur["name"] = v
            elif k == "is_a": cur["parents"].add(v.split()[0])
            elif k == "relationship" and v.startswith("part_of "): cur["parents"].add(v.split()[1])
            elif k == "alt_id": cur["alt"].append(v)
    return T


def ancestors(T, t, memo):
    if t in memo: return memo[t]
    out = {t}
    for p in T.get(t, {}).get("parents", ()):
        if p in T: out |= ancestors(T, p, memo)
    memo[t] = out; return out


def main():
    T = load_obo(f"{CACHE}/go-basic.obo"); alt = {a: t for t in T for a in T[t]["alt"]}; memo = {}
    cat = pd.read_csv(INDEX)
    pool = pd.read_csv(f"{HERE}/results/candidate_genes.csv")
    genes = set(cat.gene)
    ann, sym, name = {}, {}, {}                                  # gene -> [(term, evidence)]
    with gzip.open(f"{CACHE}/tair.gaf.gz", "rt") as f:
        for line in f:
            if line.startswith("!"): continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 11 or "NOT" in c[3] or c[8] != "P": continue
            ids = {x.upper() for x in [c[2]] + c[10].split("|") if re.fullmatch(r"AT[1-5CM]G\d{5}", x.upper())}
            for g in ids & genes:
                ann.setdefault(g, []).append((alt.get(c[4], c[4]), c[6]))
                sym.setdefault(g, c[2]); name.setdefault(g, c[9])
    # lead variant per gene: the v2 list's best unit (as the catalog and the dossiers)
    V2 = f"{HERE}/results/candidate_list_v2_events_cr50"
    U = pd.read_csv(f"{V2}/v2_unit_evidence.csv", low_memory=False).rename(columns={"gea_best_axis": "best_axis"})
    U["called"] = np.nan; U["carriers"] = np.nan; U["call_rate"] = np.nan
    lead = (pd.read_csv(f"{V2}/v2_candidate_list.csv", usecols=["gene", "best_unit"])
            .merge(U.drop(columns=["gene"]), left_on="best_unit", right_on="unit", how="left").set_index("gene"))
    rows = []
    for g in sorted(genes):
        terms = ann.get(g, [])
        nm = f"{sym.get(g, '')} {name.get(g, '')}"
        for th, roots in THEMES.items():
            hit = [(t, ev) for t, ev in terms if set(roots) & ancestors(T, t, memo)]
            kw = bool(re.search(KEYWORDS[th], nm, re.I))
            if not hit and not kw: continue
            exp = any(ev in EXP for _, ev in hit)
            gos = sorted({T[t]["name"] for t, _ in hit if t in T})
            rows.append(dict(theme=th, gene=g, symbol=sym.get(g, ""), name=name.get(g, ""),
                             support="experimental" if exp else ("electronic" if hit else "name only"),
                             go_terms="; ".join(gos[:6]) + (" ..." if len(gos) > 6 else "")))
    R = pd.DataFrame(rows)
    keep = ["gene", "n_independent", "n_evidence", "in_gea", "in_gwas", "gea_nlp", "gea_n_axes", "gea_n_clusters",
            "gwas_nlp", "gwas_n_gardens", "locus_n_genes"]
    R = R.merge(cat[["gene", "rank", "section", "theme", "folder", "location", "has_dossier", "nlp", "clusters"]]
                .rename(columns={"theme": "catalog_theme", "nlp": "catalog_nlp", "clusters": "catalog_clusters"}), on="gene", how="left")
    R = R.merge(pool[keep], on="gene", how="left")
    lc = ["pos", "vclass", "region", "size", "best_axis", "gea_sig_axes", "carriers", "called", "call_rate"]
    L = lead[[c for c in lc if c in lead.columns]].rename(columns={"pos": "lead_pos", "region": "lead_region",
                                                                   "vclass": "lead_class", "size": "lead_size"})
    R = R.merge(L, left_on="gene", right_index=True, how="left")
    R["_s"] = R.support.map({"experimental": 0, "electronic": 1, "name only": 2})
    R = R.sort_values(["theme", "_s", "rank"]).drop(columns="_s")
    R.to_csv(f"{HERE}/results/theme_candidates.csv", index=False)
    print(f"{len(genes)} catalog genes, {len(ann)} with GO BP annotation; {R.gene.nunique()} in >= 1 theme\n")
    show = ["rank", "symbol", "gene", "support", "section", "catalog_nlp", "catalog_clusters", "lead_region", "lead_size",
            "best_axis", "gea_sig_axes", "has_dossier", "catalog_theme"]
    for th in THEMES:
        S = R[R.theme == th]
        print(f"===== {th}: {len(S)} genes ({(S.support == 'experimental').sum()} experimental, "
              f"{(S.support == 'electronic').sum()} electronic, {(S.support == 'name only').sum()} name only)")
        print(S[show].to_string(index=False, max_colwidth=40)); print()


if __name__ == "__main__":
    main()
