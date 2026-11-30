#!/usr/bin/env python
"""Which genes carry coding SVs? The same gene sets tested against several independent classifications, under several nulls.

Sets (genes of cds_sv_genes.csv, passing SV events in CDS, see _sv_cds_genes.py): TE, non-TE, any coding SV, insertions, deletions,
and TE / non-TE restricted to events with at least 5 carriers of the minor allele (common events, less exposed to genotyping error).
Classifications:
  go_all, go_exp   TAIR GO annotations (GAF), NOT dropped, propagated up is_a / part_of; all evidence, or experimental evidence only
  goslim           the plant GO slim, by the same propagation
  interpro, pfam   UniProt cross-references (one gene: the union over its proteins)
  panther          PANTHER family (PTHRnnnnn) from UniProt, named from the PANTHER classification file
  keyword          the name-based families of _cds_genes_common.fam
Nulls, each an exact conditional test: hit genes are fixed per stratum, and the number of hit genes in the class is the sum over
strata of independent hypergeometric counts, whose distribution is computed by convolution. No random draws, so no p floor.
  length             20 CDS-length bins
  length_expr        10 length x 5 expression bins (mean_log2 in rosettes; genes without expression form their own stratum)
  length_expr_te     5 length x 4 expression x 4 bins of TE cover within 50 kb, a proxy for repeat-rich and pericentromeric sequence
  length_expr20      5 length x 20 expression bins, a finer expression control: many of these genes sit at the bottom of the range
  length_depth       10 length x 5 annotation-depth bins (distinct GO terms per gene, from this script's own GO mapping), for GO only
GO mapping: a GAF row belongs to the AGI in its symbol or synonyms, or, for `locus:` rows, to the AGI of the UniProt accession in its
synonyms. ND rows ("no biological data available") are not annotations. The GO universe is the genes with a remaining annotation.
A class is tested with at least MIN_GENES and at most MAX_GENES genes. p is two-sided (twice the smaller tail, capped at 1), q is
Benjamini-Hochberg within set x classification x null.
Joint model: `cds_class_logit.csv`, logistic regression of carrying a TE coding SV on log length, expression, TE cover and classes.

Env: basic. Writes results/sv_adaptive{VSUF}/gene_classes/. Compute node, sbatch: _cds_genes_classes.sbatch.
"""
import gzip, os, re, sys
from collections import defaultdict
import numpy as np, pandas as pd
from scipy.stats import hypergeom
import statsmodels.api as sm

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(HERE))
import lib
from _cds_genes_common import fam
from _sv_cds_genes import read_obo, ancestors, bh

SA = lib.SV_ADAPTIVE
CACHE = f"{lib.GEA}/r2_gea_nonsnp/phase1_replication/results/cache"
SRC = f"{CACHE}/gene_classes"
OUT = f"{SA}/gene_classes"
MIN_GENES, MAX_GENES = 10, 3000
EXP_CODES = {"EXP", "IDA", "IPI", "IMP", "IGI", "IEP", "HTP", "HDA", "HMP", "HGI", "HEP"}
AGI = re.compile(r"AT[1-5]G\d{5}")


def gene_table():
    G = pd.read_csv(f"{SA}/cds_sv_genes.csv")
    EX = pd.read_csv(f"{lib.EXPR_DIR}/expr_1001T_gene_summary_cpm.csv")[["gene", "mean_log2"]]
    EV = pd.read_csv(f"{SA}/cds_gene_evolution.csv")[["gene", "te_frac_2kb", "te_frac_50kb", "chrom"]]
    G = G.merge(EX, on="gene", how="left", validate="1:1").merge(EV, on="gene", how="left", validate="1:1")
    assert G.gene.is_unique
    # event sets, from the one event x gene assignment
    P = pd.read_csv(f"{SA}/cds_sv_event_genes.csv")
    K = pd.read_csv(f"{SA}/sv_event_classes.csv", usecols=["key", "te", "kind"])
    C = pd.read_csv(f"{SA}/sv_event_catalog.csv", usecols=["key", "n_carriers", "n_called"])
    P = P.merge(K, on="key", how="left", validate="m:1").merge(C, on="key", how="left", validate="m:1")
    assert P.te.notna().all() and P.n_carriers.notna().all()
    minor = np.minimum(P.n_carriers, P.n_called - P.n_carriers)
    P["common"] = minor >= 5
    sets = {"TE": P[P.te], "non-TE": P[~P.te.astype(bool)], "any": P, "insertion": P[P.kind == "ins"], "deletion": P[P.kind == "del"],
            "TE, common": P[P.te & P.common], "non-TE, common": P[~P.te.astype(bool) & P.common]}
    for s, d in sets.items():
        G[f"hit:{s}"] = G.gene.isin(set(d.gene))
    assert G["hit:any"].sum() == (G.n_events > 0).sum() and G["hit:TE"].sum() == (G.n_TE > 0).sum()
    return G, list(sets)


def strata(G, go_depth):
    """The stratum of each gene under each null. Expression is missing for some genes: they keep a stratum of their own.
    go_depth: distinct GO terms per gene as annotated (before propagation), from load_go."""
    lq = lambda n: pd.qcut(G.cds_len, n, labels=False, duplicates="drop").astype(int)
    def eq(n):
        return pd.qcut(G.mean_log2, n, labels=False, duplicates="drop").fillna(-1).astype(int)
    tq = pd.qcut(G.te_frac_50kb.rank(method="first"), 4, labels=False).fillna(-1).astype(int)
    depth = pd.qcut(G.gene.map(go_depth).fillna(0).rank(method="first"), 5, labels=False).astype(int)
    return {"length": lq(20).to_numpy(), "length_expr": (lq(10) * 10 + eq(5)).to_numpy(), "length_expr20": (lq(5) * 100 + eq(20)).to_numpy(),
            "length_expr_te": (lq(5) * 100 + eq(4) * 10 + tq).to_numpy(), "length_depth": (lq(10) * 10 + depth).to_numpy()}


def exact(members, hit, st):
    """Observed count, expected count and two-sided p, conditional on the hit genes per stratum."""
    pmf, exp = np.array([1.0]), 0.0
    for s in np.unique(st):
        m = st == s
        N, K, n = int(m.sum()), int(members[m].sum()), int(hit[m].sum())
        if K == 0 or n == 0:
            continue
        lo, hi = max(0, n + K - N), min(n, K)
        d = hypergeom.pmf(np.arange(lo, hi + 1), N, K, n)
        exp += n * K / N
        pmf = np.convolve(pmf, np.r_[np.zeros(lo), d])
    obs = int((members & hit).sum())
    if obs >= len(pmf):
        return obs, exp, 0.0
    return obs, exp, min(1.0, 2 * min(pmf[obs:].sum(), pmf[:obs + 1].sum()))


def load_go(G):
    T = read_obo(f"{CACHE}/go-basic.obo"); anc = ancestors(T)
    U = pd.read_csv(f"{SRC}/uniprot_ath.tsv.gz", sep="\t", dtype=str, usecols=["Entry", "Gene Names (ordered locus)"]).fillna("")
    acc = {a: set(AGI.findall(g.upper())) for a, g in zip(U["Entry"], U["Gene Names (ordered locus)"])}
    direct = defaultdict(set)
    slim = {l[4:14] for l in open(f"{CACHE}/goslim_plant.obo") if l.startswith("id: GO:")}
    alln, expn = defaultdict(set), defaultdict(set)
    uni = set(G.gene)
    with gzip.open(f"{CACHE}/tair.gaf.gz", "rt") as f:
        for l in f:
            if l.startswith("!"):
                continue
            c = l.rstrip("\n").split("\t")
            if "NOT" in c[3] or c[6] == "ND":
                continue
            ids = set(AGI.findall(c[10].upper() + "|" + c[2].upper()))
            if not ids:                                      # locus: rows name the gene only through its UniProt accession
                ids = set().union(*[acc.get(x, set()) for x in c[10].split("|")], set())
            ids &= uni
            if not ids or c[4] not in T or T[c[4]].get("obsolete"):
                continue
            for g in ids:
                direct[g].add(c[4])
            for t in anc(c[4]):
                if t not in T or "ns" not in T[t]:
                    continue
                alln[t] |= ids
                if c[6] in EXP_CODES:
                    expn[t] |= ids
    name = lambda t: f"{T[t]['name']} [{T[t]['ns'].split('_')[0][0].upper()}{T[t]['ns'].split('_')[1][0].upper()}]"
    return ({name(t) + " " + t: v for t, v in alln.items()}, {name(t) + " " + t: v for t, v in expn.items()},
            {name(t) + " " + t: v for t, v in alln.items() if t in slim}, {g: len(v) for g, v in direct.items()})


def load_xrefs(G):
    U = pd.read_csv(f"{SRC}/uniprot_ath.tsv.gz", sep="\t", dtype=str).fillna("")
    uni = set(G.gene)
    IP, PF, PT = defaultdict(set), defaultdict(set), defaultdict(set)
    for g, ip, pf, pt in zip(U["Gene Names (ordered locus)"], U["InterPro"], U["Pfam"], U["PANTHER"]):
        ids = set(AGI.findall(g.upper())) & uni
        if not ids:
            continue
        for x in filter(None, ip.split(";")):
            IP[x] |= ids
        for x in filter(None, pf.split(";")):
            PF[x] |= ids
        for x in filter(None, pt.split(";")):
            PT[x.split(":")[0]] |= ids
    E = pd.read_csv(f"{SRC}/interpro_entry.list", sep="\t").set_index("ENTRY_AC")
    N = {}
    for l in open(f"{SRC}/panther_classifications.txt"):
        c = l.split("\t")
        if ":" not in c[0]:
            N[c[0]] = c[1]
    annotated = set().union(*IP.values())
    ip = {f"{E.ENTRY_NAME.get(k, k)} [{E.ENTRY_TYPE.get(k, '?')}] {k}": v for k, v in IP.items()}
    return ip, {k: v for k, v in PF.items()}, {f"{N.get(k, k)} {k}": v for k, v in PT.items()}, annotated


def main():
    os.makedirs(OUT, exist_ok=True)
    G, sets = gene_table()
    go, go_exp, slim, go_depth = load_go(G); ST = strata(G, go_depth)
    print(f"{len(G):,} genes; " + ", ".join(f"{s}: {int(G['hit:' + s].sum())}" for s in sets), flush=True)
    print("genes with GO:", len(go_depth), "; expression missing:", int(G.mean_log2.isna().sum()), flush=True)
    ip, pf, pt, annotated = load_xrefs(G)
    kw = defaultdict(set)
    for g, n in zip(G.gene, G.name):
        kw[fam(n)].add(g)
    # the universe of a classification is the genes it annotates at all, so an unannotated gene counts as neither in nor out
    golike = set().union(*go.values()); goexp = set().union(*go_exp.values()); slimu = set().union(*slim.values())
    CL = {"go_all": (go, golike), "go_exp": (go_exp, goexp), "goslim": (slim, slimu), "interpro": (ip, annotated),
          "pfam": (pf, set().union(*pf.values())), "panther": (pt, set().union(*pt.values())), "keyword": (kw, set(G.gene))}
    rows = []
    for cname, (classes, universe) in CL.items():
        u = G.gene.isin(universe).to_numpy()
        print(f"{cname}: {len(classes):,} classes, universe {int(u.sum()):,} genes ({int((u & G['hit:TE'].to_numpy()).sum())} TE hits)", flush=True)
        kept = [(k, G.gene.isin(v).to_numpy() & u) for k, v in classes.items()]
        kept = [(k, m) for k, m in kept if MIN_GENES <= m.sum() <= MAX_GENES or cname == "keyword"]
        nulls = ["length", "length_expr", "length_expr20", "length_expr_te"] + (["length_depth"] if cname.startswith("go") else [])
        for nl in nulls:
            st = ST[nl][u]
            for s in sets:
                hit = G[f"hit:{s}"].to_numpy()[u]
                res = [(k, int(m.sum())) + exact(m[u], hit, st) for k, m in kept]
                d = pd.DataFrame(res, columns=["cls", "n_class", "obs", "exp", "p"])
                d["q"] = bh(d.p); d["ratio"] = d.obs / d.exp.replace(0, np.nan)
                d["classification"], d["null"], d["set"], d["n_hit"], d["n_universe"] = cname, nl, s, int(hit.sum()), int(u.sum())
                rows.append(d)
        print(f"  {cname} tested {len(kept)}", flush=True)
    R = pd.concat(rows, ignore_index=True)
    R.to_csv(f"{OUT}/cds_class_tests.csv.gz", index=False)

    pick = {"F-box domain": [k for k in ip if k.endswith(("IPR001810", "IPR036047"))], "NB-ARC": [k for k in ip if k.endswith(("IPR002182",))],
            "LRR": [k for k in ip if k.endswith(("IPR001611", "IPR032675", "IPR003591"))], "protein kinase": [k for k in ip if k.endswith(("IPR000719", "IPR011009"))]}

    # joint model on the genes with all covariates
    X = G.gene.isin(annotated).to_numpy() & G.mean_log2.notna().to_numpy() & G.te_frac_50kb.notna().to_numpy()
    D = G[X].copy()
    D["log_len"] = np.log10(D.cds_len); D["F-box"] = D.gene.isin(set().union(*[ip[k] for k in pick["F-box domain"]])).astype(float)
    D["NB-ARC"] = D.gene.isin(set().union(*[ip[k] for k in pick["NB-ARC"]])).astype(float)
    D["LRR"] = D.gene.isin(set().union(*[ip[k] for k in pick["LRR"]])).astype(float); D["kinase"] = D.gene.isin(set().union(*[ip[k] for k in pick["protein kinase"]])).astype(float)
    cov = ["log_len", "mean_log2", "te_frac_2kb", "te_frac_50kb", "F-box", "NB-ARC", "LRR", "kinase"]
    out = []
    for s in ("TE", "non-TE", "any", "TE, common", "non-TE, common"):
        M = (D[cov] - D[cov].mean()) / D[cov].std()
        for c in ("F-box", "NB-ARC", "LRR", "kinase"):
            M[c] = D[c]                                      # classes stay 0/1: their coefficient is a log odds ratio
        fit = sm.Logit(D[f"hit:{s}"].astype(float), sm.add_constant(M)).fit(disp=0)
        ci = fit.conf_int()
        for c in cov:
            out.append(dict(set=s, term=c, odds_ratio=np.exp(fit.params[c]), lo=np.exp(ci.loc[c, 0]), hi=np.exp(ci.loc[c, 1]), p=fit.pvalues[c], n=len(D), n_hit=int(D[f"hit:{s}"].sum())))
    pd.DataFrame(out).to_csv(f"{OUT}/cds_class_logit.csv", index=False)

    # gene lists behind the named classes, for reading by eye
    L = G[G["hit:TE"] | G["hit:non-TE"]][["gene", "name", "cds_len", "mean_log2", "n_TE", "n_nonTE", "n_ins", "n_del", "te_frac_50kb"]].copy()
    for lab, keys in pick.items():
        L[lab] = L.gene.isin(set().union(*[ip[k] for k in keys]))
    L["keyword_family"] = L.name.map(fam)
    L.to_csv(f"{OUT}/cds_class_genes.csv", index=False)
    print(f"wrote {OUT}", flush=True)


if __name__ == "__main__":
    main()
