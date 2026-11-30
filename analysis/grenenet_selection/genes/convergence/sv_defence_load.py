#!/usr/bin/env python
"""Do defence genes get more SV hits only because they carry more SVs (presence/absence variation)? Printed only.
Uses the production GO rules (gea_go_enrichment: position-based variant -> gene, propagated GO, SV background).
A  genome: share of genes with a tested SV and tested SVs per gene, term vs rest.
B  term test with hit genes resampled within bins of tested SVs per gene (1, 2, 3, 4, 5-6, 7-10, >10), so load is held
   fixed, and within exact counts for the main terms. gea_go_enrichment only load-matches terms with q < 0.05 and no SV
   term has that. The themes come from the GO ranking, so these p are post hoc.
C  hit rate per tested SV, term vs other SVs at annotated genes: Mantel-Haenszel over size x MAF x kind, block bootstrap
   (gea_region_by_axis.or_with_ci, as the manuscript's region and content numbers).
D  does the SV carry a known gene (the master's gene_kind known): named from lo_genes for insertions, and for deletions
   by the master's rule, at least CARRIED of a non-TE-derived gene's CDS inside the REF span. Asserted against the master.
E  the term test without the gene an event carries (dropped per event and gene), and over hit loci (200 kb) with the same
   statistic on both sides.
env: kmate. KMATE_PANEL=arch3v2."""
import os, sys
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); G = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, G); sys.path.insert(0, HERE); sys.path.insert(0, f"{G}/r1_sv_negative_selection")
import lib
import gea_go_enrichment as GE
import gea_region_by_axis as GR
from _insertion_asm_genes import _union, cds_inside, CARRIED
assert lib.PANEL == "arch3v2"
RES, SA = lib.CONV_RESULTS, lib.SV_ADAPTIVE
N_DRAW = 10000
THEMES = {"defense response": "GO:0006952", "response to biotic stimulus": "GO:0009607", "response to abscisic acid": "GO:0009737",
          "flower development": "GO:0009908", "response to temperature stimulus": "GO:0009266", "monoatomic cation homeostasis": "GO:0055080",
          "ADP binding (partial NLR proxy)": "GO:0043531"}
DEF, NLR, CAT = THEMES["defense response"], THEMES["ADP binding (partial NLR proxy)"], THEMES["monoatomic cation homeostasis"]
LOAD_BINS = [0, 1, 2, 3, 4, 6, 10, np.inf]
pd.set_option("display.width", 220, "display.max_columns", 40, "display.max_colwidth", 70, "display.max_rows", 200)

U = pd.read_csv(f"{RES}/gea_hit_landscape.csv.gz", low_memory=False)
U["stratum"] = pd.cut(U["size"], GR.SIZE_BINS, labels=False).astype(str) + "|" + pd.cut(U.MAF, GR.MAF_BINS, labels=False, include_lowest=True).astype(str)
D = U[(U.cls == "sv") & U.kind.isin(["deletion", "insertion"])].reset_index(drop=True)
D = D.assign(stratum=D.stratum + "|" + D.kind)
D["genes"], D["in_body"] = GE.assign_genes(D)
CG = pd.read_csv(f"{RES}/gea_sv_unit_cargo.csv").set_index("unit")
D["key"] = D.unit.map(CG.key); D["cls8"] = D.unit.map(CG.cls8); D["known"] = D.unit.map(CG.gene_kind).eq("known"); assert D.cls8.notna().all()
GENES = lib.load_genes().drop_duplicates("gene")
TES = set(pd.read_csv(lib.TE_DERIVED_GENES).query("te_gene").gene)
print(f"tested SV events {len(D)}, hits {int(D.hit.sum())}, assigned to a gene {int((D.genes.str.len() > 0).sum())}, hits assigned {int(((D.genes.str.len() > 0) & D.hit).sum())}")

# the known gene each event carries: insertions from the assembly table, deletions (and the REF of replacements) by the master's rule
W = pd.concat([pd.read_csv(f"{SA}/asm_genes/insertion_asm_genes_Chr{i}.csv", usecols=["key", "lo_genes", "lo_relation"]) for i in range(1, 6)]).set_index("key")
assert W.index.is_unique
g = pd.read_csv(lib.TAIR10_GENES_TE, sep="\t", header=None, comment="#", usecols=[0, 2, 3, 4, 8], names=["chrom", "feat", "start", "end", "attr"])
c = g[g.feat == "CDS"].copy(); c["gene"] = c.attr.str.extract(r"Parent=([^;,]+)")[0].str.replace(r"\.\d+$", "", regex=True)
byc = {}
for gid, d in c.groupby("gene"):
    iv = _union(list(zip(d.start, d.end))); byc.setdefault(d.chrom.iloc[0], []).append((iv[0][0], iv[-1][1], iv, sum(e - s + 1 for s, e in iv), gid))
idx = {ch: (sorted(v), np.array([x[0] for x in sorted(v)]), max(x[1] - x[0] for x in v)) for ch, v in byc.items()}
CATL = pd.read_csv(f"{SA}/sv_event_catalog.csv", usecols=["key", "pos"]).set_index("key").pos
RL = pd.read_csv(f"{SA}/graffite/sv_repeat_class_records.csv", usecols=["key", "seq_len"]).set_index("key").seq_len


def ref_genes(key, chrom):
    """Genes with at least CARRIED of their CDS in the REF span, as _sv_gcargo_classes (catalog pos, whole REF, no TE-derived genes)."""
    lo = int(CATL[key]); hi = lo + int(RL[key]) - 1
    v, st, ml = idx[chrom]; i0, i1 = np.searchsorted(st, lo - ml, "left"), np.searchsorted(st, hi, "right")
    return [gid for s, e, iv, tot, gid in v[i0:i1] if e >= lo and cds_inside(iv, lo, hi) / tot >= CARRIED and gid not in TES]


carried, allelic_only, replaced = [], [], []
for r in D.itertuples():
    if r.kind == "deletion":
        gl = ref_genes(r.key, r.chrom); assert bool(gl) == r.known, r.key; carried.append(gl); allelic_only.append(False); replaced.append([])
    else:
        s = W.lo_genes.get(r.key); s = s if isinstance(s, str) else ""
        gl = sorted({x for x in s.split(";") if x and x not in TES}) if r.known else []
        rel = W.lo_relation.get(r.key); rel = set(rel.split(";")) if isinstance(rel, str) else set()
        carried.append(gl); allelic_only.append(bool(gl) and rel == {"allelic"}); replaced.append(ref_genes(r.key, r.chrom) if r.ref_len >= 50 else [])
D["carried"], D["allelic_only"], D["replaced"] = carried, allelic_only, replaced
assert (D.carried.str.len() > 0).eq(D.known).all()

T = GE.load_obo(f"{GE.CACHE}/go-basic.obo"); A = GE.ancestors(T); GO = GE.gene_go(T, A)
E = D.explode("genes").dropna(subset=["genes"])
n_sv = E.groupby("genes").size()
ALL = [g for g in GENES.gene if g in GO]
UNI = [g for g in sorted(set(E.genes)) if g in GO]
HIT = set(E[E.hit].genes) & set(UNI)
gpos = GENES.set_index("gene")[["chrom", "start"]]
print(f"annotated genes {len(ALL)}, with a tested SV {len(UNI)}, with an SV hit {len(HIT)}")


def in_term(gl, t): return any(g in GO and t in GO[g] for g in gl)


print("\n== A. does the term carry more tested SVs? (annotated genes only; the GAF has no row for about a fifth of TAIR10 genes, including some NLRs)")
rows = []
length = (GENES.set_index("gene").end - GENES.set_index("gene").start + 1)
for name, t in THEMES.items():
    m = {g for g in ALL if t in GO[g]}; o = [g for g in ALL if g not in m]
    nm = np.array([n_sv.get(g, 0) for g in m]); no = np.array([n_sv.get(g, 0) for g in o])
    rows.append(dict(term=name, genes=len(m), with_sv=(nm > 0).mean(), rest_with_sv=(no > 0).mean(), sv_per_gene=nm.mean(), rest_sv_per_gene=no.mean(),
                     ge3_sv=(nm >= 3).mean(), rest_ge3_sv=(no >= 3).mean(), median_len=length.reindex(list(m)).median(), rest_median_len=length.reindex(o).median()))
print(pd.DataFrame(rows).round(3).to_string(index=False))


def strata(pool, counts, exact=False):
    v = pd.Series({g: counts.get(g, 0) for g in pool}); assert (v > 0).all()
    return v.to_numpy() if exact else pd.cut(v, LOAD_BINS, labels=False).to_numpy()


def draws(bv, isH, rng, n):
    """Indices of hit genes per draw: the same number of hits within each load stratum."""
    out = [[] for _ in range(n)]
    for k in np.unique(bv):
        idx = np.flatnonzero(bv == k); nh = int(isH[idx].sum())
        if nh == 0: continue
        for i in range(n): out[i].append(idx[rng.choice(len(idx), nh, replace=False)])
    return [np.concatenate(x) for x in out]


def term_test(term, pool, hits, counts, rng, exact=False):
    """Observed hit genes in the term against draws of the same number of hit genes in each load stratum."""
    from scipy.stats import fisher_exact
    pool = list(pool); hits = set(hits) & set(pool); bv = strata(pool, counts, exact)
    inT = np.array([term in GO[g] for g in pool]); isH = np.array([g in hits for g in pool])
    obs = int((inT & isH).sum()); null = np.array([inT[d].sum() for d in draws(bv, isH, rng, N_DRAW)])
    N = len(pool); fp = fisher_exact([[obs, isH.sum() - obs], [inT.sum() - obs, N - isH.sum() - inT.sum() + obs]], alternative="greater")[1]
    return dict(term_genes=int(inT.sum()), hits=obs, expected_plain=inT.sum() * isH.sum() / N, fisher_p=fp, expected_load=null.mean(), fold_load=obs / null.mean() if null.mean() else np.nan,
                p_load=(1 + (null >= obs).sum()) / (1 + N_DRAW))


def locus_test(term, pool, hits, counts, rng, n=2000):
    """Hit loci holding a term gene, the same statistic on the observed set and on each draw (chains at 200 kb)."""
    pool = list(pool); hits = set(hits) & set(pool); p = gpos.reindex(pool)
    code = p.chrom.map({c: i for i, c in enumerate(sorted(p.chrom.unique()))}).to_numpy() * 10**9 + p.start.to_numpy()
    inT = np.array([term in GO[g] for g in pool]); isH = np.array([g in hits for g in pool]); bv = strata(pool, counts)
    def stat(i):
        i = i[np.argsort(code[i])]; st = np.r_[0, np.flatnonzero(np.diff(code[i]) > GE.LOCUS_BP) + 1]
        return sum(inT[i][a:b].any() for a, b in zip(st, np.r_[st[1:], len(i)]))
    obs = stat(np.flatnonzero(isH)); null = np.array([stat(d) for d in draws(bv, isH, rng, n)])
    return dict(loci_with_term=obs, expected=round(null.mean(), 2), p=(1 + (null >= obs).sum()) / (1 + n))


def show(d): return {k: (round(float(v), 3) if isinstance(v, (float, np.floating)) else v) for k, v in d.items()}


print("\n== B. term test holding tested SVs per gene fixed")
rng = np.random.default_rng(0)
print(pd.DataFrame([dict(term=n, **term_test(t, UNI, HIT, n_sv, rng)) for n, t in THEMES.items()]).round(3).to_string(index=False))
print("exact counts of tested SVs")
for n, t in (("defense response", DEF), ("partial NLR proxy", NLR), ("cation homeostasis", CAT)): print(f"  {n}: {show(term_test(t, UNI, HIT, n_sv, rng, exact=True))}")
noTE = [g for g in UNI if g not in TES]
print(f"without TE-derived genes ({len(UNI) - len(noTE)} of the universe, {len(HIT & TES)} of the hit genes)")
for n, t in (("defense response", DEF), ("cation homeostasis", CAT)): print(f"  {n}: {show(term_test(t, noTE, HIT, n_sv, rng))}")

print("\n== C. hit rate per tested SV, among SVs at an annotated gene")
Eu = D[[any(g in GO for g in gl) for gl in D.genes]]
for name, t in THEMES.items():
    x = Eu.assign(_x=[in_term(gl, t) for gl in Eu.genes])
    o, lo, hi, p = GR.or_with_ci(x, "hit", "_x", np.random.default_rng(1))
    print(f"{name:36s} OR {o:5.2f}  CI {lo:4.2f}-{hi:4.2f}  p {p:.3f}  hits {int((x.hit & x._x).sum())}/{int(x._x.sum())} ({100 * (x.hit & x._x).sum() / max(x._x.sum(), 1):.2f}%) vs {int((x.hit & ~x._x).sum())}/{int((~x._x).sum())} ({100 * (x.hit & ~x._x).sum() / (~x._x).sum():.2f}%)")
x = Eu[[in_term(gl, CAT) for gl in Eu.genes]]; print(f"cation term: {int(x.hit.sum())} hit events in {x[x.hit].block.nunique()} LD blocks; axes {x[x.hit].hit_axes.tolist()}")

print("\n== D. events carrying a known gene (all of them, wherever they sit)")
P = D.assign(_x=D.known); o, lo, hi, p = GR.or_with_ci(P, "hit", "_x", np.random.default_rng(1))
print(f"known gene carried vs not  OR {o:.2f}  CI {lo:.2f}-{hi:.2f}  p {p:.3f}  hits {int((P.hit & P._x).sum())}/{int(P._x.sum())} ({100 * P[P._x].hit.mean():.2f}%) vs {int((P.hit & ~P._x).sum())}/{int((~P._x).sum())} ({100 * P[~P._x].hit.mean():.2f}%)")
K = D[D.known].assign(defence=lambda d: [in_term(g, DEF) for g in d.carried], nlr=lambda d: [in_term(g, NLR) for g in d.carried], pure=lambda d: d.alt_len.le(1))
rate_all, rate_known = D.hit.mean(), K.hit.mean()
for col in ("defence", "nlr"):
    t = K[K[col]]; print(f"carrying a {col} gene: {len(t)} ({int((t.kind == 'deletion').sum())} del, {int((t.kind == 'insertion').sum())} ins), hits {int(t.hit.sum())}; expected {len(t) * rate_all:.2f} at the overall rate, {len(t) * rate_known:.2f} at the known-gene rate")
print(f"deletions carrying a known gene {int((K.kind == 'deletion').sum())}, of which pure (ALT is the anchor base) {int(((K.kind == 'deletion') & K.pure).sum())}, hits among pure {int(((K.kind == 'deletion') & K.pure & K.hit).sum())}")
print(f"insertions carrying a known gene {int((K.kind == 'insertion').sum())}, only the same gene at the same place (allelic) {int(K.allelic_only.sum())}, hits among those {int((K.allelic_only & K.hit).sum())}")
R = D[D.replaced.str.len() > 0]; print(f"insertions replacing a REF span holding a known gene {len(R)}, hits {int(R.hit.sum())}, of which replacing a defence gene {sum(in_term(g, DEF) for g in R.replaced)}, hits {sum(in_term(g, DEF) for g in R[R.hit].replaced)}")
print("hit events carrying a known gene")
for r in K[K.hit].sort_values(["chrom", "pos"]).itertuples():
    print(f"  {r.chrom}:{r.pos:<9d} {r.kind:9s} {r.size:7.0f} bp  {r.tier_1kb:22s} defence {int(r.defence)}  alt_len {r.alt_len:<6d} allelic_only {int(r.allelic_only)}  {','.join(r.carried)[:90]}")
print("\ndefence-response SV hits, one row per event; `carries_defence` is about the defence gene itself")
L = pd.read_csv(f"{RES}/candidate_list_v2_events_cr50/v2_candidate_list.csv", low_memory=False).drop_duplicates("gene").set_index("gene")
H = D[np.array([in_term(g, DEF) for g in D.genes]) & D.hit.to_numpy()]
for r in H.sort_values(["chrom", "pos"]).itertuples():
    gl = [g for g in r.genes if g in GO and DEF in GO[g]]
    print(f"  {r.chrom}:{r.pos:<9d} {r.kind:9s} {r.size:7.0f} bp  {'body' if r.in_body else 'promoter':8s} {r.tier_1kb:14s} carries_any {int(r.known)}  carries_defence {int(any(g in r.carried for g in gl))}  {','.join(str(L.symbol.get(g, g)) + ' ' + g for g in gl)}")

print("\n== E. defence term without the gene an event carries, and over loci")
X = E[[g not in c for g, c in zip(E.genes, E.carried)]]
uni2 = [g for g in sorted(set(X.genes)) if g in GO]
print("edge dropped when the event carries that gene:", show(term_test(DEF, uni2, set(X[X.hit].genes), X.groupby("genes").size(), rng)))
X2 = E[~E.known]; uni3 = [g for g in sorted(set(X2.genes)) if g in GO]
print("all events carrying a known gene dropped:     ", show(term_test(DEF, uni3, set(X2[X2.hit].genes), X2.groupby("genes").size(), rng)))
print(f"hit genes {len(HIT)} on {GE.loci(list(HIT), gpos)} loci; defence hit genes {sum(DEF in GO[g] for g in HIT)} on {GE.loci([g for g in HIT if DEF in GO[g]], gpos)} loci")
print("loci holding a defence gene:", show(locus_test(DEF, UNI, HIT, n_sv, rng)))
print("loci holding a cation gene: ", show(locus_test(CAT, UNI, HIT, n_sv, rng)))
