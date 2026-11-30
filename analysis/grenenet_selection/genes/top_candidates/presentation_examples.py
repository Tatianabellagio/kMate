#!/usr/bin/env python
"""Which current GEA candidates make good talk examples, and which of their signals could be a founder effect? Reads only.

Candidates: the curated top_top_candidates and up.txt symbols, the manuscript's, and the 25 best-ranked SV genes of the arch3v2 list. For each
gene's best unit: the record, frequency, carriers, GEA p and axis, garden gradient and largest shifts on that axis, expression and SNP-blindness
from the list, carriers' home climate. Founder control: the unit's frequency is (h @ carriers)/(h @ called). Recomputed with h from each of
the four other chromosomes, the same carriers should lose a locus-specific gradient, and keep a whole-founder one. Own-chromosome h must
reproduce the GEA's delta p. Selfing keeps founder genomes largely intact, so a retained gradient does not rule the locus out. env: kmate."""
import os, sys
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy.stats import mannwhitneyu

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import lib                                                       # noqa: E402

assert lib.PANEL == "arch3v2"
OUT = f"{HERE}/presentation_examples"; os.makedirs(OUT, exist_ok=True)
L = pd.read_csv(f"{lib.V2_LIST}/v2_candidate_list.csv", low_memory=False)
named = ["TIC", "SPL9", "EARLI1", "CIPK3", "ABI5", "AFP2", "SDC", "PLC9", "OHP1", "ALA6", "VTI13", "PKP3", "HIP1", "DTX5", "AOP1", "AOP2", "AOP3", "CKB3", "PAN", "SMXL7", "MES3", "FLK", "ERD7", "SMXL6"]
ids = {"AT1G52180", "AT3G27700", "AT1G49330", "AT5G25910"}
top = L[L.section.astype(str).str.upper().str.contains("SV")].sort_values("rank").head(25) if "section" in L else L.sort_values("rank").head(25)
S = L[L.symbol.isin(named) | L.gene.isin(ids) | L.gene.isin(top.gene)].copy()
print("candidates", len(S), "| named not on the list:", [n for n in named if n not in set(L.symbol)], flush=True)
print("section values:", L.section.value_counts().head(5).to_dict())

Un = pd.read_csv(f"{lib.EVENT_GEA}/nonsnp_gen9_units.csv")
dp = np.load(f"{lib.EVENT_GEA}/nonsnp_gen9_dp.npy", mmap_mode="r")
pools = pd.read_csv(f"{lib.GEA_CLASS_MATRICES}/gen9.pools.csv")
assert dp.shape[0] == len(pools) and not pools.site.astype(int).isin(lib.EXCLUDED_SITES).any()
U = np.load(f"{lib.SV_ADAPTIVE}/nonsnp_event_units.npz")
idx = np.load(f"{lib.AF_STORE}/index_nonsnp.npz", allow_pickle=True)
ch = idx["chrom"].astype(str)
pt = lib.pool_table(); pt = pt[pt.pool.isin(pools.pool)]
SEEDS = [f"SEEDMIX_S{i}" for i in range(1, 9)]
FC = lib.founder_climate(); FC.index = FC.index.astype(str)
FC["pc_na"] = np.nan
H = {}


def pool_h(c):
    """Per sample h for chromosome c, cached; pool frequencies are flower-weighted means of per-sample ratios."""
    if c not in H:
        s = {r.sampleid: np.load(f"{lib.OUT}/{r.sampleid}_{c}.h_per_chrom.npz", allow_pickle=True)[c].astype(float) for r in pt.itertuples()}
        sd = np.mean([np.load(f"{lib.SEEDMIX}/{x}_{c}.h_per_chrom.npz", allow_pickle=True)[c].astype(float) for x in SEEDS], axis=0)
        H[c] = (s, sd)
        print("loaded h", c, flush=True)
    return H[c]


def freq(c, pa, ca):
    s, sd = pool_h(c)
    ratio = {k: (v @ pa) / max(v @ ca, 1e-12) for k, v in s.items()}
    g = pt.assign(f=pt.sampleid.map(ratio), w=pt.flowerscollected.astype(float))
    f = g.groupby("pool").apply(lambda x: np.average(x.f, weights=x.w), include_groups=False).reindex(pools.pool).to_numpy()
    return f - (sd @ pa) / max(sd @ ca, 1e-12)


rows = []
for r in S.sort_values("rank").itertuples():
    u = int(r.best_unit)
    x = Un[Un.unit == u]
    if not len(x):
        print("no unit row", r.symbol, u); continue
    col = int(x.index[0]); x = x.iloc[0]
    c = x.chrom
    base = lib.var_pa_prefix(c)
    m = np.load(f"{base}.meta.npz", allow_pickle=True)
    P = sp.load_npz(f"{base}.var_pa.npz").tocsc(); C = sp.load_npz(f"{base}.var_called.npz").tocsc()
    rl, al = m["ref_len"].astype(int), m["alt_len"].astype(int)
    panel = np.where(~((rl == 1) & (al == 1)))[0]
    w = np.where(ch == c)[0]
    assert len(w) == len(panel) and np.array_equal(idx["pos"][w].astype(int), m["pos"][panel].astype(int))
    recs = panel[U["indices"][U["indptr"][u]:U["indptr"][u + 1]] - w[0]]
    pa = np.asarray(P[:, recs].sum(1)).ravel() > 0; ca = np.asarray(C[:, recs].sum(1)).ravel() > 0
    founders = m["founders"].astype(str)
    ax = r.best_unit_best_axis
    d0 = np.asarray(dp[:, col], float)
    own = freq(c, pa, ca)
    t = pools.assign(d=d0)
    g = t.groupby("site").agg(d=("d", "mean"), ax=(ax, "first"))
    rg = np.corrcoef(g.d, g.ax)[0, 1]
    others = {o: np.corrcoef(pools.assign(d=freq(o, pa, ca)).groupby("site").d.mean().reindex(g.index), g.ax)[0, 1] for o in lib.CHROMS if o != c}
    p0 = float(x.p_bar - d0.mean())
    home = np.nan
    if ax in FC.columns:
        fi = pd.Series(founders)
        hv = FC[ax].reindex(fi).to_numpy()
        a_, b_ = hv[pa & ca], hv[~pa & ca]
        home = mannwhitneyu(a_[np.isfinite(a_)], b_[np.isfinite(b_)]).pvalue if (pa & ca).sum() >= 3 else np.nan
    rows.append(dict(rank=r.rank, gene=r.gene, symbol=r.symbol, tier=r.best_ftier, cons=r.best_consequence, cls=r.best_unit_class, chrom=c, pos=int(x.pos), ref_len=int(x.ref_len), alt_len=int(x.alt_len), dlen=int(x.dlen), te=r.best_unit_te_overlap,
                     MAF=x.MAF, carriers=int(pa.sum()), called=int(ca.sum()), nlp=r.gea_nlp, axis=ax, n_axes=r.gea_n_axes, clusters=r.gea_n_clusters, atac=r.best_in_atac, expr_fold=r.best_fold, expr_p=r.best_p_emp, r2_shortread=r.best_r2_shortread, snp_blind=r.best_U_snp_blind,
                     snp_cosig_2kb=r.best_snp_cosig_2kb, lit=r.lit_level, r_garden=rg, min_chrother=min(others.values(), key=abs), max_chrother=max(others.values(), key=abs), med_abs_chrother=np.median(np.abs(list(others.values()))), repro=np.corrcoef(own, d0)[0, 1],
                     p0=p0, best_up=g.d.max(), best_up_site=g.d.idxmax(), best_down=g.d.min(), best_down_site=g.d.idxmin(), home_p=home, protein=str(r.protein_name)[:50]))
    print(r.symbol, "done", flush=True)
T = pd.DataFrame(rows); T.to_csv(f"{OUT}/examples.csv", index=False)
pd.set_option("display.width", 260); pd.set_option("display.max_rows", 100); pd.set_option("display.max_columns", 50); pd.set_option("display.float_format", lambda v: f"{v:.3g}")
print(T[["rank", "symbol", "gene", "tier", "dlen", "te", "MAF", "carriers", "called", "nlp", "axis", "n_axes", "clusters", "r_garden", "med_abs_chrother", "repro", "p0", "best_up", "best_up_site", "best_down", "best_down_site"]].to_string(index=False))
print(T[["symbol", "cons", "atac", "expr_fold", "expr_p", "r2_shortread", "snp_blind", "snp_cosig_2kb", "lit", "home_p", "protein"]].to_string(index=False))
