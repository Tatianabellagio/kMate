#!/usr/bin/env python
"""Does an SV's TE content change the expression of the gene it sits next to, and are climate hits enriched for such effects?

Pairs: every SV event in the GEA scan (tile_cr50) with a location of promoter, UTR or intron in the catalogue, with the catalogue's gene.
CDS events are left out: reads lost from a deleted exon would look like lower expression. Deletions whose segment removes other exons of
the gene are dropped in te_cis_summary.py, for the same reason (nearly all UTR deletions). Replacements are left out because the
segment's direction is undefined. Expression is lib.expression, log2(CPM + 1), 1001T rosettes.
Founders in a pair: called for the event and with expression. `segment` = 1 if the founder HAS the variable segment: carriers of an
insertion, called non-carriers of a deletion. So beta is always "with the segment minus without", for TE and non-TE alike.
Model: the kinship LMM of _cds_sv_expression_lmm.py (reml_gls). A pair needs >= MIN_EACH founders of each allele and a gene detected
(CPM >= 1) in >= 10% of its founders.
Control: the same split on one random detected gene from another chromosome, in the same expression decile. Linkage cannot reach it, so
its rate of low p measures what ancestry alone gives after kinship.
Hit: passes the SV Bonferroni on any of the 22 axes.
Writes results/te_cis_expression_pairs.csv. env: kmate. KMATE_PANEL=arch3v2."""
import glob, importlib.util, os, sys
import numpy as np, pandas as pd
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__))
G = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, G); sys.path.insert(0, f"{G}/genes/convergence/v2")
import lib
import units as UN
assert lib.PANEL == "arch3v2"
spec = importlib.util.spec_from_file_location("cds_lmm", f"{G}/r1_sv_negative_selection/_cds_sv_expression_lmm.py")
LM = importlib.util.module_from_spec(spec); spec.loader.exec_module(LM)
MIN_EACH, MIN_DET, SEED = 5, 0.10, 20261101
OUT = f"{HERE}/results"; os.makedirs(OUT, exist_ok=True)
LOCS = ("promoter", "utr", "intron")


def gea_table():
    """One row per tested SV event: key, min p over the 22 axes, hit on any axis."""
    F = sorted(glob.glob(f"{lib.GEA_TILE}/lfmm_sv_gen9_*.csv")); assert len(F) == 22, len(F)
    Z = np.load(f"{lib.SV_ADAPTIVE}/nonsnp_event_units.npz", allow_pickle=True)
    best = None; sig = {}
    for f in F:
        ax = os.path.basename(f).split("_")[-1][:-4]
        d = pd.read_csv(f, usecols=["chrom", "pos", "dlen", "MAF", "n_called", "pval", "unit"]); assert d.unit.is_unique
        b = 0.05 / len(d)
        for u in d.unit[d.pval < b]: sig.setdefault(int(u), []).append(ax)
        best = d if best is None else best.assign(pval=np.minimum(best.pval.to_numpy(), d.set_index("unit").pval.reindex(best.unit).to_numpy()))
    best["key"] = [f"{Z['chrom'][u]}|{Z['rec0'][u]}" for u in best.unit]
    best["hit"] = best.unit.isin(sig); best["hit_axes"] = best.unit.map(lambda u: ",".join(sig.get(int(u), [])))
    return best.rename(columns={"pval": "min_p"})


def main():
    T = gea_table()
    K = pd.read_csv(f"{lib.SV_ADAPTIVE}/sv_event_classes.csv", usecols=["key", "kind", "size_bp", "loc", "te", "content", "cls", "te_superfamily", "te_family", "replacement"])
    C = pd.read_csv(f"{lib.SV_ADAPTIVE}/sv_event_catalog.csv", usecols=["key", "gene"], low_memory=False)
    D = T.merge(K, on="key", how="left", validate="1:1").merge(C, on="key", how="left", validate="1:1")
    assert D["loc"].notna().all(), "a tested SV event is missing from the master class table"
    assert ((D.dlen > 0) == (D.kind == "ins")).mean() > 0.99
    print(f"tested SV events {len(D)}, hits on any axis {int(D.hit.sum())}; by location {D['loc'].value_counts().to_dict()}", flush=True)
    D = D[D["loc"].isin(LOCS) & ~D.replacement & D.gene.notna() & (D.gene != "")].copy()
    D["gene"] = D.gene.astype(str).str.split(r"[,;|]"); D = D.explode("gene")
    print(f"pairs before the expression filter {len(D)}, events {D.unit.nunique()}", flush=True)

    X = np.log2(lib.expression() + 1)                      # genes x accessions
    KI = pd.read_csv(f"{lib.BURDEN_RESULTS}/kinship.csv", index_col=0); KI.index = KI.index.astype(str); KI.columns = KI.columns.astype(str)
    D = D[D.gene.isin(X.index)]
    us = D.unit.astype(int).unique().tolist()
    fo, car, cal = UN.carrier_matrix(us); fo = [str(f) for f in fo]; col = {u: j for j, u in enumerate(us)}
    use = [f for f in fo if f in X.columns and f in KI.index]; ix = np.array([fo.index(f) for f in use])
    print(f"founders with panel genotype, expression and kinship {len(use)}", flush=True)
    assert len(use) >= 100
    Y = X[use]; Kk = KI.loc[use, use].to_numpy(float); Kk = (Kk + Kk.T) / 2
    det = (Y >= 1).mean(1) >= MIN_DET                      # log2(CPM + 1) >= 1 is CPM >= 1
    level = Y.mean(1); ctl_pool = pd.DataFrame(dict(level=level[det], chrom=[g[2] for g in level[det].index])); ctl_pool["dec"] = pd.qcut(ctl_pool.level, 10, labels=False)
    print(f"genes detected in at least {MIN_DET:.0%} of those founders {int(det.sum())} of {len(det)}", flush=True)
    rng = np.random.default_rng(SEED)
    rows = []
    for k, r in enumerate(D.itertuples(index=False)):
        if r.gene not in ctl_pool.index: continue
        j = col[int(r.unit)]; cr, cl = car[ix, j], cal[ix, j]
        idx = np.flatnonzero(cl); seg = (cr[idx] if r.kind == "ins" else ~cr[idx]).astype(float)
        nw, no = int(seg.sum()), int(len(seg) - seg.sum())
        if min(nw, no) < MIN_EACH: continue
        lam, U = np.linalg.eigh(Kk[np.ix_(idx, idx)]); lam = np.clip(lam, 0, None)
        def fit(gene):
            y = Y.loc[gene].to_numpy(float)[idx]
            if np.ptp(y) == 0: return np.nan, np.nan, np.nan
            b, se, _, df = LM.reml_gls(y, seg, lam, U); t = b / se
            return b, t, 2 * stats.t.sf(abs(t), df)
        beta, t, p = fit(r.gene)
        q = ctl_pool.loc[r.gene]
        pool = ctl_pool.index[(ctl_pool.dec == q.dec) & (ctl_pool.chrom != q.chrom)]
        cg = pool[rng.integers(len(pool))]; cb, ct, cp = fit(cg)
        y = Y.loc[r.gene].to_numpy(float)[idx]
        rows.append(dict(key=r.key, unit=int(r.unit), gene=r.gene, chrom=r.chrom, pos=int(r.pos), kind=r.kind, size_bp=r.size_bp, loc=r.loc, te=bool(r.te),
                         content=r.content, cls=r.cls, te_superfamily=r.te_superfamily, te_family=r.te_family, MAF=r.MAF, min_p=r.min_p, hit=bool(r.hit), hit_axes=r.hit_axes,
                         n_with=nw, n_without=no, mean_expr=y.mean(), beta=beta, t=t, p=p, diff_raw=y[seg == 1].mean() - y[seg == 0].mean(),
                         ctl_gene=cg, ctl_beta=cb, ctl_t=ct, ctl_p=cp))
        if (k + 1) % 2000 == 0: print(f"  {k + 1} of {len(D)}, kept {len(rows)}", flush=True)
    R = pd.DataFrame(rows); R.to_csv(f"{OUT}/te_cis_expression_pairs.csv", index=False)
    print(f"pairs tested {len(R)}, events {R.unit.nunique()}, genes {R.gene.nunique()}; wrote {OUT}/te_cis_expression_pairs.csv")


if __name__ == "__main__":
    main()
