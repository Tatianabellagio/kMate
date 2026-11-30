#!/usr/bin/env python
"""Committee question, two halves. (1) Thresholds: how many climate regions are visible only through indels / SVs when
every class faces ONE Bonferroni bar? (2) Linkage: does an SV (or indel) hit keep its climate association once the
nearby SNP signal is in the model, and does a SNP hit keep its once the nearby indel / SV is?

common  The headline Venn (class_signal_counts.py) under each class's own bar (reproduced and asserted: 2,138 blocks,
        909 not-SNP), then under one common bar 0.05 / (SNP records + short-indel records + SV events) for every class.
        Block rule as the headline: a block is significant for a class if its lead (min p) record / event of that class
        clears the bar in >= 1 of the 22 axes (bio1-19, pc1-3); tile_cr50 LFMM tables (lib.GEA_TILE), raw p.
cond    For every significant (block, axis) cell of a class (own bar), the cell's lead variant against its best proxy from
        the other side within +-WIN (SV / short-indel hits: SNPs; SNP hits: short indels + SV events), at most MAX_CAND
        candidates drawn in every direction so no class gets more chances at a tight proxy; proxy = highest |r| of pool
        frequency after removing [1, U]. Model, as LFMM (lfmm_ridge + lfmm_test, K = 16): freq ~ 1 + climate (z-scored
        over the 346 gen9 pools) + U [+ covariate]; t test of the climate term. U = lfmm_ridge's latent factors (Yc V_K,
        keeps the climate-correlated part of the structure) from the HIT's own class (NU random SNP / indel records, all
        SV events), as each class's own LFMM fit, so the refit reproduces the published p; the same U serves both
        directions of a pair. Reciprocal test per pair: hit | proxy and
        proxy | hit at p < 0.05 -> 'hit wins', 'proxy wins', 'both independent', 'indistinguishable'; by |r| bin, as at
        |r| ~ 0.99 neither can win. Secondary: hit | the lowest-p other-side variant ('top'), which measures shared
        climate signal, not linkage; taken over the whole window. Survival counted among cells whose refit clears the
        own bar. 'Hit wins' favours the hit in every class (it is the block's lead, the proxy is picked for |r|), so the
        class comparison is the logistic hit-wins ~ class + atanh|r| + strength gap (block-clustered SE), and the proxy
        tightness per class (one value per block); block-clustered bootstrap CIs per |r| bin.
Pool frequencies: lib.POOL_MATRICES pool_gen9_{snp,nonsnp}_af.npy (346 pools, site 33 excluded); SNP / short-indel
records via class-matrix records.csv `col`; SV events = sum of member records (the GEA's rule) via the event units.
Outputs (lib.CONV_RESULTS/sv_vs_snp_positive/gea_joint/): common_venn.csv, cond_cells.csv, cond_summary.csv,
cond_pairs_by_r.csv, cond_class_logit.csv, cond_proxy_tightness.csv.
Panel: KMATE_PANEL (lib). env: kmate. Batch: _submit_gea_joint.sh.
"""
import os, sys
import numpy as np, pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))
import lib                                                       # noqa: E402

OUT = f"{lib.CONV_RESULTS}/sv_vs_snp_positive/gea_joint"
TILE, PM, CM = lib.GEA_TILE, lib.POOL_MATRICES, lib.GEA_CLASS_MATRICES
AXES = [f"bio{i}" for i in range(1, 20)] + ["pc1", "pc2", "pc3"]
CLS = {"snp": "snp", "indel": "smallindel", "sv": "sv"}
K, NU, WIN, MAX_CAND, SEED = 16, 100_000, 50_000, 500, 20261113


def scans(ax):
    out = {}
    for c, f in CLS.items():
        cols = ["chrom", "pos", "block", "pval"] + (["unit"] if c != "snp" else [])
        out[c] = pd.read_csv(f"{TILE}/lfmm_{f}_gen9_{ax}.csv", usecols=cols)
    return out


LEADS = {}


def block_leads():
    """{(class, axis): block -> -log10 lead p}, read once."""
    if not LEADS:
        for ax in AXES:
            for c, d in scans(ax).items():
                lead = d.groupby("block").pval.min()
                LEADS[(c, ax)] = pd.Series(-np.log10(lead.to_numpy()), index=lead.index)
    return LEADS


def sig_sets(bars):
    """Per class: {block: [axes]} significant under `bars` (class -> -log10 bar)."""
    S = {c: {} for c in CLS}
    for (c, ax), nl in block_leads().items():
        for b in nl.index[nl.to_numpy() > bars[c]]:
            S[c].setdefault(b, []).append(ax)
    return S


def venn(S):
    A, I, V = set(S["snp"]), set(S["indel"]), set(S["sv"])
    U = A | I | V
    return dict(any_class=len(U), snp=len(A), indel=len(I), sv=len(V), not_snp=len((I | V) - A),
                not_snp_pct=100 * len((I | V) - A) / len(U), sv_only=len(V - A - I), indel_only=len(I - A - V),
                snp_only=len(A - I - V), shared_all=len(A & I & V))


def common():
    os.makedirs(OUT, exist_ok=True)
    n = {c: len(pd.read_csv(f"{TILE}/lfmm_{f}_gen9_pc1.csv", usecols=["pos"])) for c, f in CLS.items()}
    own = {c: -np.log10(0.05 / n[c]) for c in CLS}
    com = -np.log10(0.05 / sum(n.values()))
    S_own = sig_sets(own)
    v_own = venn(S_own)
    N = pd.read_csv(f"{lib.CONV_RESULTS}/gea_results_numbers.csv").set_index("key")
    assert v_own["any_class"] == N.value["blocks_any_class"] and v_own["not_snp"] == N.numerator["blocks_not_snp"], \
        (v_own, N.value["blocks_any_class"], N.numerator["blocks_not_snp"])
    S_com = sig_sets({c: com for c in CLS})
    rows = [dict(rule="own bar per class", **{f"bar_{c}": own[c] for c in CLS}, **v_own),
            dict(rule="one common bar", **{f"bar_{c}": com for c in CLS}, **venn(S_com))]
    T = pd.DataFrame(rows); T.to_csv(f"{OUT}/common_venn.csv", index=False)
    pd.set_option("display.width", 250); print(T.round(2).to_string(index=False))
    return S_own, own


# ---------------------------------------------------------------- conditional
class Freq:
    """Pool frequencies (346 gen9 pools) held in memory; SNP / short-indel records via records.csv `col`, SV events =
    sum of member records capped at 1 (the event GEA's rule)."""

    def __init__(self):
        meta = pd.read_csv(f"{PM}/pool_gen9_snp.meta.csv"); meta_n = pd.read_csv(f"{PM}/pool_gen9_nonsnp.meta.csv")
        pools = pd.read_csv(f"{CM}/gen9.pools.csv")
        assert (pools.pool.to_numpy() == meta.pool.to_numpy()).all() and (meta_n.pool.to_numpy() == meta.pool.to_numpy()).all()
        assert not meta.site.isin(lib.EXCLUDED_SITES).any()
        self.env = pools
        self.col = {c: pd.read_csv(f"{CM}/{f}_gen9.records.csv", usecols=["col"]).col.to_numpy() for c, f in
                    (("snp", "snp"), ("indel", "smallindel"))}
        self.M = {"snp": np.load(f"{PM}/pool_gen9_snp_af.npy")[:, self.col["snp"]]}     # tested SNP records only
        N = np.load(f"{PM}/pool_gen9_nonsnp_af.npy")
        self.M["indel"] = N[:, self.col["indel"]]
        E = dict(np.load(f"{lib.SV_ADAPTIVE}/nonsnp_event_units.npz"))
        units = pd.read_csv(f"{TILE}/lfmm_sv_gen9_pc1.csv", usecols=["unit"]).unit.to_numpy()
        self.M["sv"] = np.minimum(np.stack([N[:, E["indices"][E["indptr"][u]:E["indptr"][u + 1]]].sum(1) for u in units], 1), 1)
        self.sv_row = {u: i for i, u in enumerate(units)}
        del N
        print("pool frequencies loaded: " + ", ".join(f"{k} {v.shape}" for k, v in self.M.items()), flush=True)

    def get(self, cls, rows):
        return self.M[cls][:, rows].astype(np.float64)


def latent(Y, x):
    """LFMM's latent factors (lfmm_ridge, lambda -> 0): U = Yc V_K, V_K the top right singular vectors of Yc with
    [1, climate] removed; U keeps the climate-correlated part of the structure (audit 2026-11-13: reproduces lfmm_test
    -log10 p to 2e-6 on the same matrix)."""
    Yc = Y - Y.mean(0)
    D = np.column_stack([np.ones(len(x)), x])
    Yr = Yc - D @ np.linalg.lstsq(D, Yc, rcond=None)[0]
    _, _, Vt = np.linalg.svd(Yr, full_matrices=False)
    return Yc @ Vt[:K].T


def climate_t(y, x, U, cov=None):
    """-log10 p of the climate term in y ~ 1 + x + U [+ cov] (y: pools x m); NaN where degenerate."""
    Z = np.column_stack([np.ones(len(x)), U] + ([cov] if cov is not None else []))
    A = np.column_stack([x, y])
    R = A - Z @ np.linalg.lstsq(Z, A, rcond=None)[0]
    xr, yr = R[:, 0], R[:, 1:]
    b = xr @ yr / (xr @ xr)
    df = len(x) - Z.shape[1] - 1
    res = yr - np.outer(xr, b)
    with np.errstate(invalid="ignore", divide="ignore"):
        t = b / np.sqrt((res ** 2).sum(0) / df / (xr @ xr))
    return np.clip(-np.log10(np.clip(2 * stats.t.sf(np.abs(t), df), 1e-300, 1)), 0, 300)


def resid(A, U):
    Z = np.column_stack([np.ones(A.shape[0]), U])
    return A - Z @ np.linalg.lstsq(Z, A, rcond=None)[0]


def pair_class(h_given_p, p_given_h, alpha_nlp):
    hs, ps = h_given_p > alpha_nlp, p_given_h > alpha_nlp
    return np.where(hs & ps, "both independent", np.where(hs, "hit wins", np.where(ps, "proxy wins", "indistinguishable")))


R_BINS = [0, 0.5, 0.8, 0.9, 0.95, 0.99, 1.0001]


def cond(S_own, own):
    rng = np.random.default_rng(SEED)
    F = Freq()
    # each class's own latent factors, as its own LFMM fit (SV: all events; SNP / indel: NU random records)
    Ylat = {c: F.get(c, np.sort(rng.choice(F.M[c].shape[1], min(NU, F.M[c].shape[1]), replace=False))) for c in CLS}
    rows = []
    for ax in AXES:
        x = F.env[ax].to_numpy(float); x = (x - x.mean()) / x.std(ddof=0)
        Uc = {c: latent(Ylat[c], x) for c in CLS}
        sc = scans(ax)
        for c in sc:
            sc[c]["row"] = np.arange(len(sc[c])) if c != "sv" else sc[c].unit.map(F.sv_row).to_numpy()
        for c in CLS:
            cells = [b for b, axs in S_own[c].items() if ax in axs]
            if not cells:
                continue
            d = sc[c]; lead = d.loc[d[d.block.isin(cells)].groupby("block").pval.idxmin()]
            other = ["snp"] if c != "snp" else ["indel", "sv"]
            U = Uc[c]                                               # the hit's class U, for both directions of a pair
            for r in lead.itertuples():
                y = F.get(c, [r.row])
                refit = float(climate_t(y, x, U)[0])
                out = dict(axis=ax, cls=c, block=r.block, chrom=r.chrom, pos=r.pos, lfmm_nlp=-np.log10(r.pval),
                           refit_nlp=refit, bar=own[c])
                parts = []
                for o in other:
                    w = sc[o][(sc[o].chrom == r.chrom) & (sc[o].pos >= r.pos - WIN) & (sc[o].pos <= r.pos + WIN)]
                    parts += [(o, int(rw), float(pv), int(ps)) for rw, pv, ps in zip(w.row, w.pval, w.pos)]
                out["n_other"] = len(parts)
                if parts:
                    tp = parts[int(np.argmin([pv for _, _, pv, _ in parts]))]   # 'top' over the whole window
                    if len(parts) > MAX_CAND:                       # equal draws in every direction (proxy only)
                        parts = [parts[i] for i in np.sort(rng.choice(len(parts), MAX_CAND, replace=False))]
                    Yw = np.column_stack([F.get(o, [rw]) for o, rw, _, _ in parts])
                    yt = F.get(tp[0], [tp[1]])
                    yr = resid(y, U)[:, 0]; Ywr = resid(Yw, U)
                    with np.errstate(invalid="ignore", divide="ignore"):
                        rr = np.nan_to_num((Ywr.T @ yr) / np.sqrt((Ywr ** 2).sum(0) * (yr ** 2).sum()))
                    j = int(np.argmax(np.abs(rr)))
                    ytr = resid(yt, U)[:, 0]
                    r_top = float(ytr @ yr / np.sqrt((ytr ** 2).sum() * (yr ** 2).sum()))
                    o, _, pv, ps = parts[j]
                    p_alone = float(climate_t(Yw[:, [j]], x, U)[0])
                    h_given_p = float(climate_t(y, x, U, Yw[:, j])[0])
                    p_given_h = float(climate_t(Yw[:, [j]], x, U, y[:, 0])[0])
                    out.update(proxy_cls=o, proxy_pos=ps, proxy_r=float(rr[j]), proxy_refit_nlp=p_alone,
                               hit_given_proxy_nlp=h_given_p, proxy_given_hit_nlp=p_given_h,
                               top_cls=tp[0], top_pos=tp[3], top_r=r_top,
                               hit_given_top_nlp=float(climate_t(y, x, U, yt[:, 0])[0]))
                rows.append(out)
        C = pd.DataFrame(rows)
        C.to_csv(f"{OUT}/cond_cells.csv", index=False)                 # written after every axis
        print(f"  {ax}: {len(C)} cells so far", flush=True)
    C = pd.DataFrame(rows)
    alpha = -np.log10(0.05)
    C["pair"] = pair_class(C.hit_given_proxy_nlp.fillna(0), C.proxy_given_hit_nlp.fillna(0), alpha)
    C.loc[C.proxy_cls.isna(), "pair"] = "no candidate"
    C.loc[C.proxy_r.abs() > 1 - 1e-8, "pair"] = "indistinguishable"        # identical carrier sets: no test possible
    C["gap"] = C.refit_nlp - C.proxy_refit_nlp                          # hit's marginal strength over the proxy's
    C["r_bin"] = pd.cut(C.proxy_r.abs(), R_BINS, right=False)
    C["refit_sig"] = C.refit_nlp > C.bar
    C.to_csv(f"{OUT}/cond_cells.csv", index=False)
    summ = []
    for c, g in C.groupby("cls"):
        ok = g[g.refit_sig & g.proxy_cls.notna()]
        rec = dict(cls=c, n_cells=len(g), n_blocks=g.block.nunique(),
                   refit_vs_lfmm_r=float(np.corrcoef(g.lfmm_nlp, g.refit_nlp)[0, 1]),
                   refit_still_sig=float(g.refit_sig.mean()), n_tested=len(ok),
                   median_abs_proxy_r=float(ok.proxy_r.abs().median()), n_r99=int((ok.proxy_r.abs() >= 0.99).sum()),
                   survive_own_bar_given_proxy=float((ok.hit_given_proxy_nlp.fillna(0) > ok.bar).mean()),
                   survive_p05_given_proxy=float((ok.hit_given_proxy_nlp.fillna(0) > alpha).mean()),
                   survive_own_bar_given_top=float((ok.hit_given_top_nlp.fillna(0) > ok.bar).mean()),
                   **{f"pair_{k}": float((ok.pair == k).mean()) for k in
                      ("hit wins", "proxy wins", "both independent", "indistinguishable")})
        summ.append(rec)
    Sm = pd.DataFrame(summ); Sm.to_csv(f"{OUT}/cond_summary.csv", index=False)
    # hit-wins by |r| bin with block-clustered bootstrap CIs (a block recurs across axes)
    T = C[C.refit_sig & C.proxy_cls.notna()].copy(); T["hw"] = (T.pair == "hit wins").astype(float)
    brows = []
    for (c, rb), g in T.groupby(["cls", "r_bin"], observed=True):
        blk = g.groupby("block").hw.agg(["sum", "size"])
        Bi = rng.integers(0, len(blk), size=(2000, len(blk)))
        bs = blk["sum"].to_numpy()[Bi].sum(1) / blk["size"].to_numpy()[Bi].sum(1)
        brows.append(dict(cls=c, r_bin=str(rb), n_cells=len(g), n_blocks=len(blk), hit_wins=g.hw.mean(),
                          lo=np.quantile(bs, 0.025), hi=np.quantile(bs, 0.975),
                          indistinguishable=float((g.pair == "indistinguishable").mean()),
                          proxy_wins=float((g.pair == "proxy wins").mean()),
                          both_independent=float((g.pair == "both independent").mean()),
                          median_gap=float(g.gap.median())))
    B = pd.DataFrame(brows); B.to_csv(f"{OUT}/cond_pairs_by_r.csv", index=False)
    # class effect on hit-wins at matched linkage and strength gap (logistic, block-clustered SE), indel = reference
    import statsmodels.formula.api as smf
    T["atanh_r"] = np.arctanh(np.clip(T.proxy_r.abs(), 0, 0.999999))
    import statsmodels.api as sm
    T["is_sv"], T["is_snp"] = (T.cls == "sv").astype(float), (T.cls == "snp").astype(float)   # indel = reference
    m = smf.glm("hw ~ is_sv + is_snp + atanh_r + gap", data=T, family=sm.families.Binomial()) \
        .fit(cov_type="cluster", cov_kwds={"groups": T.block.astype("category").cat.codes})
    ci = m.conf_int()
    L = pd.DataFrame(dict(coef=m.params, lo=ci[0], hi=ci[1], p=m.pvalues)); L.to_csv(f"{OUT}/cond_class_logit.csv")
    # tightness of the SV / indel / SNP hits' proxies, one cell per block
    P = (T.assign(ar=T.proxy_r.abs()).groupby(["cls", "block"]).ar.median().groupby("cls")
         .agg(median="median", q25=lambda v: v.quantile(.25), q75=lambda v: v.quantile(.75), n_blocks="size"))
    P.to_csv(f"{OUT}/cond_proxy_tightness.csv")
    pd.set_option("display.width", 250)
    print(Sm.round(3).T.to_string()); print(B.round(3).to_string(index=False)); print(L.round(3).to_string()); print(P.round(3))


if __name__ == "__main__":
    S_own, own = common()
    cond(S_own, own)
