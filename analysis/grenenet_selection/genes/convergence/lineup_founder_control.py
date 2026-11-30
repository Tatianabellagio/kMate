#!/usr/bin/env python
"""Is a candidate's climate gradient specific to its locus, or does its set of carrier founders show it genome-wide?

kMate gives a variant's frequency as (h @ carriers) / (h @ called) per sample, with h the founder mixture of the variant's own
chromosome. A selfing founder that rises tends to rise on every chromosome, so a gradient may belong to the founders and not to the
locus. Each unit is scored on its best GEA axis, over the GEA's pools (each plot's last generation, flower-weighted, 30 gardens):
  r_own      carriers' frequency from h of the unit's own chromosome (checked against pool_gen9_nonsnp_af.npy)
  r_other    the same carriers and called founders, h from the other four chromosomes (unlinked)
  r_resid    garden means of own regressed on other, then correlated with the axis: what the locus adds to its founder set
  pct_*      lineup units only: share of N_NULL random founder sets of the same size, called founders fixed, whose |r| on that axis
             (h from the other four chromosomes) is below |r_own| and |r_other|
Also, lineup units only: SNP scan within WINDOW (the unit's axis and any of the 22) and carrier r2 among PKP3's neighbouring SV hits.
r only, no LFMM. Exploratory. env: kmate, sbatch. Writes results{VSUF}/lineup_founder_control_{sv_hits,lineup,snp_window}.csv
"""
import os, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))
sys.path.insert(0, f"{HERE}/v2")
import lib                                                       # noqa: E402
import units as UN                                               # noqa: E402

D = f"{lib.CONV_RESULTS}/candidate_list_v2_events_cr50"
CHROMS = lib.CHROMS
N_NULL, WINDOW, SEED = 1000, 5000, 0
AXES = [f"bio{i}" for i in range(1, 20)] + ["pc1", "pc2", "pc3"]
EXTRA = {"PKP3_215bp": 556067, "AT1G32430_2371bp": 556089, "PKP3_471bp": 556095}


def sample_h():
    """{chrom: samples x founders}, sample -> pool row and weight, founders; the pools and order of pool_gen9_nonsnp.meta.csv."""
    meta = pd.read_csv(f"{lib.POOL_MATRICES}/pool_gen9_nonsnp.meta.csv")
    assert not meta.site.isin(lib.EXCLUDED_SITES).any()
    row = {p: i for i, p in enumerate(meta.pool)}
    pt = lib.pool_table(); pt = pt[pt.pool.isin(row)].reset_index(drop=True)
    H = {c: [] for c in CHROMS}; founders = None
    for r in pt.itertuples():
        for c in CHROMS:
            z = np.load(f"{lib.OUT}/{r.sampleid}_{c}.h_per_chrom.npz", allow_pickle=True)
            fo = z["founders"].astype(str)
            if founders is None: founders = fo
            assert np.array_equal(fo, founders)
            H[c].append(z[c].astype(float))
    print(f"{len(pt)} samples, {len(meta)} pools, {len(founders)} founders", flush=True)
    return {c: np.array(v) for c, v in H.items()}, pt.pool.map(row).to_numpy(), pt.flowerscollected.to_numpy(float), meta, founders


def pool_af(Hc, car, cal, pool_row, w, n_pools):
    """Per-sample ratio, then flower-weighted mean per pool (build_pool_matrix.py). car, cal: founders x k float."""
    num, den = Hc @ car, Hc @ cal
    with np.errstate(divide="ignore", invalid="ignore"):
        af = num / den
    out = np.zeros((n_pools, car.shape[1])); ws = np.zeros((n_pools, car.shape[1]))
    ok = np.isfinite(af); W = w[:, None] * ok
    np.add.at(out, pool_row, np.where(ok, af, 0) * W); np.add.at(ws, pool_row, W)
    with np.errstate(divide="ignore", invalid="ignore"):
        return out / ws


def other_af(H, chrom, car, cal, pool_row, w, n_pools):
    """Mean over the other four chromosomes of pool_af."""
    return np.nanmean([pool_af(H[c], car, cal, pool_row, w, n_pools) for c in CHROMS if c != chrom], axis=0)


def garden_means(af, site, sites):
    return np.array([np.nanmean(af[site == s], axis=0) for s in sites])


def corr(x, y):
    return float(np.corrcoef(x, y)[0, 1]) if np.std(x) > 0 and np.std(y) > 0 else np.nan


def score(g_own, g_oth, x):
    b = np.polyfit(g_oth, g_own, 1)
    return corr(g_own, x), corr(g_oth, x), corr(g_own - np.polyval(b, g_oth), x)


def main():
    rng = np.random.default_rng(SEED)
    H, pool_row, w, meta, founders = sample_h()
    n_pools = len(meta); site = meta.site.to_numpy(); sites = np.unique(site)
    cl = lib.garden_climate().reindex(sites)
    Pl = pd.read_csv(f"{D}/gea_pool.csv", low_memory=False).drop_duplicates("unit").set_index("unit")
    v = pd.read_csv(f"{D}/v2_candidate_list.csv", low_memory=False)
    SV = Pl.index[Pl.vclass == "sv"].tolist()
    names = {}
    for sym in "PKP3 CIPK3 AOP1 AFP2 ABI5 PUB8 CPK32 GORK WDR5A VIP6 HIP1 ALA6 SMXL6 TIC CRK45 AGL100 AT2G17160 AT1G52180".split():
        names[sym] = int(v.loc[(v.symbol == sym) | (v.gene == sym), "best_unit"].iloc[0])
    names["CRK14"] = 1633052; names.update(EXTRA)
    lineup = list(names.values()); ids = sorted(set(SV) | set(lineup))
    UN._cache["U"] = dict(np.load(UN.UNITS_NPZ, allow_pickle=True))
    fo, car, cal = UN.carrier_matrix(ids)
    order = pd.Series(np.arange(len(fo)), index=fo).reindex(founders).to_numpy(); assert not np.isnan(order).any()
    car, cal = car[order.astype(int)].astype(float), cal[order.astype(int)].astype(float); pos = {u: j for j, u in enumerate(ids)}

    # the check: own-chromosome frequency must reproduce the GEA matrix
    M = np.load(f"{lib.POOL_MATRICES}/pool_gen9_nonsnp_af.npy", mmap_mode="r")
    Uz = UN._cache["U"]; ch = UN.info(ids).set_index("unit").chrom
    rows = []
    for c in CHROMS:
        us = [u for u in ids if ch[u] == c]
        if not us: continue
        j = [pos[u] for u in us]
        own = pool_af(H[c], car[:, j], cal[:, j], pool_row, w, n_pools); oth = other_af(H, c, car[:, j], cal[:, j], pool_row, w, n_pools)
        G_own, G_oth = garden_means(own, site, sites), garden_means(oth, site, sites)
        for k, u in enumerate(us):
            ax = Pl.best_axis[u]
            mem = Uz["indices"][Uz["indptr"][u]:Uz["indptr"][u + 1]]
            ref = np.asarray(M[:, mem], float).sum(1)
            rr = corr(np.nan_to_num(own[:, k]), np.nan_to_num(ref))
            ro, ra, rs = score(G_own[:, k], G_oth[:, k], cl[ax].to_numpy())
            rows.append(dict(unit=u, chrom=c, axis=ax, nlp=Pl.best_nlp[u], carriers=int(car[:, pos[u]].sum()), called=int(cal[:, pos[u]].sum()),
                             check_vs_gea_matrix=rr, r_own=ro, r_other=ra, r_resid=rs))
    R = pd.DataFrame(rows).set_index("unit")
    print("own vs GEA matrix: median r", round(R.check_vs_gea_matrix.median(), 5), "min", round(R.check_vs_gea_matrix.min(), 4), flush=True)
    S = R.loc[[u for u in SV if u in R.index]].copy(); S.to_csv(f"{lib.CONV_RESULTS}/lineup_founder_control_sv_hits.csv")
    print("all SV hits: median |r_own|", round(S.r_own.abs().median(), 3), "|r_other|", round(S.r_other.abs().median(), 3), "|r_resid|", round(S.r_resid.abs().median(), 3),
          "same sign", round((np.sign(S.r_own) == np.sign(S.r_other)).mean(), 3), flush=True)

    # lineup: random founder sets
    out = []
    for name, u in names.items():
        x = R.loc[u]; c = x.chrom; j = pos[u]; called = np.flatnonzero(cal[:, j] > 0); n = int(car[:, j].sum()); mi = min(n, len(called) - n)
        A = np.zeros((len(founders), N_NULL)); K = np.repeat(cal[:, [j]], N_NULL, axis=1)
        for b in range(N_NULL):
            A[rng.choice(called, n, replace=False), b] = 1
        G = garden_means(other_af(H, c, A, K, pool_row, w, n_pools), site, sites)
        ax = cl[x.axis].to_numpy(); nr = np.abs([corr(G[:, b], ax) for b in range(N_NULL)])
        d = x.to_dict(); d.update(name=name, unit=u, minor=mi, null_median=float(np.nanmedian(nr)), null_95=float(np.nanquantile(nr, .95)),
                                  pct_r_own=float((nr < abs(x.r_own)).mean()), pct_r_other=float((nr < abs(x.r_other)).mean()),
                                  rank_resid_in_sv=float((S.r_resid.abs() < abs(x.r_resid)).mean()), rank_own_in_sv=float((S.r_own.abs() < abs(x.r_own)).mean()))
        out.append(d); print(name, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in d.items() if k in ("axis", "r_own", "r_other", "r_resid", "pct_r_own", "pct_r_other", "rank_resid_in_sv")}, flush=True)
    pd.DataFrame(out).to_csv(f"{lib.CONV_RESULTS}/lineup_founder_control_lineup.csv", index=False)

    # PKP3 neighbours: carrier r2
    pk = {k: names[k] for k in ("PKP3", *EXTRA)}
    for a in pk:
        for b in pk:
            if a < b:
                m = (cal[:, pos[pk[a]]] > 0) & (cal[:, pos[pk[b]]] > 0)
                print(f"carrier r2 {a} - {b}: {corr(car[m, pos[pk[a]]], car[m, pos[pk[b]]]) ** 2:.3f} (n={m.sum()})", flush=True)

    # SNP scan near each lineup unit
    I = UN.info(lineup).set_index("unit"); snp = []
    tbl = {ax: pd.read_csv(f"{lib.GEA_TILE}/lfmm_snp_gen9_{ax}.csv", usecols=["chrom", "pos", "pval"]) for ax in AXES}
    for name, u in names.items():
        p = I.pos[u]; c = I.chrom[u]; ax0 = Pl.best_axis[u]; d = dict(name=name, unit=u, axis=ax0, nlp=Pl.best_nlp[u]); n_any = 0; best_any = 0
        for ax, t in tbl.items():
            bon = -np.log10(0.05 / len(t)); q = t[(t.chrom == c) & t.pos.between(p - WINDOW, p + WINDOW)]; nl = -np.log10(q.pval)
            n_any += int((nl >= bon).sum()); best_any = max(best_any, float(nl.max()) if len(nl) else 0)
            if ax == ax0:
                d.update(snp_bonf=bon, snp_max_same_axis=float(nl.max()) if len(nl) else np.nan, snps_above_snp_bonf_same_axis=int((nl >= bon).sum()), snps_in_window=len(q))
        d.update(snp_hits_any_axis=n_any, snp_max_any_axis=best_any); snp.append(d)
    W = pd.DataFrame(snp); W.to_csv(f"{lib.CONV_RESULTS}/lineup_founder_control_snp_window.csv", index=False)
    print(W.round(2).to_string(index=False), flush=True)
    print("done", flush=True)


if __name__ == "__main__":
    main()
