#!/usr/bin/env python
"""The FLC-region tests of the advisor's Drive folder (`flc`), redone on the production panel (arch3v2, 30 gardens), for every SV event
around FLC whatever its frequency, plus the two GEA-relevant small alleles (the 6-bp intron-1 deletion, the intron-1 bio6 SNP).

Exploratory: the alleles are rare, called in 76-77 long-read founders only, and frequencies are within those founders. Alleles with an
identical carrier set are one test (`cset`), the first label standing for the rest. The SNP has no null or function test (site, climate,
r2 and denominator only). Site delta p is an unweighted plot mean; site and year-1 frequencies are flower-weighted.
  focal       the alleles, carriers, called founders, region and TE family (from n_gaps/results/flc_records.csv)
  site        site-level frequency per generation, flower-weighted
  climate     year 3 - year 1 per plot, and year-1 frequency, against site bio1, bio6, bio12 (Kendall)
  null        each carrier set against genome-wide SV events called in 76-78 founders, starting frequency within 20% (50% if fewer than
              100 candidates, column `widened`), on six statistics; p = 2(1 + tail)/(1 + n). Null events cluster, so p is optimistic
  ld          pool-frequency r2 between the alleles
  mass        frequency against the kMate founder mass of carriers (not independent of kMate: the frequency is computed from it) and the
              called mass per pool, with pred = carrier/called per timepoint then flower-averaged, as build_pool_matrix does
  function    carriers against other called founders: FLC expression, FT10, FT16, home bio1/bio6/bio12, also after 3 kinship PCs
  lfmm        the GEA's own LFMM (K = 16, raw p) with the rare SV events added to the 0.30-floor SV scan; the indel and the SNP are read
              from the 0.30-floor scans of their own classes, with those thresholds. Lambda is stated, nothing is corrected
Steps: tests; lfmm_axis <axis>; lfmm_report. env: kmate. Run through flc_advisor_submit.sh."""
import glob, os, subprocess, sys
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy.stats import kendalltau, mannwhitneyu, rankdata

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import lib                                                       # noqa: E402

assert lib.PANEL == "arch3v2"
R = f"{HERE}/results"
OUT = f"{R}/flc_advisor_arch3v2"; os.makedirs(OUT, exist_ok=True)
NG = f"{os.path.dirname(lib.GEA)}/panel_qc/pangenie_accuracy/n_gaps/results"
FT = {"FT10": f"{lib.PROJ}/data/arapheno_ft/ft_261.csv", "FT16": f"{lib.PROJ}/data/arapheno_ft/ft_262.csv"}
BUB = (3_163_568, 3_163_568 + 46_710)
WIN = (3_172_000, 3_185_000)
INTRON1 = (3_175_662, 3_179_154)
FLC = "AT5G10140"
EXTRA_UNIT = (3_175_803, -6)                                      # the 6-bp intron-1 deletion
SNP_POS = 3_177_330                                               # the intron-1 SNP that passed at the 0.30 floor
AXES3 = ["bio1", "bio6", "bio12"]
AXES = [f"bio{i}" for i in range(1, 20)] + ["pc1", "pc2", "pc3"]
SV_BP = 50
U = np.load(f"{lib.SV_ADAPTIVE}/nonsnp_event_units.npz")
ptr, ind = U["indptr"], U["indices"]
idx = np.load(f"{lib.AF_STORE}/index_nonsnp.npz", allow_pickle=True)
nu = len(ptr) - 1
M_all = sp.csr_matrix((np.ones(len(ind)), (np.repeat(np.arange(nu), np.diff(ptr)), ind)), shape=(nu, len(idx["pos"])))
uchrom = idx["chrom"][U["rep"]].astype(str); upos = idx["pos"][U["rep"]].astype(int)
url, ual = idx["ref_len"][U["rep"]].astype(int), idx["alt_len"][U["rep"]].astype(int)


def focal_units():
    m = (uchrom == "Chr5") & (upos >= WIN[0]) & (upos < WIN[1])
    sv = m & (np.abs(U["dlen"]) > SV_BP)
    extra = (uchrom == "Chr5") & (upos == EXTRA_UNIT[0]) & (U["dlen"] == EXTRA_UNIT[1])
    assert extra.sum() == 1
    return np.where(sv | extra)[0]


def unit_freq(units, g):
    af = np.load(f"{lib.POOL_MATRICES}/pool_gen{g}_nonsnp_af.npy")
    meta = pd.read_csv(f"{lib.POOL_MATRICES}/pool_gen{g}_nonsnp.meta.csv")
    assert len(meta) == af.shape[0] and not meta.site.astype(int).isin(lib.EXCLUDED_SITES).any()
    F = np.minimum(af @ M_all[units].T.toarray(), 1.0)                # pools x units
    return F, meta


def carrier_sets(units, snp_row=None):
    """Founders (231 bool) carrying and called, positionally: af_store order = panel order within Chr5."""
    base = lib.var_pa_prefix("Chr5")
    meta = np.load(f"{base}.meta.npz", allow_pickle=True)
    pa = sp.load_npz(f"{base}.var_pa.npz").tocsc(); vc = sp.load_npz(f"{base}.var_called.npz").tocsc()
    rl, al = meta["ref_len"].astype(int), meta["alt_len"].astype(int)
    is_snp = (rl == 1) & (al == 1)
    where = np.where(idx["chrom"].astype(str) == "Chr5")[0]
    panel = np.where(~is_snp)[0]
    assert len(where) == len(panel) and np.array_equal(idx["pos"][where].astype(int), meta["pos"][panel].astype(int))
    assert np.array_equal(idx["ref_len"][where].astype(int), rl[panel])
    out = {}
    for u in units:
        recs = panel[ind[ptr[u]:ptr[u + 1]] - where[0]]
        out[int(u)] = (np.asarray(pa[:, recs].sum(1)).ravel() > 0, np.asarray(vc[:, recs].sum(1)).ravel() > 0)
    if snp_row is not None:
        si = np.load(f"{lib.AF_STORE}/index_snp.npz", allow_pickle=True)
        w = np.where(si["chrom"].astype(str) == "Chr5")[0]; ps = np.where(is_snp)[0]
        assert len(w) == len(ps) and np.array_equal(si["pos"][w].astype(int), meta["pos"][ps].astype(int))
        r = ps[snp_row - w[0]]
        out[f"snp{snp_row}"] = (np.asarray(pa[:, [r]].sum(1)).ravel() > 0, np.asarray(vc[:, [r]].sum(1)).ravel() > 0)
    return out, meta["founders"].astype(str)


def stats_one(F1, F3, m1, m3, site_axis):
    """F1, F3: pools x units at years 1 and 3. Plots present at both years only. Returns the advisor's six statistics per unit."""
    k1 = m1["site"].astype(str) + "_" + m1["plot"].astype(str); k3 = m3["site"].astype(str) + "_" + m3["plot"].astype(str)
    s = pd.Series(np.arange(len(k1)), index=k1); j = s.reindex(k3).to_numpy(); ok = ~np.isnan(j)
    a, b = F1[j[ok].astype(int)], F3[ok]
    d = b - a; sites = m3.site.to_numpy()[ok]
    present = a > .001
    out = {"mean_d31_pp": 100 * d.mean(0), "frac_y3_lost_all_plots": (b <= .001).mean(0),
           "frac_lost_if_present_y1": np.where(present.sum(0) > 0, ((b <= .001) & present).sum(0) / np.maximum(present.sum(0), 1), np.nan)}
    ch = np.abs(d) > 1e-4
    out["frac_up_of_changed"] = np.where(ch.sum(0) > 0, ((d > 1e-4).sum(0)) / np.maximum(ch.sum(0), 1), np.nan)
    hi = a > .02
    out["lost_2pct_to_05"] = np.where(hi.sum(0) > 0, ((b < .005) & hi).sum(0) / np.maximum(hi.sum(0), 1), np.nan)
    sd = pd.DataFrame(d).groupby(sites).mean()
    for ax in ("bio1", "bio6"):
        x = site_axis[ax].reindex(sd.index).to_numpy()
        out[f"tau_d31_{ax}"] = np.array([kendalltau(sd.iloc[:, i], x).statistic for i in range(d.shape[1])])
    return pd.DataFrame(out), a, b, sites, len(sd)


def tests():
    fu = focal_units()
    N = (np.abs(U["dlen"]) > SV_BP) & np.isin(U["ncal"], [76, 77, 78]) & ~((uchrom == "Chr5") & (upos >= BUB[0]) & (upos < BUB[1]))
    nu_ = np.where(N)[0]
    all_u = np.concatenate([fu, nu_])
    print(f"focal units {len(fu)}; candidate null units (SV events called in 76-78 founders, outside the bubble) {len(nu_)}", flush=True)
    p0 = np.load(f"{lib.AF_STORE}/p0_nonsnp.npy")
    up0 = np.minimum(M_all[all_u] @ p0.astype(float), 1)
    FF, Ms = {}, {}
    for g in (1, 2, 3):
        FF[g], Ms[g] = unit_freq(all_u, g)
        print("gen", g, FF[g].shape, flush=True)
    # the SNP, by its record in the 0.30 scan
    SNP = pd.read_csv(f"{R}/lfmm_cr30_arch3v2/lfmm_snp_gen9_bio6.csv.gz", usecols=["chrom", "pos", "col"])
    sr = SNP[(SNP.chrom.astype(str) == "Chr5") & (SNP.pos == SNP_POS)]
    assert len(sr) == 1
    scol = int(sr.col.iloc[0])
    Fs = {g: np.load(f"{lib.POOL_MATRICES}/pool_gen{g}_snp_af.npy", mmap_mode="r")[:, scol].astype(float) for g in (1, 2, 3)}
    p0s = float(np.load(f"{lib.AF_STORE}/p0_snp.npy")[scol])
    sets, founders = carrier_sets(fu, scol)

    te = pd.read_csv(f"{NG}/flc_records.csv"); te = te[te.panel == "production"]
    te = te.drop_duplicates(["pos", "ref_len", "alt_len"]).set_index(["pos", "ref_len", "alt_len"]).te_family
    def region(p):
        return "promoter" if p > 3_179_448 else "intron1" if INTRON1[0] <= p <= INTRON1[1] else "3prime" if p < 3_173_497 else "gene_other"
    fo = []
    for i, u in enumerate(fu):
        c, k = sets[int(u)]
        fo.append(dict(unit=int(u), pos=int(upos[u]), ref_len=int(url[u]), alt_len=int(ual[u]), dlen=int(U["dlen"][u]), members=int(ptr[u + 1] - ptr[u]), n_carriers=int(c.sum()), n_called=int(k.sum()),
                       region=region(int(upos[u])), te=te.get((int(upos[u]), int(url[u]), int(ual[u])), ""), p0=up0[i], label=f"{int(U['dlen'][u]):+d}@{int(upos[u])}"))
    c, k = sets[f"snp{scol}"]
    fo.append(dict(unit=-1, pos=SNP_POS, ref_len=1, alt_len=1, dlen=0, members=1, n_carriers=int(c.sum()), n_called=int(k.sum()), region=region(SNP_POS), te="", p0=p0s, label=f"SNP@{SNP_POS}"))
    FO = pd.DataFrame(fo)
    keys = [sets[int(u)][0].tobytes() for u in fu] + [sets[f"snp{scol}"][0].tobytes()]
    first = {}
    for k_, l_ in zip(keys, FO.label):
        first.setdefault(k_, l_)
    FO["cset"] = [first[k_] for k_ in keys]
    FO.to_csv(f"{OUT}/focal.csv", index=False)
    pd.set_option("display.width", 240); pd.set_option("display.max_rows", 300); pd.set_option("display.max_columns", 40)
    pd.set_option("display.float_format", lambda v: f"{v:.3g}")
    print("\n== alleles\n", FO.drop(columns="unit").to_string(index=False))
    nf = len(fu)
    Foc = {g: np.column_stack([FF[g][:, :nf], Fs[g]]) for g in (1, 2, 3)}
    labels = FO.label.tolist()

    # site frequency, flower-weighted
    rows = []
    for g in (1, 2, 3):
        m = Ms[g]; w = m.total_flowers.to_numpy(float)
        for i, l in enumerate(labels):
            d = pd.DataFrame(dict(site=m.site, f=Foc[g][:, i], w=w))
            d = d[d.w > 0].groupby("site").apply(lambda x: np.average(x.f, weights=x.w), include_groups=False)
            rows.append(dict(label=l, generation=g, sites=len(d), median=d.median(), q10=d.quantile(.1), q90=d.quantile(.9), max=d.max()))
    S = pd.DataFrame(rows); S.to_csv(f"{OUT}/site_frequency.csv", index=False)
    print("\n== site frequency per year, flower-weighted, % \n", S.assign(median=100 * S["median"]).pivot(index="label", columns="generation", values="median").reindex(labels).round(2).to_string())

    # against climate
    site_axis = Ms[3].groupby("site")[AXES3].first()
    site_all = pd.concat([Ms[g].groupby("site")[AXES3].first() for g in (1, 2, 3)]).groupby(level=0).first()
    rows = []
    _, a, b, sites, _ = stats_one(Foc[1], Foc[3], Ms[1], Ms[3], site_axis)
    sd = pd.DataFrame(b - a).groupby(sites).mean()
    m = Ms[1]; w = m.total_flowers.to_numpy(float)
    y1 = pd.DataFrame(Foc[1]).assign(site=m.site.to_numpy(), w=w).groupby("site").apply(lambda x: pd.Series(np.average(x.drop(columns=["w"]).to_numpy(), axis=0, weights=x.w)), include_groups=False)
    for i, l in enumerate(labels):
        for ax in AXES3:
            r1 = kendalltau(sd.iloc[:, i], site_axis[ax].reindex(sd.index)); r2 = kendalltau(y1.iloc[:, i], site_all[ax].reindex(y1.index))
            rows.append(dict(label=l, axis=ax, tau_d31=r1.statistic, p_d31=r1.pvalue, n_d31=len(sd), tau_y1=r2.statistic, p_y1=r2.pvalue, n_y1=len(y1)))
    C = pd.DataFrame(rows); C.to_csv(f"{OUT}/climate.csv", index=False)
    print(f"\n== Kendall tau against site climate, {len(C)} d31 tests: smallest p (uncorrected)\n", C.sort_values("p_d31").head(12).to_string(index=False))
    print("\n== year-1 frequency against climate, smallest p (uncorrected)\n", C.sort_values("p_y1").head(8)[["label", "axis", "tau_y1", "p_y1", "n_y1"]].to_string(index=False))

    # null: frequency- and support-matched SV events
    st_all, *_ = stats_one(FF[1], FF[3], Ms[1], Ms[3], site_axis)
    y = np.log10(np.maximum(up0, 1e-4))
    rows = []
    done = set()
    for i in range(nf):
        l = labels[i]
        if FO.cset[i] in done:
            continue
        done.add(FO.cset[i])
        ok = np.abs(y[nf:] - y[i]) <= np.log10(1.2)
        cols = np.where(ok)[0] + nf
        wide = False
        if len(cols) < 100:
            ok = np.abs(y[nf:] - y[i]) <= np.log10(1.5); cols = np.where(ok)[0] + nf; wide = True
        for s in st_all.columns:
            v = st_all[s].iloc[i]; n_ = st_all[s].iloc[cols].dropna().to_numpy()
            if len(n_) < 30 or not np.isfinite(v):
                rows.append(dict(label=l, stat=s, value=v, n_null=len(n_), widened=wide)); continue
            lo, hi = (n_ <= v).sum(), (n_ >= v).sum()
            rows.append(dict(label=l, stat=s, value=v, n_null=len(n_), widened=wide, null_median=np.median(n_), pct=100 * (n_ < v).mean(), p2=min(1, 2 * (1 + min(lo, hi)) / (1 + len(n_)))))
    Z = pd.DataFrame(rows)
    ok = Z.p2.notna()
    r_ = rankdata(Z.p2[ok], method="max")
    q_ = np.minimum.accumulate((Z.p2[ok].to_numpy() * ok.sum() / r_)[np.argsort(-r_)])
    Z.loc[ok, "q_bh"] = np.minimum(q_[np.argsort(np.argsort(-r_))], 1)
    Z.to_csv(f"{OUT}/null_comparison.csv", index=False)
    print(f"\n== against matched null: {Z.label.nunique()} carrier sets, {ok.sum()} tests, p2 < 0.05: {(Z.p2 < .05).sum()}, min q {Z.q_bh.min():.3g}, q < 0.1: {(Z.q_bh < .1).sum()}\n", Z.sort_values("p2").head(20).to_string(index=False))

    # r2 between alleles over pools
    X = np.vstack([Foc[g] for g in (1, 2, 3)])
    keep = X.std(0) > 0
    r2 = np.corrcoef(X[:, keep].T) ** 2
    pd.DataFrame(r2, index=np.array(labels)[keep], columns=np.array(labels)[keep]).to_csv(f"{OUT}/r2_matrix.csv")

    # denominators: within-called frequency against the founder mass of carriers
    pools = pd.concat([Ms[g].assign(generation=g, row=np.arange(len(Ms[g]))) for g in (1, 2, 3)], ignore_index=True)
    pt = lib.pool_table(); pt = pt[pt.pool.isin(pools.pool)]
    H, W, smp = {}, {}, {}
    for pool, x in pt.groupby("pool"):
        for _, r_ in x.iterrows():
            f = f"{lib.OUT}/{r_.sampleid}_Chr5.h_per_chrom.npz"
            assert os.path.exists(f), f
            z = np.load(f, allow_pickle=True)
            assert np.array_equal(z["founders"].astype(str), founders)
            H.setdefault(pool, []).append(z["Chr5"].astype(float)); W.setdefault(pool, []).append(float(r_.flowerscollected))
    H = {p: np.array(v) for p, v in H.items()}; W = {p: np.array(v) for p, v in W.items()}
    print("\npools with h", len(H), flush=True)
    rows = []
    for i, l in enumerate(labels):
        key = int(fu[i]) if i < nf else f"snp{scol}"
        c, k = sets[key]
        cm = np.zeros(len(pools)); km = np.zeros(len(pools)); pred = np.zeros(len(pools))
        for j, p in enumerate(pools.pool):
            ca, ka = H[p] @ c, H[p] @ k
            cm[j] = np.average(ca, weights=W[p]); km[j] = np.average(ka, weights=W[p])
            pred[j] = np.average(np.divide(ca, ka, out=np.zeros_like(ca), where=ka > 0), weights=W[p])
        f = X[:, i]
        rows.append(dict(label=l, carriers=int(c.sum()), called=int(k.sum()), mean_freq=f.mean(), mean_carrier_mass=cm.mean(), median_called_mass=np.median(km), low_mass_pools=(km < .1).mean(),
                         slope=np.polyfit(cm, f, 1)[0] if cm.std() > 0 else np.nan, r=np.corrcoef(cm, f)[0, 1] if cm.std() > 0 and f.std() > 0 else np.nan,
                         r_freq_called_mass=np.corrcoef(km, f)[0, 1] if f.std() > 0 else np.nan, max_abs_formula_error=np.abs(f - pred).max()))
    Ma = pd.DataFrame(rows); Ma.to_csv(f"{OUT}/denominator.csv", index=False)
    print("\n== frequency vs kMate founder mass of carriers (circular by construction; formula error is rounding only if the units are single records, and small otherwise)\n", Ma.to_string(index=False))

    # founder-level function and origin
    X_e = lib.expression([FLC]).T
    X_e.index = X_e.index.astype(str)
    expr = np.log2(X_e[FLC] + 1)
    ph = {"FLC_expr": expr}
    for n, p in FT.items():
        t = pd.read_csv(p); print(n, list(t.columns)[:6], len(t))
        idc = [c for c in t.columns if c.lower() in ("accession_id", "accession", "ecotype_id", "ecotypeid")][0]
        vc_ = [c for c in t.columns if c.lower() in ("phenotype_value", "value", n.lower(), n)][0]
        ph[n] = t.groupby(t[idc].astype(str))[vc_].mean()
    FC = lib.founder_climate(); FC.index = FC.index.astype(str)
    for a_ in AXES3:
        ph[f"home_{a_}"] = FC[a_]
    PH = pd.DataFrame(ph)
    K = pd.read_csv(f"{lib.BURDEN_RESULTS}/kinship.csv", index_col=0); K.index = K.index.astype(str); K.columns = K.columns.astype(str)
    vals, vecs = np.linalg.eigh(K.loc[founders, founders].to_numpy())
    pcs = pd.DataFrame(vecs[:, -3:], index=founders)
    groups = {}
    for i, u in enumerate(fu):
        if FO.cset[i] == labels[i]:                               # one test per carrier set
            groups[labels[i]] = sets[int(u)]
    def union(mask_units):
        c = np.zeros(231, bool); k = np.zeros(231, bool)
        for u in mask_units:
            c |= sets[int(u)][0]; k |= sets[int(u)][1]
        return c, k
    fof = FO.iloc[:nf]
    groups["ANY intron-1 insertion >= 500 bp"] = union(fu[((fof.region == "intron1") & (fof.dlen >= 500)).to_numpy()])
    groups["ANY promoter insertion >= 500 bp"] = union(fu[((fof.region == "promoter") & (fof.dlen >= 500)).to_numpy()])
    rows = []
    for l, (c, k) in groups.items():
        for ph_name in PH.columns:
            d = pd.DataFrame(dict(y=PH[ph_name].reindex(founders).to_numpy(), c=c, k=k), index=founders)
            d = d[d.k & d.y.notna()]
            a_, b_ = d.y[d.c], d.y[~d.c]
            row = dict(label=l, phenotype=ph_name, n_car=len(a_), n_non=len(b_), med_car=a_.median() if len(a_) else np.nan, med_non=b_.median())
            if len(a_) >= 3 and len(b_) >= 3:
                row["p_mw"] = mannwhitneyu(a_, b_).pvalue
                P_ = np.column_stack([np.ones(len(d)), pcs.loc[d.index].to_numpy()])
                res = d.y.to_numpy() - P_ @ np.linalg.lstsq(P_, d.y.to_numpy(), rcond=None)[0]
                row["p_mw_pcs"] = mannwhitneyu(res[d.c.to_numpy()], res[~d.c.to_numpy()]).pvalue
            rows.append(row)
    Fu = pd.DataFrame(rows); Fu.to_csv(f"{OUT}/function_origin.csv", index=False)
    tt = Fu[Fu.p_mw.notna()]
    print(f"\n== carriers vs other called founders: {len(tt)} tests with >= 3 carriers, uncorrected, one per carrier set; PC adjustment acts on the phenotype only\n", tt.sort_values("p_mw").head(25).to_string(index=False))
    print("\n== the two ANY groups\n", tt[tt.label.str.startswith("ANY")].to_string(index=False))


def lfmm_axis(ax):
    """The 0.30-floor SV event scan with every focal unit below MAF 0.05 appended. Same delta p and env as run_gea_cr30.sbatch."""
    EV = f"{R}/event_gea_cr30_arch3v2"; CM = f"{R}/class_matrices_cr30_arch3v2"
    T = pd.read_csv(f"{EV}/sv_gen9_units.csv", usecols=["unit"])
    fu = focal_units()
    add = fu[~np.isin(fu, T.unit)]
    dp = np.load(f"{EV}/sv_gen9_dp.npy")
    af = np.load(f"{lib.POOL_MATRICES}/pool_gen9_nonsnp_af.npy")
    p0 = np.load(f"{lib.AF_STORE}/p0_nonsnp.npy")
    up0 = np.minimum(M_all[add] @ p0.astype(float), 1)
    extra = np.minimum(af @ M_all[add].T.toarray(), 1) - up0[None, :]
    pools = pd.read_csv(f"{CM}/gen9.pools.csv")
    assert dp.shape[0] == len(pools) == extra.shape[0] and not pools.site.astype(int).isin(lib.EXCLUDED_SITES).any()
    Y = np.hstack([dp, extra]).astype(np.float64)
    W = f"{OUT}/lfmm_work_{ax}"; os.makedirs(W, exist_ok=True)
    stem = f"{W}/lfmm_fl"
    Y.tofile(f"{stem}_Y.f64"); open(f"{stem}_dims.txt", "w").write(f"{Y.shape[0]} {Y.shape[1]}\n")
    x = pools[ax].to_numpy(float); pd.DataFrame({ax: (x - x.mean()) / x.std(ddof=0)}).to_csv(f"{stem}_env.csv", index=False)
    Rs = "/global/home/users/tbellg/miniforge3/envs/lfmm_env/bin/Rscript"
    subprocess.run([Rs, f"{lib.GEA}/r2_gea_nonsnp/phase1_replication/multiaxis/run_lfmm_nogif.R", stem, "16", f"{W}/raw.csv", "-"], check=True)
    r = pd.read_csv(f"{W}/raw.csv")
    assert len(r) == Y.shape[1]
    ids = np.concatenate([T.unit.to_numpy(), add])
    o = pd.DataFrame(dict(unit=ids, added=np.r_[np.zeros(len(T), bool), np.ones(len(add), bool)], pval=r.pval, B=r.B, z=r.z))
    o[np.isin(o.unit, fu)].assign(axis=ax, rows=len(o)).to_csv(f"{OUT}/lfmm_focal_{ax}.csv", index=False)
    subprocess.run(["rm", "-rf", W], check=True)
    print(ax, "rows", len(o), "added", len(add), flush=True)


def lfmm_report():
    D = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(f"{OUT}/lfmm_focal_*.csv"))], ignore_index=True)
    assert D.axis.nunique() == len(AXES)
    FO = pd.read_csv(f"{OUT}/focal.csv")
    D = D.merge(FO[["unit", "label", "dlen", "cset", "region", "te", "n_carriers", "n_called", "p0"]], on="unit")
    D = D[D.dlen.abs() > SV_BP]                                   # the indel is judged in its own class below
    D["nlp"] = -np.log10(D.pval); D["thr_nlp"] = -np.log10(.05 / D.rows); D["sig"] = D.nlp > D.thr_nlp
    D.to_csv(f"{OUT}/lfmm_focal_all.csv", index=False)
    b = D.sort_values("pval").groupby("unit", as_index=False).first().sort_values("pval")
    pd.set_option("display.width", 240); pd.set_option("display.max_rows", 200); pd.set_option("display.float_format", lambda v: f"{v:.3g}")
    print(f"tests {len(D)}; alleles {D.unit.nunique()}; significant tests {D.sig.sum()}; threshold -log10 p {D.thr_nlp.iloc[0]:.2f}")
    print(b[["label", "cset", "region", "te", "added", "n_carriers", "n_called", "p0", "axis", "nlp", "thr_nlp", "sig", "z"]].to_string(index=False))
    print("\nlambda of the 13 or so added rare columns is not a calibration estimate; scan lambda per axis comes from the cr30 tables")
    own = []
    for ax in AXES:
        for cls, q in (("smallindel", f"pos == {EXTRA_UNIT[0]} and ref_len == 7 and alt_len == 1"), ("snp", f"pos == {SNP_POS}")):
            T = pd.read_csv(f"{R}/lfmm_cr30_arch3v2/lfmm_{cls}_gen9_{ax}.csv.gz", usecols=["chrom", "pos", "ref_len", "alt_len", "pval", "z"])
            x = T[T.chrom.astype(str) == "Chr5"].query(q)
            assert len(x) == 1
            r = x.iloc[0]
            own.append(dict(cls=cls, axis=ax, pos=int(r.pos), nlp=-np.log10(r.pval), thr_nlp=-np.log10(.05 / len(T)), z=r.z, lam_scan=lib.lamgc(T.pval.to_numpy())))
    O = pd.DataFrame(own); O["sig"] = O.nlp > O.thr_nlp
    O.to_csv(f"{OUT}/lfmm_own_class.csv", index=False)
    print("\nthe indel and SNP in their own class's 0.30 scan, axes passing or top 4\n", O.sort_values("nlp", ascending=False).groupby("cls").head(4).to_string(index=False))


if __name__ == "__main__":
    c = sys.argv[1]
    if c == "lfmm_axis":
        lfmm_axis(sys.argv[2])
    else:
        {"tests": tests, "lfmm_report": lfmm_report}[c]()
