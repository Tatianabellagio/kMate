#!/usr/bin/env python
"""The independent check in the advisor's figures: do kMate's FLC-region frequencies follow the hapFIRE frequency of carrier founders?

hapFIRE (phase 1) uses aligned reads and GrENE-net SNPs, none of kMate's FLC records. Its ecotype frequencies are genome-wide per sample,
not FLC-specific, so this checks founder composition, not recombination at the locus. Per pool and generation, for each allele:
  carrier_sum    hapFIRE frequency summed over panel carriers (the advisor's x axis). Assumes uncalled founders carry nothing
  within_called  carriers / called, the same denominator as kMate's frequency, per timepoint, then flower-averaged
A slope of kMate on within_called near 1 means the denominator explains the slope against carrier_sum. A slope still above 1 points to
something else, such as kMate's founder estimates differing from hapFIRE's. Unknown carriers among uncalled founders cannot be seen by
either: kMate's within-called frequency does not depend on them. Founder sets are the panel's 231. Sites as in lib.pool_table. env: kmate."""
import os, sys
import numpy as np, pandas as pd
from scipy.stats import kendalltau

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import flc_advisor_tests as A                                     # noqa: E402

lib = A.lib
HF = "/global/scratch/projects/fc_moilab/projects/grenenet-phase1/frequency/hapFIRE_frequencies/samples/ecotype_frequency"
OUT = A.OUT
FO = pd.read_csv(f"{OUT}/focal.csv")
fu = A.focal_units()
assert np.array_equal(FO.unit[FO.unit >= 0].to_numpy(), fu)
FF, Ms = {}, {}
for g in (1, 2, 3):
    FF[g], Ms[g] = A.unit_freq(fu, g)
sets, founders = A.carrier_sets(fu)
pools = pd.concat([Ms[g].assign(generation=g, row=np.arange(len(Ms[g]))) for g in (1, 2, 3)], ignore_index=True)
X = np.vstack([FF[g] for g in (1, 2, 3)])
pt = lib.pool_table(); pt = pt[pt.pool.isin(pools.pool)]

H, W, miss = {}, {}, 0
fidx = pd.Index(founders)
hf_rows = []
for pool, x in pt.groupby("pool"):
    for _, s in x.iterrows():
        f = f"{HF}/{s.sampleid}_ecotype_frequency.txt"
        if not os.path.exists(f):
            miss += 1
            continue
        t = pd.read_csv(f, sep="\t", header=None, names=["eco", "f"], dtype={"eco": str}).set_index("eco").f
        H.setdefault(pool, []).append(t.reindex(fidx).to_numpy(float)); W.setdefault(pool, []).append(float(s.flowerscollected))
        hf_rows.append(dict(pool=pool, sum_all=t.sum(), panel_share=t.reindex(fidx).sum(), n_missing=int(t.reindex(fidx).isna().sum())))
print(f"samples without a hapFIRE file {miss} of {len(pt)}; pools with hapFIRE {len(H)} of {pools.pool.nunique()}")
print(pd.DataFrame(hf_rows)[["sum_all", "panel_share", "n_missing"]].describe().round(4).to_string(), flush=True)
H = {p: np.nan_to_num(np.array(v)) for p, v in H.items()}; W = {p: np.array(v) for p, v in W.items()}
has = pools.pool.isin(H).to_numpy()

rows, tau_rows = [], []
pd.set_option("display.width", 220); pd.set_option("display.max_rows", 200); pd.set_option("display.float_format", lambda v: f"{v:.3g}")
site_axis = Ms[3].groupby("site")[A.AXES3].first()
for i, u in enumerate(fu):
    l = FO.label[i]
    c, k = sets[int(u)]
    cs = np.full(len(pools), np.nan); wc = np.full(len(pools), np.nan); km = np.full(len(pools), np.nan)
    for j, p in enumerate(pools.pool):
        if p in H:
            ca, ka = H[p] @ c, H[p] @ k
            cs[j] = np.average(ca, weights=W[p]); km[j] = np.average(ka, weights=W[p])
            wc[j] = np.average(np.divide(ca, ka, out=np.zeros_like(ca), where=ka > 0), weights=W[p])
    f = X[:, i]; m = has & np.isfinite(cs) & np.isfinite(wc)
    def fit(a, b):
        return (np.polyfit(a, b, 1)[0], np.corrcoef(a, b)[0, 1]) if a.std() > 0 and b.std() > 0 else (np.nan, np.nan)
    s1, r1 = fit(cs[m], f[m]); s2, r2 = fit(wc[m], f[m])
    rows.append(dict(label=l, carriers=int(c.sum()), called=int(k.sum()), pools=int(m.sum()), mean_kmate=f[m].mean(), mean_carrier_sum=cs[m].mean(), mean_within_called=wc[m].mean(), median_called_mass_hf=np.median(km[m]),
                     slope_vs_carrier_sum=s1, r_vs_carrier_sum=r1, slope_vs_within_called=s2, r_vs_within_called=r2))
    # year 3 - year 1 per plot, kMate against hapFIRE
    d = pools.assign(k=f, h=wc, cs=cs)[["site", "plot", "generation", "k", "h", "cs"]]
    a, b = d[d.generation == 1].set_index(["site", "plot"]), d[d.generation == 3].set_index(["site", "plot"])
    j = a.index.intersection(b.index)
    dk, dh, dc = b.k[j] - a.k[j], b.h[j] - a.h[j], b.cs[j] - a.cs[j]
    ok = dh.notna()
    r_d = np.corrcoef(dk[ok], dh[ok])[0, 1] if dk[ok].std() > 0 and dh[ok].std() > 0 else np.nan
    sd = pd.DataFrame(dict(k=dk[ok], h=dh[ok], c=dc[ok])).groupby(level="site").mean()
    row = dict(label=l, plots=int(ok.sum()), sites=len(sd), r_d31=r_d, sign_agree=(np.sign(dk[ok]) == np.sign(dh[ok])).mean())
    for ax in A.AXES3:
        x = site_axis[ax].reindex(sd.index)
        for nm, col in (("kmate", "k"), ("hf_within", "h"), ("hf_carrier", "c")):
            t = kendalltau(sd[col], x)
            row[f"tau_{nm}_{ax}"] = t.statistic; row[f"p_{nm}_{ax}"] = t.pvalue
    tau_rows.append(row)
R = pd.DataFrame(rows); R.to_csv(f"{OUT}/hapfire_compare.csv", index=False)
T = pd.DataFrame(tau_rows); T.to_csv(f"{OUT}/hapfire_climate.csv", index=False)
print("\n== kMate frequency against hapFIRE, per pool, years 1-3\n", R.drop(columns=["pools"]).to_string(index=False))
print("\n== year 3 - year 1: does hapFIRE agree?\n", T[["label", "plots", "sites", "r_d31", "sign_agree"] + [f"{p}_{n}_{a}" for a in A.AXES3 for n in ("kmate", "hf_within") for p in ("tau", "p")]].to_string(index=False))
