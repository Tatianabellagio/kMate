#!/usr/bin/env python
"""Are SVs under stronger selection than SNPs? Split-half selection coefficients for every GEA variant.

The question (defense chapter 3, positive selection). Comparing the selection coefficients of "the top X SNPs" and "the
top X SVs" is biased three ways: SV frequencies are noisier, so a top SV needs a larger ESTIMATED s to reach the same p
(favours SVs); the best of 1.9M SNPs beats the best of 24k SVs by extreme-value chance (favours SNPs); and top SNPs are
a few loci counted many times. Here the replicate plots of every garden are split at random into two halves: what is
SELECTED is decided on one half and what is MEASURED comes from the other, whose noise and drift are independent.

Selection coefficient, linear scale: per variant, garden and half, s = (p_f - p0) / (p0 q0 g) per generation (the
weak-selection approximation dp = s p q per generation), with p0 the seed-mix frequency (af_store p0) and p_f, g the
flower-weighted mean frequency and generation of the half's plots in the GEA's last-generation set (lib.POOL_MATRICES
pool_gen9_*, 346 pools / 30 gardens, site 33 excluded). Linear, NOT logit: the logit of a noisy mean frequency is biased
low (Jensen), most at low MAF, and that bias is shared by both halves, so it would survive the split and, as it follows
flower counts and climate across gardens, fake replicated climate slopes (audit 2026-11-12: class-mean logit offset
-0.07 per generation). The linear p_f noise is mean-zero, so it cancels between halves. A small shared per-garden offset
remains in rare variants (p0 MAF < 0.1: ~+0.06 /gen, tracking pc1, equal in all three classes; ~0 at p0 MAF >= 0.1). Variants with
p0 outside [P0_MIN, 1 - P0_MIN] are left out (the denominator explodes), every class alike. Variants = the GEA's tested
set: SNP records (a random SNP_SUBSAMPLE of them, for run time), short-indel records, SV events (frequency and p0 = sum of the member records, the GEA's rule), via
the class-matrix records.csv `col` and the event units (never a coordinate join). Only products of the two halves and
slopes aligned to the selecting half are used, so which allele is counted does not matter. Climate = the garden PCs of
lib.garden_climate (30 gardens), standardized; close to, not identical with, the GEA's pool-level PCs.

A. Typical selection strength, every variant (no selection on p). Per variant: msq = mean over gardens of
   s_A * s_B (noise and drift are independent between halves, so its expectation is the true mean square of s across
   gardens); var_g = the same after centring each half's s across gardens (selection that differs between gardens);
   per climate axis b_A * b_B (b = slope of s on the standardized axis; expectation = true squared climate slope).
   Class value = mean over variants, reported as RMS = sqrt(mean), for 'raw', 'maf_matched' (SNPs / indels reweighted
   to the SV MAF bins) and 'common' (MAF >= 0.2 only), MAF = seed-mix min(p0, 1 - p0), not the pool MAF (which is
   computed from the same plots as the outcome); 95% CI by bootstrap over 100-kb windows, one shared
   window draw for all classes so the SV / SNP ratio CI keeps their covariance. Averaged over NSPLIT random splits.
B. The most climate-associated loci. Per axis, split and direction (select on A, measure on B, and the reverse): the
   t statistic of b on the selecting half ranks each class; its top TOP_Q (1%) is thinned greedily to one variant per
   MIN_SEP; on the other half the aligned slope b_est * sign(b_sel) is the replicated climate effect. Class value =
   mean aligned slope (raw and MAF-reweighted); 95% CI by bootstrap over 100-kb windows (pooled over splits and
   directions, so a locus picked repeatedly is one cluster). Taking the same quantile of every class
   removes the more-draws advantage of SNPs.

Outputs (lib.CONV_RESULTS/sv_vs_snp_positive/selcoef/): A_variants_<cls>.npz (per-variant products), A_summary.csv,
B_loci.csv.gz, B_summary.csv.
Panel: KMATE_PANEL (lib). env: kmate. Batch: _submit_selcoef_sv_vs_snp.sh (one job).
"""
import os, sys, bisect
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))
import lib                                                       # noqa: E402

OUT = f"{lib.CONV_RESULTS}/sv_vs_snp_positive/selcoef"
PM, AS, TILE, CM = lib.POOL_MATRICES, lib.AF_STORE, lib.GEA_TILE, lib.GEA_CLASS_MATRICES
AXES = ["pc1", "pc2", "pc3"]
CLASSES = ["snp", "indel", "sv"]
P0_MIN, NSPLIT, CHUNK = 0.02, 4, 100_000
SNP_SUBSAMPLE = 500_000                                          # random SNP records (seeded); all indels / SVs
TOP_Q, MIN_SEP = 0.01, 50_000
MAF_BINS = [0.05, 0.1, 0.2, 0.3, 0.5001]
WIN_BOOT, NBOOT, SEED = 100_000, 1000, 20261112


def variants():
    """Per class: table (chrom, pos, maf) and the af_store rows of each variant (list of arrays for SV events)."""
    out = {}
    r = pd.read_csv(f"{CM}/snp_gen9.records.csv", usecols=["chrom", "pos", "maf", "col"])
    s = pd.read_csv(f"{TILE}/lfmm_snp_gen9_pc1.csv", usecols=["chrom", "pos", "MAF"])
    assert len(r) == len(s) and (r.pos.to_numpy() == s.pos.to_numpy()).all() and np.allclose(r.maf, s.MAF)
    keep = np.sort(np.random.default_rng(SEED + 1).choice(len(r), SNP_SUBSAMPLE, replace=False))
    r = r.iloc[keep]
    out["snp"] = (r[["chrom", "pos", "maf"]].reset_index(drop=True), "snp", r.col.to_numpy()[:, None], None)
    r = pd.read_csv(f"{CM}/smallindel_gen9.records.csv", usecols=["chrom", "pos", "maf", "col"])
    s = pd.read_csv(f"{TILE}/lfmm_smallindel_gen9_pc1.csv", usecols=["chrom", "pos", "MAF", "unit"])
    assert len(r) == len(s) and (r.pos.to_numpy() == s.pos.to_numpy()).all() and np.allclose(r.maf, s.MAF)
    out["indel"] = (r[["chrom", "pos", "maf"]].reset_index(drop=True), "nonsnp", r.col.to_numpy()[:, None], None)
    s = pd.read_csv(f"{TILE}/lfmm_sv_gen9_pc1.csv", usecols=["chrom", "pos", "MAF", "unit"])
    E = dict(np.load(f"{lib.SV_ADAPTIVE}/nonsnp_event_units.npz"))        # dict: an NpzFile re-reads per access
    idx = dict(np.load(f"{AS}/index_nonsnp.npz", allow_pickle=True))
    mem = [E["indices"][E["indptr"][u]:E["indptr"][u + 1]].astype(np.int64) for u in s.unit.to_numpy()]
    assert all(len(m) for m in mem), "an SV unit with no member record"
    assert all((idx["chrom"][m] == c).all() for m, c in zip(mem, s.chrom.to_numpy())), "SV member on another chromosome"
    s = s.rename(columns={"MAF": "maf"})
    out["sv"] = (s[["chrom", "pos", "maf"]].reset_index(drop=True), "nonsnp", None, mem)
    return out


def halves(meta, rng):
    """Random half (0/1) of every plot, within each garden."""
    h = np.zeros(len(meta), int)
    for _, g in meta.groupby("site"):
        i = rng.permutation(g.index.to_numpy())
        h[i[len(i) // 2:]] = 1
    return h


def sigma_halves(P, p0, meta, splits):
    """s[split, half, garden, variant] (linear scale) from pools x variants P and p0 (variants)."""
    sites = np.sort(meta.site.unique())
    w = meta.total_flowers.to_numpy(float); g = meta.generation.to_numpy(float); st = meta.site.to_numpy()
    pq0 = np.clip(p0 * (1 - p0), P0_MIN * (1 - P0_MIN), None)
    S = np.empty((len(splits), 2, len(sites), P.shape[1]), np.float32)
    for k, h in enumerate(splits):
        for hh in (0, 1):
            for j, site in enumerate(sites):
                m = (st == site) & (h == hh)
                ww = w[m] / w[m].sum()
                pf = ww @ P[m]; gg = ww @ g[m]
                S[k, hh, j] = (pf - p0) / (pq0 * gg)
    return S


def slopes(S, x):
    """OLS slope of s on x across gardens, its t statistic. S[..., garden, variant], x standardized (garden)."""
    xc = (x - x.mean())[:, None]
    b = np.einsum("...gv,g->...v", S - S.mean(-2, keepdims=True), xc[:, 0]) / (xc ** 2).sum()
    res = S - S.mean(-2, keepdims=True) - b[..., None, :] * xc
    n = len(x)
    se = np.sqrt((res ** 2).sum(-2) / (n - 2) / (xc ** 2).sum())
    with np.errstate(divide="ignore", invalid="ignore"):
        t = b / se
    return b, t


def maf_weights(maf, ref_maf):
    """Weights that give `maf` the MAF-bin distribution of `ref_maf`."""
    bi, br = np.digitize(maf, MAF_BINS), np.digitize(ref_maf, MAF_BINS)
    f_ref = np.bincount(br, minlength=len(MAF_BINS) + 1) / len(br)
    f_own = np.bincount(bi, minlength=len(MAF_BINS) + 1) / len(bi)
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.where(f_own > 0, f_ref / f_own, 0.0)
    return r[bi]


def main():
    os.makedirs(OUT, exist_ok=True)
    rng = np.random.default_rng(SEED)
    meta = pd.read_csv(f"{PM}/pool_gen9_snp.meta.csv")
    assert (pd.read_csv(f"{PM}/pool_gen9_nonsnp.meta.csv").pool.to_numpy() == meta.pool.to_numpy()).all()
    assert not meta.site.isin(lib.EXCLUDED_SITES).any() and meta.site.nunique() == 30
    assert (meta.groupby("site").size() >= 4).all(), "a garden with < 4 plots cannot be split"
    sites = np.sort(meta.site.unique())
    clim = lib.garden_climate().loc[sites]
    X = {a: ((clim[a] - clim[a].mean()) / clim[a].std(ddof=0)).to_numpy() for a in AXES}
    splits = [halves(meta, rng) for _ in range(NSPLIT)]
    V = variants()
    M = {k: np.load(f"{PM}/pool_gen9_{k}_af.npy") for k in ("snp", "nonsnp")}   # in RAM: scattered column reads
    print("pool matrices loaded", {k: v.shape for k, v in M.items()}, flush=True)       # from GPFS mmap are too slow
    P0 = {k: np.load(f"{AS}/p0_{k}.npy", mmap_mode="r") for k in ("snp", "nonsnp")}
    A_rows, B_loci = [], []
    per = {}
    for cls in CLASSES:
        tab, kind, cols, mem = V[cls]
        n = len(tab)
        msq = np.zeros(n); varg = np.zeros(n); prod = {a: np.zeros(n) for a in AXES}; p0all = np.zeros(n)
        bsel = {a: np.zeros((NSPLIT, 2, n), np.float32) for a in AXES}
        tsel = {a: np.zeros((NSPLIT, 2, n), np.float32) for a in AXES}
        for a0 in range(0, n, CHUNK):
            a1 = min(n, a0 + CHUNK)
            if mem is None:
                c = cols[a0:a1, 0]
                P = np.asarray(M[kind][:, c], dtype=np.float64); p0 = np.asarray(P0[kind][c], dtype=np.float64)
            else:
                P = np.stack([np.asarray(M[kind][:, m], dtype=np.float64).sum(1) for m in mem[a0:a1]], 1)
                p0 = np.array([float(np.asarray(P0[kind][m]).sum()) for m in mem[a0:a1]])
            assert np.isfinite(P).all() and np.isfinite(p0).all(), f"{cls}: non-finite frequency"
            P, p0 = np.clip(P, 0, 1), np.clip(p0, 0, 1)
            p0all[a0:a1] = p0
            S = sigma_halves(P, p0, meta, splits)                    # split, half, garden, variant
            msq[a0:a1] = (S[:, 0] * S[:, 1]).mean((0, 1))
            Sc = S - S.mean(2, keepdims=True)
            varg[a0:a1] = (Sc[:, 0] * Sc[:, 1]).mean((0, 1))
            for a in AXES:
                b, t = slopes(S, X[a])                              # split, half, variant
                prod[a][a0:a1] = (b[:, 0] * b[:, 1]).mean(0)
                bsel[a][:, :, a0:a1], tsel[a][:, :, a0:a1] = b, t
            print(f"  {cls}: {a1}/{n}", flush=True)
        ok = (p0all >= P0_MIN) & (p0all <= 1 - P0_MIN)
        print(f"{cls}: {n} variants, {int((~ok).sum())} left out (p0 outside [{P0_MIN}, {1 - P0_MIN}])", flush=True)
        np.savez(f"{OUT}/A_variants_{cls}.npz", msq=msq, var_g=varg, **{f"prod_{a}": prod[a] for a in AXES}, ok=ok, p0=p0all,
                 chrom=tab.chrom.to_numpy().astype(str), pos=tab.pos.to_numpy(), maf=tab.maf.to_numpy())
        tab = tab.assign(maf_pool=tab.maf, maf=np.minimum(p0all, 1 - p0all))   # matching uses the seed-mix MAF
        per[cls] = dict(tab=tab, msq=msq, var_g=varg, prod=prod, ok=ok)
        chs, pss = tab.chrom.to_numpy(), tab.pos.to_numpy()
        # B: per axis, split and direction, top TOP_Q of the class by |t| on the selecting half, thinned, measured on
        # the other half
        for a in AXES:
            for k in range(NSPLIT):
                for sel in (0, 1):
                    est = 1 - sel
                    t = np.abs(tsel[a][k, sel]); t[~np.isfinite(t) | ~ok] = -1
                    ntop = max(1, int(round(TOP_Q * ok.sum())))
                    cand = np.argsort(-t, kind="stable")[:ntop]
                    picked = []; taken = {}
                    for i in cand:                                  # greedy, one per MIN_SEP within the class
                        L_ = taken.setdefault(chs[i], []); p = int(pss[i]); j = bisect.bisect_left(L_, p)
                        if (j == 0 or p - L_[j - 1] >= MIN_SEP) and (j == len(L_) or L_[j] - p >= MIN_SEP):
                            picked.append(i); L_.insert(j, p)
                    picked = np.array(picked)
                    al = bsel[a][k, est, picked] * np.sign(bsel[a][k, sel, picked])
                    B_loci.append(pd.DataFrame(dict(cls=cls, axis=a, split=k, sel_half=sel, row=picked,
                                                    chrom=tab.chrom.to_numpy()[picked], pos=tab.pos.to_numpy()[picked],
                                                    maf=tab.maf.to_numpy()[picked],
                                                    maf_pool=tab.maf_pool.to_numpy()[picked], t_sel=tsel[a][k, sel, picked],
                                                    b_sel=bsel[a][k, sel, picked], aligned_b_est=al)))
        print(f"{cls}: done", flush=True)

    # ---- A summary: one window set shared by all classes, so the ratio CI keeps the classes' covariance
    sv_maf = per["sv"]["tab"].maf.to_numpy()[per["sv"]["ok"]]
    keys = {cls: (per[cls]["tab"].chrom + ":" + (per[cls]["tab"].pos // WIN_BOOT).astype(str)).to_numpy() for cls in CLASSES}
    allw = pd.Index(np.unique(np.concatenate(list(keys.values()))))
    nW = len(allw)
    Bw = rng.integers(0, nW, size=(NBOOT, nW))
    cnt = np.stack([np.bincount(Bw[b], minlength=nW) for b in range(NBOOT)]).astype(float)   # boot x window multiplicity
    stats = {"msq": lambda d: d["msq"], "var_g": lambda d: d["var_g"],
             **{f"slope2_{a}": (lambda d, a=a: d["prod"][a]) for a in AXES}}
    WTS = ("raw", "maf_matched", "common")
    boot, est = {}, {}
    for cls in CLASSES:
        d = per[cls]; win = allw.get_indexer(keys[cls]); maf = d["tab"].maf.to_numpy()
        assert (win >= 0).all()
        for wt in WTS:
            w = d["ok"].astype(float)
            if wt == "maf_matched" and cls != "sv":
                ok = d["ok"]; mw = np.zeros(len(w)); mw[ok] = maf_weights(maf[ok], sv_maf)
                w = w * mw
            if wt == "common":
                w = w * (maf >= 0.2)
            nw = np.bincount(win, weights=w, minlength=nW)
            assert w.sum() > 0 and ((cnt @ nw) > 0).all(), f"{cls} {wt}: empty weight"
            for st, f in stats.items():
                y = np.nan_to_num(f(d))
                sw = np.bincount(win, weights=w * y, minlength=nW)
                est[(st, cls, wt)] = sw.sum() / nw.sum()
                boot[(st, cls, wt)] = (cnt @ sw) / (cnt @ nw)
                bs = boot[(st, cls, wt)]
                A_rows.append(dict(stat=st, cls=cls, weighting=wt, n=int((w > 0).sum()), mean_product=est[(st, cls, wt)],
                                   rms=np.sqrt(max(est[(st, cls, wt)], 0)), rms_lo=np.sqrt(max(np.quantile(bs, 0.025), 0)),
                                   rms_hi=np.sqrt(max(np.quantile(bs, 0.975), 0))))
    for st in stats:                                                # SV / SNP and SV / indel ratios of RMS
        for wt in WTS:
            for ref in ("snp", "indel"):
                if not (boot[(st, ref, wt)] > 0).all():
                    print(f"  WARNING {st} {wt}: {ref} bootstrap mean <= 0 in some draws; ratio CI unreliable", flush=True)
                r = np.sqrt(np.clip(boot[(st, "sv", wt)], 0, None) / np.clip(boot[(st, ref, wt)], 1e-30, None))
                e = np.sqrt(max(est[(st, "sv", wt)], 0) / max(est[(st, ref, wt)], 1e-30))
                A_rows.append(dict(stat=st, cls=f"sv/{ref}", weighting=wt, rms=e,
                                   rms_lo=np.quantile(r, 0.025), rms_hi=np.quantile(r, 0.975)))
    A = pd.DataFrame(A_rows)
    A.to_csv(f"{OUT}/A_summary.csv", index=False)

    # ---- B summary
    L = pd.concat(B_loci, ignore_index=True)
    L.to_csv(f"{OUT}/B_loci.csv.gz", index=False)
    rows = []
    for a in AXES:
        sel_sv = L[(L.cls == "sv") & (L.axis == a)]
        for cls in CLASSES:
            g = L[(L.cls == cls) & (L.axis == a)]
            for wt in ("raw", "maf_matched", "common"):
                if wt == "common":
                    w = (g.maf.to_numpy() >= 0.2).astype(float)
                else:
                    w = np.ones(len(g)) if (wt == "raw" or cls == "sv") else maf_weights(g.maf.to_numpy(), sel_sv.maf.to_numpy())
                y = g.aligned_b_est.to_numpy()
                # bootstrap over 100-kb windows: a locus picked in several splits / directions stays one cluster
                win = (g.chrom + ":" + (g.pos // WIN_BOOT).astype(str)).astype("category").cat.codes.to_numpy()
                nw = np.bincount(win, weights=w); sw = np.bincount(win, weights=w * y)
                Bi = rng.integers(0, len(nw), size=(NBOOT, len(nw)))
                bs = sw[Bi].sum(1) / nw[Bi].sum(1)
                rows.append(dict(axis=a, cls=cls, weighting=wt, n_loci_per_run=float((w > 0).sum()) / (NSPLIT * 2),
                                 mean_aligned_slope=float((w * y).sum() / w.sum()),
                                 lo=np.quantile(bs, 0.025), hi=np.quantile(bs, 0.975),
                                 replicated_share=float((w * (y > 0)).sum() / w.sum()),
                                 mean_abs_t_sel=float(np.abs(g.t_sel).mean())))
    Bs = pd.DataFrame(rows)
    Bs.to_csv(f"{OUT}/B_summary.csv", index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_rows", 200)
    print(A.round(5).to_string(index=False)); print(Bs.round(5).to_string(index=False))


if __name__ == "__main__":
    main()
