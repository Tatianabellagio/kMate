#!/usr/bin/env python
"""The production GEA with the FLC bubble's records genotyped in the 153 short-read founders (split-graph PanGenie calls).

Production skips the FLC bubble (Chr5:3,163,568-3,210,278): PanGenie gives no short-read founder a call there, every record is
called in 76-77 of 231 founders and the 116-founder floor removes all 2,313. flc_short_read.py genotyped the 153 short-read
founders on the split bubble graph (results/flc_short_read/genotypes.npz: D_split, founders x atoms, 0 / 2 / -1 missing, hets
missing, GQ >= 20; cols = panel row of each atom). This script adds those calls to the panel's long-read genotypes at the
bubble's rows only, recomputes the kMate frequencies there, and appends the rows that pass the production filters to the
production GEA input. Nothing else changes: no panel file, no production input or output is written.

inputs   for every sample of the 346 gen9 pools and the 8 SEEDMIX reps, AF = (h @ pa) / (h @ called) at the 2,313 bubble rows
         (kMate's projection, src/kmate/per_sample_per_chrom.py, --unit chrom, so h is the sample's Chr5 h), with production
         (`old`) and with the short-read calls added (`new`) genotypes. Rounded as production stores them (TSV 5 decimals, store
         4), flower-weighted per pool as common/build_pool_matrix.py, p0 = mean of the 8 SEEDMIX reps as common/build_p0.py.
         CHECK: `old` must reproduce the production pool matrices and p0 at these rows.
         Classes as production: snp and smallindel per record (build_class_matrices.py), sv per Truvari event
         (build_event_matrix.py: frequency = sum of members capped at 1, called = union of members). Filters: MAF >= 0.05
         over the 346 pools and called >= 116 founders, with the new genotypes.
         Founder-set control: every passing row again with the same pa / called but the sample's h of Chr1, Chr2, Chr3 or
         Chr4 (unlinked to FLC). Same carriers, no FLC haplotype information: a control that matches the real row says the
         signal is in which founders carry the allele, not at the locus. Controls are appended to Y but do not count in the
         Bonferroni number.
         -> results/flc_split_gea/added_{cls}.csv (one row per added column: real and control) and added_{cls}_dp.npy
            (pools x added columns, float64, delta p)
lfmm CLS AXIS   production Y of the class (snp, smallindel: class_matrices_cr50 AF - p0; sv: event_gea/cr50 delta p) with the
         added columns appended, z-scored axis, multiaxis/run_lfmm_nogif.R K = 16, raw p. Writes the added rows' p, B, z and
         a comparison of the production rows' p against the production run (the appended columns must not move them).
         -> results/flc_split_gea/lfmm/lfmm_{cls}_{axis}.csv, prod_shift_{cls}_{axis}.csv
report   one table: every added real row x axis, -log10 p against 0.05 / (production rows + added real rows), and its controls.
env: kmate (python), lfmm_env (R). Compute node. Usage: python flc_split_gea.py inputs | lfmm snp bio6 | report
"""
import os, subprocess, sys
import numpy as np, pandas as pd, scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
GEA = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, GEA)
import lib                                                       # noqa: E402

assert lib.PANEL == "arch3v2"
OUT = f"{HERE}/results/flc_split_gea"
GENO = f"{HERE}/results/flc_short_read/genotypes.npz"
CMDIR = lib.GEA_CLASS_MATRICES                                   # production record-arm inputs (snp, smallindel)
EVDIR = lib.EVENT_GEA                                            # production event-arm inputs (sv)
LFMM_REC = f"{GEA}/r2_gea_nonsnp/phase1_replication/results/multiaxis/lfmm_cr50{lib.VSUF}"   # production p, record arm
RSCRIPT = "/global/home/users/tbellg/miniforge3/envs/lfmm_env/bin/Rscript"
RUN_LFMM = f"{GEA}/r2_gea_nonsnp/phase1_replication/multiaxis/run_lfmm_nogif.R"
MAF_MIN, SV_BP, N_FOUNDERS, K = 0.05, 50, 231, 16
FLOOR = int(np.ceil(0.5 * N_FOUNDERS))                           # 116, as production
CTRL = ("Chr1", "Chr2", "Chr3", "Chr4")
AXES = [f"bio{i}" for i in range(1, 20)] + ["pc1", "pc2", "pc3"]
CLASSES = ("snp", "smallindel", "sv")


def h_of(sample, chrom, base=lib.OUT):
    z = np.load(f"{base}/{sample}_{chrom}.h_per_chrom.npz")
    return z["founders"].astype(str), z[chrom].astype(np.float64)


def project(h, pa, ca):
    """kMate's AF at these rows, rounded as production stores it: TSV 5 decimals, then the af_store's 4 (u16 / 10000)."""
    af = (h @ pa) / np.maximum(h @ ca, 1e-12)
    return np.round(np.clip(np.round(af, 5), 0, 1) * 10000) / 10000, np.round(af, 5)


def genotype_matrices():
    """Production pa / called at the bubble's panel rows (231 x 2,313), and the same with the short-read calls added."""
    G = np.load(GENO)
    inp = G["cols"] >= 0
    cols = G["cols"][inp]; D = G["D_split"][:, inp]; short = G["short"].astype(str)
    order = np.argsort(cols); cols = cols[order]; D = D[:, order]
    base = lib.var_pa_prefix("Chr5")
    m = np.load(f"{base}.meta.npz", allow_pickle=True)
    fo = m["founders"].astype(str)
    pa = np.asarray(sp.load_npz(f"{base}.var_pa.npz").tocsc()[:, cols].todense(), np.float64)
    ca = np.asarray(sp.load_npz(f"{base}.var_called.npz").tocsc()[:, cols].todense(), np.float64)
    si = np.array([np.where(fo == s)[0][0] for s in short])
    assert len(set(si)) == 153 and not ca[si].any(), "a short-read founder is already called at the bubble in production"
    pa_n, ca_n = pa.copy(), ca.copy()
    ca_n[si] = (D >= 0); pa_n[si] = (D == 2)
    return m, fo, cols, pa, ca, pa_n, ca_n


def store_rows(m, cols):
    """af_store row of each panel row (snp / nonsnp stores keep the panel order within a chromosome); positional, asserted."""
    rl, al = m["ref_len"].astype(int), m["alt_len"].astype(int)
    snp = (rl == 1) & (al == 1)
    out = {}
    for kind, sel in (("snp", snp), ("nonsnp", ~snp)):
        prow = np.where(sel)[0]
        idx = np.load(f"{lib.AF_STORE}/index_{kind}.npz", allow_pickle=True)
        w = np.where(idx["chrom"].astype(str) == "Chr5")[0]
        assert len(w) == len(prow) and np.array_equal(idx["pos"][w].astype(int), m["pos"][prow].astype(int))
        c = cols[sel[cols]]
        out[kind] = (np.where(sel[cols])[0], w[0] + np.searchsorted(prow, c))
        assert np.array_equal(prow[out[kind][1] - w[0]], c)
    return out


def inputs():
    os.makedirs(OUT, exist_ok=True)
    m, fo, cols, pa, ca, pa_n, ca_n = genotype_matrices()
    nb = len(cols)
    pools = pd.read_csv(f"{CMDIR}/gen9.pools.csv")
    assert len(pools) == 346 and not pools.site.astype(int).isin(lib.EXCLUDED_SITES).any()
    pt = lib.pool_table()
    sets = {"old": (pa, ca), "new": (pa_n, ca_n)}
    sets.update({c: (pa_n, ca_n) for c in CTRL})                    # controls: new genotypes, h of an unlinked chromosome
    chrom_of = {"old": "Chr5", "new": "Chr5", **{c: c for c in CTRL}}
    pool_af = {k: np.zeros((len(pools), nb)) for k in sets}
    n_samp = 0
    for i, r in pools.iterrows():
        mem = pt[(pt.pool == r.pool) & (pt.generation == r.generation)]
        assert len(mem) == r.n_timepoints, (r.pool, len(mem), r.n_timepoints)
        acc = {k: np.zeros(nb) for k in sets}; wsum = {k: np.zeros(nb) for k in sets}
        for s, w in zip(mem.sampleid, mem.flowerscollected.astype(float)):
            hs = {}
            for c in set(chrom_of.values()):
                f, hs[c] = h_of(s, c)
                assert np.array_equal(f, fo)
            for k, (P, C) in sets.items():
                a = project(hs[chrom_of[k]], P, C)[0]
                ok = np.isfinite(a)
                acc[k][ok] += w * a[ok]; wsum[k][ok] += w
            n_samp += 1
        for k in sets:
            pool_af[k][i] = np.where(wsum[k] > 0, acc[k] / np.where(wsum[k] > 0, wsum[k], 1), np.nan)
    print(f"{len(pools)} pools, {n_samp} samples", flush=True)
    p0 = {k: np.zeros(nb) for k in sets}
    seeds = sorted(f[:-len("_Chr5.h_per_chrom.npz")] for f in os.listdir(lib.SEEDMIX) if f.startswith("SEEDMIX_S") and f.endswith("_Chr5.h_per_chrom.npz"))
    assert len(seeds) == 8, seeds
    for s in seeds:
        for k, (P, C) in sets.items():
            p0[k] += project(h_of(s, chrom_of[k], lib.SEEDMIX)[1], P, C)[1] / len(seeds)

    # CHECK: production genotypes reproduce the production pool matrices and p0 at these rows
    SR = store_rows(m, cols)
    for kind, (bi, rows) in SR.items():
        A = np.load(f"{lib.POOL_MATRICES}/pool_gen9_{kind}_af.npy", mmap_mode="r")
        pm = pd.read_csv(f"{lib.POOL_MATRICES}/pool_gen9_{kind}.meta.csv")
        assert pm.pool.astype(str).tolist() == pools.pool.astype(str).tolist()
        prod = np.asarray(A[:, rows.min():rows.max() + 1], np.float64)[:, rows - rows.min()]
        q0 = np.load(f"{lib.AF_STORE}/p0_{kind}.npy")[rows].astype(np.float64)
        dd = np.abs(prod - pool_af["old"][:, bi]); d0 = np.abs(q0 - p0["old"][bi]).max()
        print(f"CHECK {kind}: {len(rows)} rows, pool AF max |diff| {dd.max():.2e} ({(dd > 2e-6).sum()} of {dd.size:,} pool x row cells "
              f"> 2e-6), p0 max |diff| {d0:.2e}", flush=True)
        # exact except at rounding ties: the saved h reproduces kMate's AF to ~1e-8, which flips the TSV's 5th decimal at a tie
        # (0.987255007 -> TSV 0.98725) and so one 1e-4 store step in a few samples (21 sample x kind of 892 x 2); + float32 storage
        assert dd.max() < 1e-4 + 2e-7 and (dd > 2e-6).mean() < 0.01 and d0 < 2e-6, "production frequencies not reproduced"

    # classes, as production
    rl, al = m["ref_len"].astype(int)[cols], m["alt_len"].astype(int)[cols]
    dlen = np.abs(al - rl)
    is_snp = (rl == 1) & (al == 1)
    n_old, n_new = ca.sum(0).astype(int), ca_n.sum(0).astype(int)
    car_new = pa_n.sum(0).astype(int)
    U = np.load(f"{lib.SV_ADAPTIVE}/nonsnp_event_units.npz")
    ptr, ind = U["indptr"], U["indices"]
    bi_ns, rows_ns = SR["nonsnp"]
    at = pd.Series(bi_ns, index=rows_ns)
    unit_of = np.repeat(np.arange(len(ptr) - 1), np.diff(ptr))
    units = np.unique(unit_of[np.isin(ind, rows_ns)])
    units = units[np.abs(U["dlen"][units]) > SV_BP]
    groups = {"snp": [[j] for j in np.where(is_snp)[0]],
              "smallindel": [[j] for j in np.where(~is_snp & (dlen <= SV_BP))[0]],
              "sv": []}
    for u in units:
        mem = ind[ptr[u]:ptr[u + 1]]
        assert np.isin(mem, rows_ns).all(), f"event {u} has members outside the bubble"
        groups["sv"].append(at.loc[mem].to_numpy().tolist())
    for cls, gs in groups.items():
        recs, dps = [], []
        for gi, g in enumerate(gs):
            g = np.array(g)
            def freq(k):
                return np.minimum(pool_af[k][:, g].sum(1), 1.0), min(p0[k][g].sum(), 1.0)
            f, q = freq("new")
            pbar = f.mean(); maf = min(pbar, 1 - pbar)
            called = int((ca_n[:, g].sum(1) > 0).sum()); called_old = int((ca[:, g].sum(1) > 0).sum())
            j = g[np.argmax(car_new[g])]
            base = dict(cls=cls, row=int(cols[j]), unit=int(units[gi]) if cls == "sv" else -1, n_members=len(g), chrom="Chr5",
                        pos=int(m["pos"][cols[j]]), ref_len=int(rl[j]), alt_len=int(al[j]), dlen=int(al[j] - rl[j]),
                        n_called_old=called_old, n_called=called, carriers=int((pa_n[:, g].sum(1) > 0).sum()),
                        p_bar=pbar, MAF=maf, passes=bool(maf >= MAF_MIN and called >= FLOOR))
            if not base["passes"]:
                recs.append(dict(base, kind="new")); dps.append(None)
                continue
            for k in ("new",) + CTRL:
                f, q = freq(k)
                recs.append(dict(base, kind=k, p_bar_k=f.mean())); dps.append(f - q)
        T = pd.DataFrame(recs)
        keep = [i for i, d in enumerate(dps) if d is not None]
        A = T.iloc[keep].reset_index(drop=True)
        np.save(f"{OUT}/added_{cls}_dp.npy", np.column_stack([dps[i] for i in keep]) if keep else np.zeros((len(pools), 0)))
        A.to_csv(f"{OUT}/added_{cls}.csv", index=False)
        T[T.kind == "new"].to_csv(f"{OUT}/all_{cls}.csv", index=False)
        t = T[T.kind == "new"]
        print(f"{cls}: {len(t)} units | called >= {FLOOR}: {(t.n_called >= FLOOR).sum()} | MAF >= {MAF_MIN}: {(t.MAF >= MAF_MIN).sum()} | "
              f"both (added): {t.passes.sum()} -> {len(A)} columns with controls", flush=True)


def lfmm(cls, axis):
    W = f"{OUT}/lfmm/work_{cls}_{axis}"; os.makedirs(W, exist_ok=True)
    pools = pd.read_csv(f"{CMDIR}/gen9.pools.csv")
    assert not pools.site.astype(int).isin(lib.EXCLUDED_SITES).any()
    if cls == "sv":
        Y = np.load(f"{EVDIR}/sv_gen9_dp.npy").astype(np.float64)
        n_prod = Y.shape[1]
    else:
        rec = pd.read_csv(f"{CMDIR}/{cls}_gen9.records.csv", usecols=["col"])
        Y = np.load(f"{CMDIR}/{cls}_gen9_af.npy").astype(np.float64)
        Y -= np.load(f"{lib.AF_STORE}/p0_{'snp' if cls == 'snp' else 'nonsnp'}.npy")[rec["col"].to_numpy()][None, :]
        assert np.isfinite(Y).all()                               # build_lfmm_input.py's imputation is inert on kMate
        n_prod = Y.shape[1]
    A = pd.read_csv(f"{OUT}/added_{cls}.csv")
    dA = np.load(f"{OUT}/added_{cls}_dp.npy")
    assert dA.shape == (len(pools), len(A)) and Y.shape[0] == len(pools)
    Y = np.hstack([Y, dA])
    stem = f"{W}/y"
    Y.tofile(f"{stem}_Y.f64"); del Y
    open(f"{stem}_dims.txt", "w").write(f"{len(pools)} {n_prod + len(A)}\n")
    x = pools[axis].to_numpy(float)
    pd.DataFrame({axis: (x - x.mean()) / x.std(ddof=0)}).to_csv(f"{stem}_env.csv", index=False)
    subprocess.run([RSCRIPT, RUN_LFMM, stem, str(K), f"{W}/p.csv", f"{W}/gif.txt"], check=True)
    r = pd.read_csv(f"{W}/p.csv")
    assert len(r) == n_prod + len(A)
    A[["pval", "B", "z"]] = r.iloc[n_prod:][["pval", "B", "z"]].to_numpy()
    A["n_tests"] = n_prod + int((A.kind == "new").sum())
    A["axis"] = axis
    A.to_csv(f"{OUT}/lfmm/lfmm_{cls}_{axis}.csv", index=False)
    # the production rows must be unmoved by the appended columns
    prod = pd.read_csv(f"{EVDIR}/lfmm_event_sv_gen9_{axis}.csv.gz" if cls == "sv" else f"{LFMM_REC}/lfmm_{cls}_gen9_{axis}.csv", usecols=["pval"])
    assert len(prod) == n_prod
    a, b = -np.log10(prod.pval.to_numpy()), -np.log10(r.pval.to_numpy()[:n_prod])
    thr_p, thr_n = -np.log10(0.05 / n_prod), -np.log10(0.05 / A.n_tests.iloc[0]) if len(A) else np.nan
    pd.DataFrame([dict(cls=cls, axis=axis, n_prod=n_prod, n_added=len(A), max_abs_dlog10p=np.abs(a - b).max(), r=np.corrcoef(a, b)[0, 1],
                       hits_prod=int((a > thr_p).sum()), hits_rerun=int((b > thr_n).sum()), hits_both=int(((a > thr_p) & (b > thr_n)).sum()))]
                 ).to_csv(f"{OUT}/lfmm/prod_shift_{cls}_{axis}.csv", index=False)
    os.remove(f"{stem}_Y.f64")
    print(f"{cls} {axis}: added {len(A)}, production max |d -log10 p| {np.abs(a - b).max():.3g}", flush=True)


def report():
    T = pd.concat([pd.read_csv(f"{OUT}/lfmm/lfmm_{c}_{a}.csv") for c in CLASSES for a in AXES
                   if os.path.exists(f"{OUT}/lfmm/lfmm_{c}_{a}.csv")], ignore_index=True)
    S = pd.concat([pd.read_csv(f) for f in sorted(f"{OUT}/lfmm/{x}" for x in os.listdir(f"{OUT}/lfmm") if x.startswith("prod_shift"))], ignore_index=True)
    T["mlog10p"] = -np.log10(T.pval); T["thr"] = -np.log10(0.05 / T.n_tests)
    key = ["cls", "row", "unit", "axis"]
    R = T[T.kind == "new"].set_index(key)
    for c in CTRL:
        R[f"mlog10p_{c}"] = T[T.kind == c].set_index(key).mlog10p
    R["ctrl_max"] = R[[f"mlog10p_{c}" for c in CTRL]].max(axis=1)
    R = R.reset_index()
    R.to_csv(f"{OUT}/report.csv", index=False)
    S.to_csv(f"{OUT}/prod_shift.csv", index=False)
    pd.set_option("display.width", 220); pd.set_option("display.max_rows", 200)
    print("production rows vs the production run (should be unmoved):")
    print(S.groupby("cls").agg(axes=("n_prod", "size"), max_abs_dlog10p=("max_abs_dlog10p", "max"), min_r=("r", "min"),
                               hits_prod=("hits_prod", "sum"), hits_rerun=("hits_rerun", "sum"), hits_both=("hits_both", "sum")).to_string())
    print("\nadded real rows passing Bonferroni (production rows + added real rows):")
    h = R[R.mlog10p > R.thr]
    print(h[["cls", "pos", "dlen", "n_called", "carriers", "MAF", "axis", "mlog10p", "thr", "ctrl_max"] + [f"mlog10p_{c}" for c in CTRL]].sort_values("mlog10p", ascending=False).to_string(index=False) if len(h) else "  none")
    print("\nbest added row per class:")
    b = R.loc[R.groupby("cls").mlog10p.idxmax()]
    print(b[["cls", "pos", "dlen", "n_called", "carriers", "MAF", "axis", "mlog10p", "thr", "ctrl_max"]].to_string(index=False))


if __name__ == "__main__":
    c = sys.argv[1]
    if c == "lfmm":
        lfmm(sys.argv[2], sys.argv[3])
    else:
        {"inputs": inputs, "report": report}[c]()
