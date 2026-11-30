#!/usr/bin/env python
"""Do carriers of a candidate variant flower at a different time? -- 1001G FT10 / FT16 in the founders.

The 1001 Genomes flowering-time screen (AraPheno study "1001genomes flowering time phenotypes",
phenotypes 261 FT10 and 262 FT16: days to first open flower at 10 C and 16 C, 16 h light, four
replicates) covers most of our founders, so a variant can be tested against flowering directly.

Flowering time is strongly structured by ancestry (north vs south, relicts), so a raw carrier
contrast mostly measures who the carriers are related to. Two corrections, as for expression:

  LMM        y = mu + b*g + u + e,  u ~ N(0, sg2*K), K the founder SNP kinship (arch3v2: burden/results_arch3v2/
             kinship.csv, lib.BURDEN_RESULTS; arch3: r1_sv_negative_selection/results/sv_adaptive/founder_kinship.npy). Variance ratio
             fitted once on the null model (P3D / EMMAX), Wald test of b by GLS
  background the same LMM on the kinship SNP set (arch3v2: the SNPs of kinship.csv, see _kinship_snps; arch3: ~35k
             SNPs of kinship_check/kinship_snps.vcf), restricted
             to those whose carrier frequency in the phenotyped founders is within +-0.1 of the
             candidate's. `p_emp` = share of them at least as strong. Only a difference that beats
             this is attributable to the variant rather than to the haplotype's ancestry

Carriers come from carrier_expression_test.carriers_for -- the same split as expr.png.

Usage: PY flowering_time_test.py SYM|FOLDER [...]   (candidate folder found by symbol, or given as a path)
Writes <candidate folder>/flowering.{png,pdf,csv}.
Data: data/arapheno_ft/ft_261.csv, ft_262.csv, downloaded 2026-10-12 from
      https://arapheno.1001genomes.org/rest/phenotype/{261,262}/values.csv (gitignored data/).
Panel (KMATE_PANEL): arch3 = the files above (unchanged); any later version = carriers from lib.panel_vcf, K =
lib.BURDEN_RESULTS/kinship.csv, background = that kinship's own SNP set (_kinship_snps, cached in
results{lib.VSUF}/flowering_background_snps.npz).
env: kmate. Compute node, ~1 min (first arch3v2 run ~10 min, ~40 GB: builds the background cache).
"""
import os, sys, json
import numpy as np, pandas as pd, pysam
from scipy import stats, optimize
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import plot_theme as TH                                          # noqa: E402
import carrier_expression_test as CT                             # noqa: E402
from dapseq_binding import find_folder                           # noqa: E402

TH.apply()
lib = CT.lib
PROJ = CT.PROJ
FT = {"FT10": f"{PROJ}/data/arapheno_ft/ft_261.csv", "FT16": f"{PROJ}/data/arapheno_ft/ft_262.csv"}
KIN_DIR = f"{PROJ}/analysis/grenenet_selection/r1_sv_negative_selection/results/sv_adaptive"
BG_VCF = f"{KIN_DIR}/kinship_check/kinship_snps.vcf"
FREQ_TOL = 0.10


def kinship():
    if lib.PANEL != "arch3":
        # the panel version's founder GRM, the burden models' master table (burden/founder_snps.py, lib.BURDEN_RESULTS)
        K = pd.read_csv(f"{lib.BURDEN_RESULTS}/kinship.csv", index_col=0)
        K.index = K.index.astype(int); K.columns = K.columns.astype(int)
        return K
    K = np.load(f"{KIN_DIR}/founder_kinship.npy")
    ids = pd.read_csv(f"{KIN_DIR}/founder_burden.csv", usecols=["founder"]).founder.astype(int).to_numpy()
    return pd.DataFrame(K, index=ids, columns=ids)


BG_NPZ = f"{lib.CONV_RESULTS}/flowering_background_snps.npz"     # non-arch3: cache of the kinship SNP set's genotypes


def _kinship_snps():
    """The panel version's kinship SNP set, drawn exactly as burden/founder_snps.py draws it (SNPs called in >= 90% of the
    founders with 5 to N-5 non-Col-0 carriers, a random 2% per chromosome, seed 0): founder x SNP non-Col-0 presence, NaN
    = not called. Asserted to rebuild lib.BURDEN_RESULTS/kinship.csv, so it is that table's SNP set, not a second one."""
    import scipy.sparse as sp
    rng = np.random.default_rng(0); G, founders = [], None
    for C in lib.CHROMS:
        base = lib.var_pa_prefix(C)
        meta = np.load(f"{base}.meta.npz", allow_pickle=True); founders = meta["founders"].astype(str); N = founders.size
        cols = np.flatnonzero((meta["ref_len"] == 1) & (meta["alt_len"] == 1))
        vp = sp.load_npz(f"{base}.var_pa.npz").tocsc(); vc = sp.load_npz(f"{base}.var_called.npz").tocsc()
        P = (vp[:, cols] > 0).astype(np.float64).tocsc(); Q = (vc[:, cols] > 0).astype(np.float64).tocsc()
        c, k = np.asarray(P.sum(0)).ravel(), np.asarray(Q.sum(0)).ravel()
        kk = np.flatnonzero((k >= 0.9 * N) & (c >= 5) & (c <= N - 5)); kk = kk[rng.random(kk.size) < 0.02]
        g = P[:, kk].toarray().astype(np.float32); g[Q[:, kk].toarray() == 0] = np.nan; G.append(g)
    G = np.hstack(G); mu, sd = np.nanmean(G, 0), np.nanstd(G, 0)
    Z = (np.where(np.isnan(G), mu, G) - mu) / sd
    K0 = pd.read_csv(f"{lib.BURDEN_RESULTS}/kinship.csv", index_col=0)
    assert (K0.index.astype(str) == founders).all() and np.allclose(Z @ Z.T / Z.shape[1], K0.to_numpy(), rtol=0, atol=1e-6), \
        "kinship SNP draw does not rebuild lib.BURDEN_RESULTS/kinship.csv"
    return G, founders


def background_genotypes():
    """founder x SNP 0/1 matrix (NaN = no call; heterozygous calls are rare in inbred founders -> NaN)."""
    if lib.PANEL != "arch3":                 # the panel version's kinship SNP set (cached), not the arch3 VCF
        if not os.path.exists(BG_NPZ):
            G, f = _kinship_snps(); os.makedirs(os.path.dirname(BG_NPZ), exist_ok=True); np.savez(BG_NPZ, G=G, founders=f)
        z = np.load(BG_NPZ)
        return pd.DataFrame(z["G"].astype(float), index=z["founders"].astype(int))
    vf = pysam.VariantFile(BG_VCF)
    smp = [int(s) for s in vf.header.samples]
    G = []
    for r in vf:
        G.append([{(0, 0): 0.0, (1, 1): 1.0}.get(tuple(r.samples[s]["GT"]), np.nan) for s in vf.header.samples])
    return pd.DataFrame(np.array(G, dtype=float).T, index=smp)


class LMM:
    """EMMAX-style: fit delta = se2/sg2 once on the null model by REML, then GLS for any genotype."""

    def __init__(self, y, K):
        self.n = len(y)
        S, U = np.linalg.eigh(K)
        S = np.clip(S, 0, None)
        self.U, self.S = U, S
        yt = U.T @ y
        Xt = U.T @ np.ones(self.n)

        def nll(logd):                          # REML negative log-likelihood, intercept only
            w = 1.0 / (S + np.exp(logd))
            b = (Xt * w * yt).sum() / (Xt * w * Xt).sum()
            r = yt - Xt * b
            s2 = (r * w * r).sum() / (self.n - 1)
            return 0.5 * ((self.n - 1) * np.log(s2) - np.log(w).sum() + np.log((Xt * w * Xt).sum()))
        o = optimize.minimize_scalar(nll, bounds=(-10, 10), method="bounded")
        self.w = 1.0 / (S + np.exp(o.x))
        self.yt, self.Xt = yt, Xt
        self.h2 = 1.0 / (1.0 + np.exp(o.x))

    def test(self, g):
        gt = self.U.T @ g
        X = np.column_stack([self.Xt, gt]) * np.sqrt(self.w)[:, None]
        yw = self.yt * np.sqrt(self.w)
        XtX = X.T @ X
        beta = np.linalg.solve(XtX, X.T @ yw)
        r = yw - X @ beta
        s2 = (r @ r) / (self.n - 2)
        se = np.sqrt(s2 * np.linalg.inv(XtX)[1, 1])
        t = beta[1] / se
        return beta[1], 2 * stats.t.sf(abs(t), self.n - 2)


def main(syms):
    K = kinship()
    B = background_genotypes()
    P = {k: pd.read_csv(f).groupby("accession_id").phenotype_value.mean() for k, f in FT.items()}
    for sym in syms:
        if os.path.isdir(sym):                    # a folder path, for a dossier nested inside another (e.g. 055_CRK14/CRK10)
            folder = os.path.abspath(sym); sym = os.path.basename(folder.rstrip("/")).split("_")[-1]
        else:
            folder = find_folder(sym)
        c = json.load(open(f"{folder}/candidate.json"))
        vf = pysam.VariantFile(lib.panel_vcf(c["chrom"]))            # the panel version's VCF (KMATE_PANEL)
        car, ref = CT.carriers_for(vf, c["chrom"], sym, int(c["pos"]), int(c["ref_len"]), int(c["alt_len"]))
        rows, res = [], {}
        for ph, y in P.items():
            ids = [a for a in K.index if a in y.index and (a in car or a in ref)]
            g = np.array([1.0 if a in car else 0.0 for a in ids])
            yy = y.reindex(ids).to_numpy()
            m = LMM(yy, K.loc[ids, ids].to_numpy())
            beta, p = m.test(g)
            p_mw = stats.mannwhitneyu(yy[g == 1], yy[g == 0]).pvalue
            # background: matched-frequency SNPs, missing calls mean-imputed within the tested founders
            Gb = B.reindex(ids)
            f = Gb.mean(axis=0)
            # a SNP with no variance among these founders gives no test (a rare candidate's +-0.1 window reaches
            # frequency 0), so those are dropped before fitting
            keep = (np.abs(f - g.mean()) <= FREQ_TOL) & (Gb.notna().mean(axis=0) >= 0.9) & (Gb.std(axis=0) > 0)
            Gb = Gb.loc[:, keep]
            Gb = Gb.fillna(Gb.mean(axis=0))
            pb = np.array([m.test(Gb[s].to_numpy())[1] for s in Gb.columns])
            pb = pb[np.isfinite(pb)]
            emp = (np.sum(pb <= p) + 1) / (len(pb) + 1)
            res[ph] = dict(y=yy, g=g, p=p, pb=pb, pmw=p_mw, emp=emp)
            rows.append(dict(sym=sym, gene=c["gene"], phenotype=ph, n_car=int(g.sum()), n_ref=int((g == 0).sum()),
                             med_car=np.median(yy[g == 1]), med_ref=np.median(yy[g == 0]),
                             diff_median_days=np.median(yy[g == 1]) - np.median(yy[g == 0]),
                             p_mannwhitney=p_mw, lmm_beta_days=beta, p_lmm=p, h2_null=m.h2,
                             n_background=len(pb), p_emp=emp))
            print(f"  {sym} {ph}: carriers {int(g.sum())} median {np.median(yy[g == 1]):.1f} d | non-carriers "
                  f"{int((g == 0).sum())} median {np.median(yy[g == 0]):.1f} d | raw MW p = {p_mw:.2g} | "
                  f"LMM beta {beta:+.1f} d, p = {p:.2g} (pseudo-h2 {m.h2:.2f}) | vs {len(pb):,} "
                  f"matched SNPs: p_emp = {emp:.3f}")
        if os.path.lexists(f"{folder}/flowering.csv"): os.remove(f"{folder}/flowering.csv")   # never in place (hard links)
        pd.DataFrame(rows).to_csv(f"{folder}/flowering.csv", index=False)

        fig, ax = plt.subplots(1, 3, figsize=(12.5, 4.0),
                               gridspec_kw=dict(width_ratios=[1, 1, 1.1], wspace=0.4))
        rng = np.random.default_rng(0)
        for i, ph in enumerate(P):
            a, r = ax[i], res[ph]
            for x, sel, col in [(0, r["g"] == 0, TH.FAINT), (1, r["g"] == 1, TH.ACCENT)]:
                a.boxplot([r["y"][sel]], positions=[x], widths=0.45, showfliers=False,
                          medianprops=dict(color=TH.LABEL, lw=1.4), boxprops=dict(color=TH.MUTED),
                          whiskerprops=dict(color=TH.MUTED), capprops=dict(color=TH.MUTED))
                a.scatter(x + rng.uniform(-0.14, 0.14, sel.sum()), r["y"][sel], s=12, color=col,
                          alpha=0.7, edgecolor="none", zorder=3)
            a.set_xticks([0, 1])
            a.set_xticklabels([f"non-carriers\n(n={int((r['g'] == 0).sum())})",
                               f"carriers\n(n={int(r['g'].sum())})"])
            a.set_xlim(-0.6, 1.6)
            a.set_ylabel(f"days to flowering, {ph}")
            TH.grid_only(a, "y")
            TH.panel(a, "AB"[i], f"{ph[2:]} °C, 1001G", y=1.10)
            fmt = lambda v: f"{v:.2g}" if v >= 1e-3 else f"{v:.1e}"
            TH.note(a, f"Mann-Whitney p = {fmt(r['pmw'])}\nkinship LMM p = {fmt(r['p'])}\nvs matched SNPs p = {fmt(r['emp'])}",
                    x=0.98, y=0.99, ha="right", color=TH.LABEL)
        a = ax[2]
        cols = {"FT10": TH.ACCENT, "FT16": TH.TAG}
        bins = np.linspace(0, max(float(np.max(-np.log10(np.r_[res[ph]["pb"], res[ph]["p"]]))) for ph in P), 40)
        for ph in P:
            a.hist(-np.log10(res[ph]["pb"]), bins=bins, color=cols[ph], alpha=0.25, edgecolor="none", density=True)
            a.axvline(-np.log10(res[ph]["p"]), color=cols[ph], lw=2)
        a.set_xlabel("$-\\log_{10}p$, kinship LMM")
        a.set_ylabel("density, matched-frequency SNPs")
        TH.grid_only(a, "y")
        TH.panel(a, "C", "vs genome-wide SNPs", y=1.10)
        for j, ph in enumerate(P):
            TH.note(a, f"{sym} {ph}", x=0.98, y=0.95 - 0.08 * j, color=cols[ph], ha="right")
        for ext in ("png", "pdf"):
            lib.save_unlinked(fig, f"{folder}/flowering.{ext}", dpi=170, bbox_inches="tight")
        plt.close(fig)
        print(f"  wrote {folder}/flowering.{{png,pdf,csv}}")


if __name__ == "__main__":
    main(sys.argv[1:])
