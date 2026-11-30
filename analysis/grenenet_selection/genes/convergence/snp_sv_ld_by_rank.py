#!/usr/bin/env python
"""Share of SNPs in strong founder LD with an SV, from the GEA's most to least climate-associated SNPs.

Every record of the GEA SNP scan (lib.GEA_TILE, 30 gardens; 1.92M rows) gets its best founder r2 to any SV event whose
REF footprint lies within +-LD_WIN (top_snp_sv_tagging_null: the row's own panel record via scan_panel_cols, catalog
flank footprints, event genotype = union of its records, founders called at both, >= 20 of them). The r2 is a property
of the record, not of the climate axis, so it is computed once; then, per axis, records are ranked by LFMM p (raw,
uncorrected; ties broken at random, seeded), cut into percentile bins (top 1%, 1-2%, ... 99-100%) and the share with
best r2 >= R2_HI is reported per bin, with finer top bins (0.01%, 0.1%) in the table. 95% CI: bootstrap over 100-kb
genome windows (neighbouring SNPs share haplotypes and SVs, so they are not independent).
Event sets: 'cr50' (events called in >= 50% of founders, ~93% of the catalog; main) and 'tested' (in the SV GEA).
Usage:
  python snp_sv_ld_by_rank.py score Chr1     one chromosome -> sv_vs_snp_positive/snp_best_sv_r2_<Chr>.npz
  python snp_sv_ld_by_rank.py plot           -> ld_by_rank.csv, ld_by_rank_r2<thr>.png
Panel: KMATE_PANEL (lib). env: kmate. Batch: _submit_snp_sv_ld_by_rank.sh (array over chromosomes, then plot).
"""
import os, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))
import lib                                                       # noqa: E402
import top_snp_sv_tagging_null as TN                             # noqa: E402

OUT = TN.OUT
AXES = ["pc1", "pc2", "pc3"]
CHROMS = ["Chr1", "Chr2", "Chr3", "Chr4", "Chr5"]
R2_HI = (0.8, 0.5)
CHUNK = 20_000
WIN_BOOT, NBOOT, SEED = 100_000, 500, 20261112


def score(C):
    CAT = TN.load_catalog()
    ch = TN.Chrom(C, CAT[CAT.chrom == C])
    masks = {"cr50": ch.cat.cr50.to_numpy(), "tested": ch.cat.tested.to_numpy()}
    scan = pd.read_csv(f"{TN.TILE}/lfmm_snp_gen9_pc1.csv", usecols=["chrom", "pos"])
    pcol = TN.scan_panel_cols(scan)
    rows = np.flatnonzero((scan.chrom == C).to_numpy())          # scan row indices of this chromosome
    pos, cols = scan.pos.to_numpy()[rows], pcol[rows]
    out = {k: np.full(len(rows), np.nan) for k in masks}
    for a in range(0, len(rows), CHUNK):                           # dense founder genotypes, chunk by chunk
        GP = ch.vp[:, cols[a:a + CHUNK]].toarray().T > 0
        GC = ch.vc[:, cols[a:a + CHUNK]].toarray().T > 0
        for t in range(len(GP)):
            res = ch.best(int(pos[a + t]), int(cols[a + t]), masks, geno=(GP[t], GC[t]))
            for k in masks:
                out[k][a + t] = res[k][0]
        print(f"  {C}: {min(a + CHUNK, len(rows))}/{len(rows)}", flush=True)
    os.makedirs(OUT, exist_ok=True)
    np.savez(f"{OUT}/snp_best_sv_r2_{C}.npz", row=rows, pos=pos, pcol=cols, **{f"r2_{k}": v for k, v in out.items()})
    print(f"{C}: {len(rows)} SNP records; cr50 r2>=0.8 {np.mean(np.nan_to_num(out['cr50']) >= 0.8):.3f}; "
          f"NaN cr50 {np.isnan(out['cr50']).mean():.4f}", flush=True)


def plot():
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    rng = np.random.default_rng(SEED)
    first = pd.read_csv(f"{TN.TILE}/lfmm_snp_gen9_pc1.csv", usecols=["chrom", "pos"])
    n_scan = len(first)
    r2 = {k: np.full(n_scan, np.nan) for k in ("cr50", "tested")}
    seen = np.zeros(n_scan, bool)
    for C in CHROMS:
        f = f"{OUT}/snp_best_sv_r2_{C}.npz"
        assert os.path.getmtime(f) > os.path.getmtime(__file__), f"{f} is older than this script: rerun score"
        z = np.load(f)
        assert (first.pos.to_numpy()[z["row"]] == z["pos"]).all() and (first.chrom.to_numpy()[z["row"]] == C).all()
        for k in r2:
            r2[k][z["row"]] = z[f"r2_{k}"]
        seen[z["row"]] = True
    assert seen.all(), f"{(~seen).sum()} scan rows unscored"
    win = (first.chrom + ":" + (first.pos // WIN_BOOT).astype(str)).astype("category").cat.codes.to_numpy()
    rows = []
    for ax in AXES:
        d = pd.read_csv(f"{TN.TILE}/lfmm_snp_gen9_{ax}.csv", usecols=["chrom", "pos", "pval"])
        assert (d.pos.to_numpy() == first.pos.to_numpy()).all() and (d.chrom.to_numpy() == first.chrom.to_numpy()).all()
        tie = rng.random(len(d))
        order = np.lexsort((tie, d.pval.to_numpy()))               # most significant first, ties at random
        q = np.empty(len(d)); q[order] = (np.arange(len(d)) + 1) / len(d)
        edges = [(0, 1e-4, "top 0.01%"), (0, 1e-3, "top 0.1%")] + [(k / 100, (k + 1) / 100, f"{k}-{k + 1}%") for k in range(100)]
        for lo, hi, lab in edges:
            sel = np.flatnonzero((q > lo) & (q <= hi))
            assert len(sel), lab
            w = win[sel]; uw, wi = np.unique(w, return_inverse=True)
            for es in ("cr50", "tested"):
                v = np.nan_to_num(r2[es][sel], nan=0.0)
                for thr in R2_HI:
                    hit = v >= thr
                    kw = np.bincount(wi, weights=hit, minlength=len(uw)); nw = np.bincount(wi, minlength=len(uw))
                    B = rng.integers(0, len(uw), size=(NBOOT, len(uw)))
                    bs = kw[B].sum(1) / nw[B].sum(1)
                    rows.append(dict(axis=ax, events=es, thr=thr, bin=lab, q_lo=lo, q_hi=hi, n=len(sel), n_windows=len(uw),
                                     n_ld=int(hit.sum()), share=hit.mean(), ci_lo=np.quantile(bs, 0.025),
                                     ci_hi=np.quantile(bs, 0.975), max_nlp=-np.log10(d.pval.to_numpy()[sel].min())))
    T = pd.DataFrame(rows)
    T.to_csv(f"{OUT}/ld_by_rank.csv", index=False)
    col = {"pc1": "#1f77b4", "pc2": "#2ca02c", "pc3": "#d62728"}
    for thr in R2_HI:
        fig, ax = plt.subplots(figsize=(7, 4))
        for a in AXES:
            t = T[(T.axis == a) & (T.events == "cr50") & (T.thr == thr) & ~T.bin.str.startswith("top")].sort_values("q_lo")
            x = t.q_hi.to_numpy() * 100
            ax.fill_between(x, t.ci_lo * 100, t.ci_hi * 100, color=col[a], alpha=0.15, lw=0)
            ax.plot(x, t.share * 100, "-o", ms=2.5, lw=1, color=col[a], label=f"climate {a.upper()}")
        ax.set_xscale("log"); ax.set_xlim(0.9, 105)
        ax.set_xticks([1, 2, 5, 10, 20, 50, 100]); ax.set_xticklabels(["top 1%", "2%", "5%", "10%", "20%", "50%", "100%"])
        ax.set_xlabel("SNPs ranked by climate association (percentile bin, most significant left)")
        ax.set_ylabel(f"SNPs in LD with an SV (r² ≥ {thr}), %")
        ax.legend(frameon=False, fontsize=9)
        ax.spines[["top", "right"]].set_visible(False)
        fig.tight_layout(); fig.savefig(f"{OUT}/ld_by_rank_r2{thr}.png", dpi=200); plt.close(fig)
    pd.set_option("display.width", 200)
    show = T[(T.events == "cr50") & (T.thr == 0.8) &
             T.bin.isin(["top 0.01%", "top 0.1%", "0-1%", "1-2%", "4-5%", "9-10%", "49-50%", "99-100%"])]
    print(show.pivot(index="bin", columns="axis", values="share").round(3))
    print(show.pivot(index="bin", columns="axis", values="n_windows"))


if __name__ == "__main__":
    {"score": lambda: score(sys.argv[2]), "plot": plot}[sys.argv[1]]()
