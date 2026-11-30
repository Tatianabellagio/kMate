#!/usr/bin/env python
"""Expression in carriers vs non-carriers of a candidate variant, with its lineage control.

Two panels per gene, written as results{lib.VSUF}/plots/expr/expr_<sym>.{png,pdf} and linked into
genes/figures/ as <sym>__expr by organize_figures.py:

  A  1001T rosette expression, log2(CPM + 1), for founders that carry the variant
     vs called non-carriers -- the same founders and the same split-record merge as
     carrier_expression_test.py. Each dot is one accession (replicates averaged). Accessions at
     exactly 0 CPM are kept (a raw 0 is real non-expression); their count is in the tick label.
  B  the lineage control: the SAME carrier split tested on 300 random expressed genes.
     Grey = their -log10 p; the accent line is this gene. Carriers can share ancestry,
     and ancestry shifts expression genome-wide, so a difference only counts if it sits
     outside this cloud.

Numbers (n, medians, fold, p, empirical p) are printed to the terminal, not drawn -- the
panels carry no numeric captions by design.

Usage: PY plot_expression.py SYM ... [--suffix S]   (symbols from results/carrier_expression_test.csv;
       --suffix writes expr_<SYM><S>, e.g. for a validation run)
env: kmate. Compute node.
"""
import os, sys
import numpy as np, pandas as pd, pysam
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import plot_theme as TH                                          # noqa: E402
import carrier_expression_test as CT                             # noqa: E402

TH.apply()
lib = CT.lib
OUT = lib.CONV_RESULTS                                           # results{lib.VSUF} (KMATE_PANEL)
FIG = f"{OUT}/plots/expr"
SUFFIX = ""                      # set by --suffix
PROJ = CT.PROJ


def pfmt(p):
    return "n.a." if not np.isfinite(p) else (f"{p:.2g}" if p >= 1e-3 else f"{p:.1e}")


def main(syms):
    D = pd.read_csv(f"{OUT}/functional_track_candidates.csv").rename(columns={"symbol": "sym"})
    graw = CT.expression(D[D.sym.isin(syms)].gene.dropna().unique())
    ctl = CT.control_matrix()       # CPM, zeros kept, as the focal gene
    os.makedirs(FIG, exist_ok=True)
    for sym in syms:
        v = D[D.sym == sym].iloc[0]
        f = lib.panel_vcf(v.chrom)                                  # the panel version's VCF
        car, ref = CT.carriers_for(pysam.VariantFile(f), v.chrom, sym, int(v.pos), int(v.ref_len),
                                   int(v.alt_len))
        r_all = graw[v.gene]
        r = CT.detected(r_all)          # 0 CPM = not expressed: kept in plot and test
        cc = [a for a in r.index if a in car and np.isfinite(r[a])]
        rr = [a for a in r.index if a in ref and np.isfinite(r[a])]
        nz = [int(((r_all == 0) & r_all.index.isin(s)).sum()) for s in (ref, car)]
        # log2(CPM + 1), NOT the lab's d_log2_batch (NA at <= 1 CPM, so it drops zeros and low expression).
        # Accessions at exactly 0 CPM stay in plot and test: a raw 0 is real non-expression (confirmed
        # 2026-10-13). Their number is in the tick label.
        yc_stat, yr_stat = r.reindex(cc).values, r.reindex(rr).values
        yc, yr = np.log2(yc_stat + 1), np.log2(yr_stat + 1)
        p = CT.mw(yc_stat, yr_stat)
        pc = np.array([CT.mw(ctl[c].reindex(cc).values, ctl[c].reindex(rr).values)
                       for c in ctl.columns])
        pc = pc[np.isfinite(pc)]

        fig, (a1, a2) = plt.subplots(1, 2, figsize=(9.2, 4.0),
                                     gridspec_kw=dict(width_ratios=[1.2, 1], wspace=0.35))
        rng = np.random.default_rng(0)
        for x, y, col in [(0, yr, TH.FAINT), (1, yc, TH.ACCENT)]:
            if len(y):
                a1.boxplot([y], positions=[x], widths=0.45, showfliers=False,
                           medianprops=dict(color=TH.LABEL, lw=1.4),
                           boxprops=dict(color=TH.MUTED), whiskerprops=dict(color=TH.MUTED),
                           capprops=dict(color=TH.MUTED))
            a1.scatter(x + rng.uniform(-0.14, 0.14, len(y)), y, s=16, color=col,
                       alpha=0.75, edgecolor="none", zorder=3)
        # 1 CPM: values under it are detected and kept (the lab matrix would have dropped them)
        if len(yc) and len(yr) and min(yc.min(), yr.min()) < 1:
            a1.axhline(1, ls="--", lw=0.8, color=TH.MUTED, zorder=1)
        a1.set_xticks([0, 1])
        a1.set_xticklabels([f"non-carriers\n(n={len(yr)}; {nz[0]} at 0 CPM)",
                            f"carriers\n(n={len(yc)}; {nz[1]} at 0 CPM)"])
        a1.set_ylabel(f"{sym} expression (log$_2$ CPM+1)")
        a1.set_xlim(-0.6, 1.6)
        TH.panel(a1, "A", f"{v.gene}, 1001T rosettes", y=1.10)
        emp_ = (np.sum(pc <= p) + 1) / (len(pc) + 1) if (np.isfinite(p) and len(pc)) else np.nan
        TH.note(a1, f"Mann-Whitney p = {pfmt(p)}\nlineage-control p = {pfmt(emp_)}", x=0.98, y=0.99, ha="right", color=TH.LABEL)

        if not np.isfinite(p) or not len(pc):
            # too few expressed carriers for a test (CYP28: 1 of 9) -- panel A still shows
            # where they sit; panel B says why there is no control rather than going blank
            a2.set_axis_off()
            a2.text(0.5, 0.5, f"not testable:\n{len(yc)} carrier(s) with 1001T expression",
                    transform=a2.transAxes, ha="center", va="center", color=TH.MUTED)
            for ext in ("png", "pdf"):
                fig.savefig(f"{FIG}/expr_{sym}{SUFFIX}.{ext}", dpi=170, bbox_inches="tight")
            plt.close(fig)
            print(f"  {sym:<10} carriers {len(yc):>3} | non-carriers {len(yr):>3} | not testable")
            continue
        lp = -np.log10(pc)
        a2.hist(lp, bins=25, color=TH.FAINT, edgecolor="white")
        obs = -np.log10(max(p, 1e-300))
        a2.axvline(obs, color=TH.ACCENT, lw=2)
        a2.set_xlabel("$-\\log_{10}p$, same carrier split")
        a2.set_ylabel("random genes")
        TH.grid_only(a2, "y")
        TH.panel(a2, "B", "lineage control (300 random genes)", y=1.10)
        TH.note(a2, sym, x=min(0.98, obs / max(lp.max(), obs) * 0.95), y=0.95,
                color=TH.ACCENT, ha="right")

        for ext in ("png", "pdf"):
            fig.savefig(f"{FIG}/expr_{sym}{SUFFIX}.{ext}", dpi=170, bbox_inches="tight")
        plt.close(fig)
        emp = (np.sum(pc <= p) + 1) / (len(pc) + 1)
        # report on the RAW scale: yc/yr are log2(raw+1), so a ratio of them is meaningless
        mc, mr = np.median(yc_stat), np.median(yr_stat)
        print(f"  {sym:<10} carriers {len(yc):>3} median {mc:7.1f} | non-carriers "
              f"{len(yr):>3} median {mr:7.1f} | fold {(mc + 1) / (mr + 1):.3f}"
              f" | p = {p:.2g} | empirical p vs lineage control = {emp:.3f}")


if __name__ == "__main__":
    args = sys.argv[1:]
    if "--suffix" in args:              # expr_<sym><suffix>.{png,pdf}, e.g. a validation run
        i = args.index("--suffix")
        SUFFIX = args[i + 1]
        del args[i:i + 2]
    main(args)
