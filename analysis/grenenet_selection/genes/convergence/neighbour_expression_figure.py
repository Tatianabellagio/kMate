#!/usr/bin/env python
"""Carrier-vs-non-carrier expression of EVERY 1001T gene within +-WIN of a candidate variant: the dossiers'
neighbour_expression.{csv,png,pdf} panel.

Expression = the project's one rule (`carrier_expression_test.expression` = `lib.expression`: batch-corrected,
length-normalised CPM, 0 kept, replicates averaged, batch MU dropped). Carrier split = `carrier_expression_test.carriers_for`
(event union when the candidate's lead is an event); test = `carrier_expression_test.mw` (Mann-Whitney on CPM, accessions
at 0 CPM kept); lineage control = the same split on the lineage-control genes (`carrier_expression_test.control_matrix()`),
p_emp = (#control p <= p + 1) / (#control + 1). Means and the figure are on log2(CPM + 1).
Not the same tool as neighbour_expression.py (the audit's mapping-bias diagnostic: fold vs haplotype divergence per gene,
written to results/audit/<SYM>_neighbours.csv, no figure).

Usage: python neighbour_expression_figure.py <candidate folder> [WIN, default 50000]   (needs <folder>/candidate.json:
chrom, pos, ref_len, alt_len, sym, gene) -> <folder>/neighbour_expression.{csv,png,pdf}. Called by snp_dossier.py.
Figure: A every gene expressed (CPM > 0) in >= 20% of accessions, ordered by position, mean log2(CPM + 1) carriers -
non-carriers, filled where p < 0.05 (raw), the variant marked; B carriers vs non-carriers for the gene containing the
variant and its flanking genes. Panel: carriers from lib.panel_vcf (KMATE_PANEL). env: kmate. Compute node, < 1 min.
"""
import os, sys, json
import numpy as np, pandas as pd, pysam
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import carrier_expression_test as CT                            # noqa: E402
import lib                                                      # noqa: E402


def main(folder, WIN):
    c = json.load(open(f"{folder}/candidate.json")); ch, pos, rl, al = c["chrom"], int(c["pos"]), int(c["ref_len"]), int(c["alt_len"])
    vf = pysam.VariantFile(lib.panel_vcf(ch))                  # the panel version's VCF (KMATE_PANEL)
    car, ref = CT.carriers_for(vf, ch, c["sym"], pos, rl, al)
    G = lib.load_genes().drop_duplicates("gene"); G = G[(G.chrom == ch) & (G.end >= pos - WIN) & (G.start <= pos + rl + WIN)]
    X = CT.expression(G.gene).apply(CT.detected)                # accession (int) x gene CPM
    L = np.log2(X + 1)                                          # display / means
    print(f"{c['sym']} {ch}:{pos} {rl}->{al}: carriers {len(car)}, non-carriers {len(ref)}; 1001T accessions {len(X)}, genes {X.shape[1]}")
    cc = [a for a in X.index if a in car]; rr = [a for a in X.index if a in ref]
    CTL = CT.control_matrix()
    pc = np.array([CT.mw(CTL[g].reindex(cc).values, CTL[g].reindex(rr).values) for g in CTL.columns]); pc = pc[np.isfinite(pc)]
    rows = []
    for g in G.itertuples():
        tss = g.start if g.strand == "+" else g.end
        base = dict(gene=g.gene, start=g.start, end=g.end, strand=g.strand, variant_to_tss=int(pos - tss) if g.strand == "+" else int(tss - pos))
        if g.gene not in X.columns:
            rows.append({**base, "status": "not in 1001T"}); continue
        x, l = X[g.gene], L[g.gene]; p = CT.mw(x.reindex(cc).values, x.reindex(rr).values)
        rows.append({**base, "status": "tested", "n_car": len(cc), "n_ref": len(rr), "frac_expressed": float((x > 0).mean()),
                     "med_cpm_car": x.reindex(cc).median(), "med_cpm_ref": x.reindex(rr).median(),
                     "mean_log2_car": l.reindex(cc).mean(), "mean_log2_ref": l.reindex(rr).mean(),
                     "log2_diff": l.reindex(cc).mean() - l.reindex(rr).mean(), "p": p,
                     "p_emp": float((np.sum(pc <= p) + 1) / (len(pc) + 1)) if np.isfinite(p) else np.nan})
    R = pd.DataFrame(rows).sort_values("start")
    try:
        import plot_atac as PA; SYM = PA.gene_symbols(list(R.gene))
    except Exception: SYM = {}
    SYM[c["gene"]] = c["sym"]                                   # the candidate's own symbol for the focal gene
    R["symbol"] = R.gene.map(lambda g: SYM.get(g) or g)
    if os.path.lexists(f"{folder}/neighbour_expression.csv"): os.remove(f"{folder}/neighbour_expression.csv")   # never in place
    R.to_csv(f"{folder}/neighbour_expression.csv", index=False)
    pd.set_option("display.width", 230); print(R.drop(columns=["end"]).round(3).to_string(index=False))
    print("variant_to_tss: negative = the variant lies upstream of that gene's TSS (in its promoter side)")

    # ---- figure ----
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    import plot_theme as TH; TH.apply()
    E = R[(R.status == "tested") & (R.frac_expressed >= 0.2)].reset_index(drop=True)
    up = R[(R.end < pos)].sort_values("end").tail(1); dn = R[(R.start > pos + rl - 1)].sort_values("start").head(1)
    inside = R[(R.start <= pos + rl - 1) & (R.end >= pos)]                 # the gene(s) the variant sits in come first
    flank = list(dict.fromkeys([g for g in list(inside.gene) + list(up.gene) + list(dn.gene) if g in X.columns]))[:3]
    fig = plt.figure(figsize=(13, 0.32 * max(len(E), 6) + 1.8))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.4, 1], wspace=0.35)
    a = fig.add_subplot(gs[0, 0]); y = np.arange(len(E))[::-1]
    sig = E.p < 0.05
    a.barh(y, E.log2_diff, color=np.where(sig, TH.ACCENT, TH.FAINT), height=0.65)
    a.axvline(0, color=TH.MUTED, lw=1)
    ins = int(np.searchsorted(E.start.to_numpy(), pos))                       # where the variant falls in the gene order
    a.axhline(len(E) - ins - 0.5, color=TH.ACCENT, ls="--", lw=1)
    a.annotate(f"variant ({c['label_short'] if 'label_short' in c else ''})", (a.get_xlim()[1] if len(E) else 0, len(E) - ins - 0.5),
               ha="right", va="bottom", fontsize=7.5, color=TH.ACCENT)
    lab = [f"{r.symbol}  ({'+' if r.strand == '+' else '−'}, {abs(r.variant_to_tss) / 1000:.1f} kb"
           f"{' upstream' if r.variant_to_tss < 0 else ''})" + (f"  p={r.p:.1g}" if r.p < 0.05 else "") for r in E.itertuples()]
    a.set_yticks(y); a.set_yticklabels(lab, fontsize=7.5); a.set_xlabel("log2(CPM + 1), carriers − non-carriers")
    TH.grid_only(a, "x"); TH.panel(a, "A", f"genes within ±{WIN // 1000} kb (1001T rosettes; {len(cc)} carriers vs {len(rr)})", y=1.02)
    b = fig.add_subplot(gs[0, 1]); pos_x = 0
    for g in flank:
        for j, (grp, col) in enumerate([(rr, TH.FAINT), (cc, TH.ACCENT)]):
            v = L[g].reindex(grp).dropna().to_numpy()
            b.boxplot(v, positions=[pos_x + j], widths=0.6, showfliers=False, medianprops=dict(color="k"))
            b.scatter(np.full(len(v), pos_x + j) + np.random.default_rng(0).uniform(-0.18, 0.18, len(v)), v, s=9, color=col,
                      alpha=0.8, zorder=3)
        r_ = E[E.gene == g]
        fe = float((X[g] > 0).mean())
        txt = (f"{SYM.get(g) or g}\np={float(r_.p.iloc[0]):.2g}" if len(r_)
               else f"{SYM.get(g) or g}\nsilent in rosettes\n(expressed in {fe:.0%})")
        b.annotate(txt, (pos_x + 0.5, 1.0), xycoords=("data", "axes fraction"), ha="center", va="bottom", fontsize=8)
        pos_x += 3
    b.set_xticks([k + j for k in range(0, pos_x, 3) for j in (0, 1)])
    b.set_xticklabels(["non-carriers", "carriers"] * len(flank), fontsize=7.5, rotation=30)
    b.set_ylabel("log2(CPM + 1)"); TH.grid_only(b, "y"); TH.panel(b, "B", "gene containing the variant, and its flanking genes", y=1.16)
    for e in ("png", "pdf"): lib.save_unlinked(fig, f"{folder}/neighbour_expression.{e}", dpi=170, bbox_inches="tight")
    print("figure ->", f"{folder}/neighbour_expression.png")


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 50_000)
