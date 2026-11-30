#!/usr/bin/env python
"""Render the three talk figures for any candidate: ribbon, zoomed locus, ATAC slide.

The dossier figures (grid / locus / atac / expr) are built by their own scripts with their
own configs. These three are the slide versions agreed for GPX6 and then wanted for every
new candidate, and hand-writing each JSON config is where the allele mistakes come from
(memory `panel-multiallelic-pos-key-trap`). This resolves everything from the tables:

  variant        the gene's representative row in evidence_matrix.csv -- most lines, then
                 strongest garden gradient -- carrying its resolved `store_row`, so the
                 figure can never be drawn on a same-length collider
  axis           that row's garden-level best axis (`best_axis`)
  gene span      lib.load_genes(), for the locus window
  track table    the gene is appended to functional_track_candidates.csv if absent, since
                 plot_atac.py reads its candidate list from there

Figures (slide set, always):
  <sym>__gridline        one row of panels along the climate axis (bins, default 5)
  <sym>_combined_zoom    locus figure, tighter window, compact canvas, no gene inset
  atac_locus_<sym>_slide functional tracks without the expression panel, compact

With --all, the dossier set too, for genes that never had one rendered:
  <sym>_garden_trajectories   one panel per garden
  <sym>_combined              locus figure at the full window
  atac_locus_<sym>            functional tracks with the cis-eQTL panel
  expr_<sym>                  carriers vs non-carriers with the lineage control. The variant
                              is appended to expression_test_variants.csv and
                              carrier_expression_test.py is re-run ONCE for the batch; a gene
                              silent in 1001T rosettes yields a figure that says so rather
                              than no figure at all.

Usage: python render_slide_figures.py SYM [SYM ...] [--all] [--pad-locus 2500]
                                      [--pad-atac 3000] [--bins 5] [--no-organize]
env: kmate (+ meme for FIMO). Compute node, ~5 min per gene.
"""
from __future__ import annotations
import os, sys, json, argparse, subprocess
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
GENES = os.path.dirname(HERE)
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))
import lib                                                        # noqa: E402

OUT = f"{HERE}/results"
DISS = f"{GENES}/dissection"
PY = sys.executable


def representative(sym):
    """The gene's row in the evidence matrix: most lines, then strongest gradient."""
    E = pd.read_csv(f"{OUT}/evidence_matrix.csv", low_memory=False)
    M = pd.read_csv(f"{OUT}/master_candidate_genes.csv", low_memory=False)[["gene", "symbol"]]
    gene = M.loc[M.symbol == sym, "gene"]
    gene = gene.iloc[0] if len(gene) else sym          # allow an AT id as the symbol
    d = E[E.target_gene == gene]
    if not len(d):
        raise SystemExit(f"{sym}: no variant in evidence_matrix.csv")
    r = d.sort_values(["n_lines", "pct_sel"], ascending=False).iloc[0]
    g = lib.load_genes()
    g = g[g.gene == gene]
    if not len(g):
        raise SystemExit(f"{sym}: {gene} not in the TAIR10 gene table")
    g = g.iloc[0]
    size = int(r.alt_len - r.ref_len)
    return dict(sym=sym, gene=gene, chrom=r.chrom, pos=int(r.pos), ref_len=int(r.ref_len),
                alt_len=int(r.alt_len), store_row=int(r.store_row), axis=r.best_axis,
                gstart=int(g.start), gend=int(g.end), size=size, mode=r["mode"],
                label=f"{abs(size)} bp {'insertion' if size > 0 else 'deletion'}")


def ensure_track_row(c):
    """plot_atac.py reads its candidate list from functional_track_candidates.csv."""
    f = f"{OUT}/functional_track_candidates.csv"
    F = pd.read_csv(f)
    hit = F[(F.symbol == c["sym"]) & (F.pos == c["pos"]) & (F.alt_len == c["alt_len"])]
    if len(hit):
        return
    row = dict(symbol=c["sym"], gene=c["gene"], chrom=c["chrom"], pos=c["pos"],
               ref_len=c["ref_len"], alt_len=c["alt_len"], axis=c["axis"])
    F = pd.concat([F[F.symbol != c["sym"]], pd.DataFrame([row])], ignore_index=True)
    F.to_csv(f, index=False)
    print(f"  + registered {c['sym']} in functional_track_candidates.csv")


def ensure_expr_row(c):
    """carrier_expression_test.py reads its variant list from expression_test_variants.csv."""
    f = f"{OUT}/expression_test_variants.csv"
    V = pd.read_csv(f)
    if len(V[(V.sym == c["sym"]) & (V.pos == c["pos"]) & (V.alt_len == c["alt_len"])]):
        return False
    row = {k: v for k, v in dict(chrom=c["chrom"], pos=c["pos"], ref_len=c["ref_len"],
                                 alt_len=c["alt_len"], gene=c["gene"], sym=c["sym"],
                                 src="slide_render", mode=c["mode"]).items() if k in V.columns}
    pd.concat([V[V.sym != c["sym"]], pd.DataFrame([row])],
              ignore_index=True).to_csv(f, index=False)
    print(f"  + registered {c['sym']} in expression_test_variants.csv")
    return True


def run(cmd, cwd):
    p = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    for line in (p.stdout + p.stderr).splitlines():
        if any(k in line for k in ("wrote", "Error", "Traceback", "LD-confirm", "window ")):
            print("   ", line.strip())
    if p.returncode:
        print(f"    !! exit {p.returncode}")
    return p.returncode


def main(syms, pad_locus, pad_atac, bins, organize, do_all):
    need_expr = []
    for sym in syms:
        c = representative(sym)
        print(f"\n=== {sym} ({c['gene']}) {c['chrom']}:{c['pos']:,} {c['label']}, axis {c['axis']}")
        ensure_track_row(c)
        if do_all:
            grid = dict(chrom=c["chrom"], pos=c["pos"], ref_len=c["ref_len"],
                        alt_len=c["alt_len"], store_row=c["store_row"], sym=sym,
                        label=c["label"], climate=c["axis"])
            run([PY, "plot_variant_garden_grid.py", json.dumps(grid)], DISS)
            full = dict(gene=c["gene"], sym=sym, chrom=c["chrom"], gstart=c["gstart"],
                        gend=c["gend"], vpos=c["pos"], ref_len=c["ref_len"],
                        alt_len=c["alt_len"], axis=c["axis"], pad=8000)
            run([PY, "plot_locus_combined.py", json.dumps(full)], DISS)
            run([PY, "plot_atac.py", sym, "--no-enrichment"], HERE)
            ensure_expr_row(c)                 # registers it if new; the figure is drawn either way
            need_expr.append(sym)
        ribbon = dict(chrom=c["chrom"], pos=c["pos"], ref_len=c["ref_len"], alt_len=c["alt_len"],
                      store_row=c["store_row"], sym=sym, label=c["label"],
                      climate=c["axis"], bins=bins)
        run([PY, "plot_variant_garden_ribbon.py", json.dumps(ribbon)], DISS)
        locus = dict(gene=c["gene"], sym=sym, chrom=c["chrom"], gstart=c["gstart"],
                     gend=c["gend"], vpos=c["pos"], ref_len=c["ref_len"],
                     alt_len=c["alt_len"], axis=c["axis"], pad=pad_locus,
                     compact=True, inset=False, suffix="_zoom")
        run([PY, "plot_locus_combined.py", json.dumps(locus)], DISS)
        run([PY, "plot_atac.py", sym, "--no-expr", "--compact", "--pad", str(pad_atac),
             "--no-vartag", "--suffix", "_slide", "--no-enrichment"], HERE)
    if need_expr:
        print(f"\n=== carrier expression test (whole table), then figures for "
              f"{', '.join(need_expr)}")
        run([PY, "carrier_expression_test.py"], HERE)
        run([PY, "plot_expression.py", *need_expr], HERE)
    if organize:
        print("\n=== relinking the figure tree")
        run([PY, "organize_figures.py"], HERE)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("syms", nargs="+")
    ap.add_argument("--pad-locus", type=int, default=2500)
    ap.add_argument("--pad-atac", type=int, default=3000)
    ap.add_argument("--bins", type=int, default=5)
    ap.add_argument("--no-organize", action="store_true")
    ap.add_argument("--all", action="store_true",
                    help="also render the dossier set (grid, full locus, atac, expression)")
    a = ap.parse_args()
    main(a.syms, a.pad_locus, a.pad_atac, a.bins, not a.no_organize, a.all)
