"""Chapter 3 defense slide, the CRK cluster simplified (replaces cluster_evidence_1/2 on the slides): the cluster's genes as arrows
with the significant SV events, and a genes x haplotype heatmap of 1001T rosette expression, carriers against non-carriers.
Two SV haplotypes (013_CRK_cluster/sv_carrier_overlap.csv): haplotype 1 = event 1 (CRK10 +4.9 kb insertion), carried by no founder
that carries 2-5; haplotype 2 = events 2-5 (r2 0.95-1.0 between them), shown by event 5 as the cluster sheet does.
Numbers from 013_CRK_cluster/expr_by_sv.csv (crk_cluster scripts: log2 median difference, carriers vs non-carriers, and the
lineage-controlled p_emp of carrier_expression_test.py); a cell is starred at p_emp < 0.05.
    KMATE_PANEL=arch3v2 python defense_slides/make_crk_slides.py     (env basic or kmate, seconds)
Frames (defense_slides/examples/CRK/):
  CRK_expr_1   cluster + haplotype 1's event and expression row
  CRK_expr_2   adds haplotype 2's events and row
"""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow, Polygon
from matplotlib.colors import TwoSlopeNorm

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import slide_style as S  # noqa: E402
sys.path.insert(0, S.G)
import lib  # noqa: E402

FOLD = f"{S.G}/genes/top_candidates/top_top_candidates/013_CRK_cluster"
TOPIC = "examples/CRK"
HAP = [(1, "haplotype 1", "#1B8A7A"), (5, "haplotype 2", "#E07B00")]      # (event shown, row name, colour)
EV_HAP = {1: 0, 2: 1, 3: 1, 4: 1, 5: 1}                                     # event -> haplotype index
CMAP = plt.cm.RdBu_r


def main():
    E = pd.read_csv(f"{FOLD}/expr_by_sv.csv")
    V = pd.read_csv(f"{FOLD}/sig_svs.csv")
    ov = pd.read_csv(f"{FOLD}/sv_carrier_overlap.csv").set_index("sv_a")
    assert ov.loc[1, ["2", "3", "4", "5"]].max() == 0 and ov.loc[2:5, ["2", "3", "4", "5"]].values.min() >= 0.95, "haplotypes changed"
    GN = lib.load_genes()
    genes = E.drop_duplicates("gene")[["gene", "symbol"]]
    G = GN[GN.gene.isin(genes.gene)].merge(genes, on="gene").sort_values("start").reset_index(drop=True)
    assert len(G) == len(genes), "a gene of expr_by_sv.csv is missing from the annotation"
    lo, hi = G.start.min() - 1500, G.end.max() + 1500
    print(G[["gene", "symbol", "start", "end", "strand"]].to_string(index=False))
    for step in (1, 2):
        fig = S.frame()
        t = fig.add_axes([0.15, 0.6, 0.8, 0.22])               # the cluster, Col-0 coordinates
        t.plot([lo, hi], [0, 0], color="0.75", lw=1, zorder=0)
        for i, g in G.iterrows():
            L = g.end - g.start
            x0, w = (g.start, L) if g.strand == "+" else (g.end, -L)
            t.add_patch(FancyArrow(x0, 0, w, 0, width=0.22, head_width=0.36, head_length=min(500, L / 3), length_includes_head=True,
                                   color="0.55", lw=0, zorder=2))
        for v in V.itertuples():
            ev = int(v.label[2]); h = EV_HAP[ev]
            if h + 1 > step: continue
            col = HAP[h][2]; n = int(v.alt_len - v.ref_len)
            t.add_patch(Polygon([[v.pos - 350, 0.85], [v.pos + 350, 0.85], [v.pos, 0.3]], color=col, zorder=4))
            sz = f"+{n / 1000:.1f} kb" if n >= 1000 else (f"+{n} bp" if n > 0 else f"–{-n} bp")
            if h == 0: t.text(v.pos, 0.95, sz, ha="center", va="bottom", fontsize=13, color=col)
        if step >= 2:                                           # haplotype 2: four small events, one label over the group
            v2 = V[V.label.str[2].astype(int).map(EV_HAP) == 1]
            sizes = ", ".join(f"{int(n):+d}".replace("-", "–") for n in (v2.alt_len - v2.ref_len))
            t.text(v2.pos.mean(), 0.95, f"{sizes} bp", ha="center", va="bottom", fontsize=13, color=HAP[1][2])
        t.set_xlim(lo, hi); t.set_ylim(-1.0, 1.9); t.axis("off")
        t.plot([lo, lo + 10000], [1.6, 1.6], color="black", lw=1.4); t.text(lo + 5000, 1.5, "10 kb", ha="center", va="top", fontsize=12)
        h_ = fig.add_axes([0.15, 0.2, 0.8, 0.28])               # genes x haplotype heatmap, columns in genome order
        M = np.full((2, len(G)), np.nan); P = np.full((2, len(G)), np.nan)
        for r, (ev, _, _) in enumerate(HAP):
            if r + 1 > step: continue
            q = E[E.sv == ev].set_index("gene")
            M[r] = q.loc[G.gene, "log2_diff"].values; P[r] = q.loc[G.gene, "p_emp"].values
        norm = TwoSlopeNorm(0, -2.7, 2.7)
        assert np.nanmax(np.abs(M)) <= 2.7
        h_.imshow(np.ma.masked_invalid(M), cmap=CMAP, norm=norm, aspect="auto")
        for r in range(2):
            for j in range(len(G)):
                if np.isfinite(M[r, j]):
                    txt = f"{2 ** M[r, j]:.1f}×" + ("*" if P[r, j] < 0.05 else "")
                    h_.text(j, r, txt, ha="center", va="center", fontsize=14, color="white" if abs(M[r, j]) > 1.3 else "0.15")
        h_.set_xticks(range(len(G))); h_.set_xticklabels(G.symbol, fontsize=13, fontstyle="italic")
        h_.set_yticks([0, 1]); h_.set_yticklabels([f"{n}\n{int(E[E.sv == ev].n_car.iloc[0])} founders" for ev, n, _ in HAP], fontsize=14)
        for tl, (_, _, c) in zip(h_.get_yticklabels(), HAP): tl.set_color(c)
        h_.tick_params(length=0); [s.set_visible(False) for s in h_.spines.values()]
        for j in range(len(G) + 1): h_.axvline(j - 0.5, color="white", lw=2)
        h_.axhline(0.5, color="white", lw=2)
        # each heatmap column joined to its gene above
        for j, g in G.iterrows():
            p_top = fig.transFigure.inverted().transform(t.transData.transform(((g.start + g.end) / 2, -0.3)))
            p_bot = fig.transFigure.inverted().transform(h_.transData.transform((j, -0.5)))
            fig.add_artist(plt.Line2D([p_top[0], p_bot[0]], [p_top[1], p_bot[1] + 0.012], color="0.8", lw=0.8))
        cb = fig.add_axes([0.72, 0.1, 0.18, 0.02])
        cb.imshow(np.linspace(-2.7, 2.7, 100)[None, :], cmap=CMAP, norm=norm, aspect="auto", extent=(-2.7, 2.7, 0, 1))
        cb.set_yticks([]); cb.set_xticks([-2, 0, 2]); cb.set_xticklabels(["0.25×", "1×", "4×"], fontsize=12); cb.tick_params(length=0)
        cb.text(-0.04, 0.5, "expression, carriers / non-carriers", transform=cb.transAxes, ha="right", va="center", fontsize=13)
        fig.text(0.15, 0.1, "* lineage-controlled p < 0.05", fontsize=12, color="0.35", va="center")
        S.save(fig, TOPIC, f"CRK_expr_{step}")


if __name__ == "__main__":
    main()
