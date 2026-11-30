"""Chapter 3 defense slides, does a SNP see the SV? The SV-event Manhattan on climate PC1 (as atlas_pc1_sv) with four zoomed loci
above it, three cases: AGL100, linked SNPs (r2 1) that stay below the SNP Bonferroni line (the SNP scan tests ~80x more markers);
PKP3 and AT1G52180, tagged by SNPs that are significant themselves; PGIP1, no linked SNP in the window (best r2 0.08 within
15 kb). The r2 shown is the best SNP in the zoom window. Zoom data come from the
paper's figure_gea_pc1_zoom.py (zoom_data: every tested SNP / short variant / SV in the window with r2 to the event's carrier
split, its own LFMM p); only the drawing is at slide size here.
    KMATE_PANEL=arch3v2 python defense_slides/make_gea_tagging_slides.py     (compute node, env kmate, a few minutes)
Frames (defense_slides/geas/):
  sv_snp_tag_1   Manhattan + AGL100 (linked, SNPs below their line)
  sv_snp_tag_2   adds PKP3 and AT1G52180 (tagged)
  sv_snp_tag_3   adds PGIP1 (not tagged)
"""
import importlib.util
import os
import sys

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import slide_style as S  # noqa: E402

spec = importlib.util.spec_from_file_location("zoom_pc1", f"{S.G}/notebooks/figure_gea_pc1_zoom.py")
Z = importlib.util.module_from_spec(spec); spec.loader.exec_module(Z)
lib = Z.lib

TOPIC = "geas"
GREEN = ("#66A86B", "#9CCB9F"); C_SVHIT, C_LEAD = "#1B5E20", "#B71C1C"
# (symbol, SV unit, name on the gene track, the case, the build frame it appears in)
LOCI = [("AGL100", 559877, "AGL100", "linked SNPs, below\ntheir threshold", 1), ("PKP3", 556065, "PKP3", "tagged by\nsignificant SNPs", 2),
        ("AT1G52180", 552990, "AT1G52180 aquaporin-like", "tagged by\nsignificant SNPs", 2), ("PGIP1", 2108000, "PGIP1", "no linked SNP", 3)]
HALF = 15000


def zoom(fig, rect, row, d, bs, bn, GN, SYM, key, name, verdict):
    x, y, w, h = rect
    t = fig.add_axes([x, y + h + 0.005, w, 0.05])          # gene track: the candidate gene red and named, the others grey
    g = GN[(GN.chrom == row.chrom) & (GN.end > d["lo"]) & (GN.start < d["hi"])]
    for q in g.itertuples():
        main = SYM.get(q.gene, q.gene) == key
        t.plot([max(q.start, d["lo"]), min(q.end, d["hi"])], [0, 0], color=C_LEAD if main else "0.65", lw=5, solid_capstyle="butt")
        if main: t.text((max(q.start, d["lo"]) + min(q.end, d["hi"])) / 2, 0.45, name, ha="center", va="bottom", fontsize=14,
                        fontstyle="italic", color=C_LEAD, clip_on=False)
    t.set_xlim(d["lo"], d["hi"]); t.set_ylim(-0.6, 1.6); t.axis("off")
    a = fig.add_axes(rect)
    for k in ("S", "si"):
        q = d[k].sort_values("r2", na_position="first")
        a.scatter(q.pos, q.nlp, s=18, c=[Z.LD(Z.NORM(v)) if np.isfinite(v) else "white" for v in q.r2], edgecolors="0.45", lw=0.3, zorder=2)
    a.scatter(d["hollow"].pos, d["hollow"].nlp, s=15, facecolors="white", edgecolors="0.6", lw=0.5, zorder=1)
    a.scatter(d["sv"].pos, d["sv"].nlp, s=50, marker="D", c=[Z.LD(Z.NORM(v)) if np.isfinite(v) else "white" for v in d["sv"].r2],
              edgecolors="0.25", lw=0.5, zorder=3)
    a.scatter([row.pos], [row.nlp], s=170, marker="D", color=C_LEAD, edgecolors="black", lw=0.8, zorder=5)
    a.axhline(bs, color=C_SVHIT, lw=1.1, ls=(0, (3, 2)), zorder=0)
    a.axhline(bn, color="0.3", lw=1.1, ls=(0, (1, 1.5)), zorder=0)
    a.set_xlim(d["lo"], d["hi"]); a.set_ylim(0, 9.5); a.set_yticks([0, 3, 6, 9])
    a.set_xticks([]); a.tick_params(axis="y", labelsize=12)
    a.spines["bottom"].set_visible(False)
    x1 = d["hi"] - (d["hi"] - d["lo"]) * 0.03
    a.plot([x1 - 10000, x1], [0.97, 0.97], color="black", lw=1.4, transform=a.get_xaxis_transform(), clip_on=False)   # scale bar top right
    a.text(x1 - 5000, 0.94, "10 kb", transform=a.get_xaxis_transform(), ha="center", va="top", fontsize=12)
    if verdict is None: return a                            # the case text is optional (make_gea_pair_slides.py)
    r2 = d["S"].r2.max()
    a.text(0.0, -0.07, verdict, transform=a.transAxes, ha="left", va="top", fontsize=14, color=C_LEAD, linespacing=1.0)
    a.text(0.0, -0.33 if "\n" in verdict else -0.2, f"best SNP r² {r2:.2f}", transform=a.transAxes, ha="left", va="top", fontsize=12, color="0.35")
    return a


def main():
    T = lib.GEA_TILE
    sv = pd.read_csv(f"{T}/lfmm_sv_gen9_{Z.AXIS}.csv", usecols=["chrom", "pos", "ref_len", "alt_len", "pval", "unit"])
    si = pd.read_csv(f"{T}/lfmm_smallindel_gen9_{Z.AXIS}.csv", usecols=["chrom", "pos", "ref_len", "alt_len", "pval", "unit"])
    snp_n = sum(1 for _ in open(f"{T}/lfmm_snp_gen9_{Z.AXIS}.csv")) - 1
    for d in (sv, si): d["nlp"] = -np.log10(d.pval.clip(lower=1e-300))
    bs, bn = -np.log10(0.05 / len(sv)), -np.log10(0.05 / snp_n)
    sv["x"] = (sv.chrom.map(Z.OFF) + sv.pos) / 1e6
    V = pd.read_csv(f"{lib.V2_LIST}/v2_layer_snp_visibility.csv").set_index("unit")
    GN, SYM = Z.gene_models(), Z.load_symbols()
    Dz = {}
    for k, u, *_ in LOCI:
        row = sv[sv.unit == u].iloc[0]; assert row.nlp >= bs
        d = Z.zoom_data(row, HALF, sv, si)
        tag = d["S"][d["S"].r2 >= 0.8]
        print(f"{k}: SV -log10 p {row.nlp:.2f}; SNP Bonferroni {bn:.2f}; window max SNP r2 {d['S'].r2.max():.3f}; SNPs r2>=0.8: {len(tag)}, "
              f"their best -log10 p {tag.nlp.max() if len(tag) else float('nan'):.2f}; table best_r2_snp {V.loc[u, 'best_r2_snp']:.3f} "
              f"(short-read {V.loc[u, 'best_r2_shortread']:.3f}); SNP cosignal within 2 kb {V.loc[u, 'snp_cosig_2kb']}")
        Dz[k] = (row, d)
    if "--numbers" in sys.argv: return
    assert max(r.nlp for r, _ in Dz.values()) < 9.5 and all(d["S"].nlp.max() < 9.5 for _, d in Dz.values()), "raise the zoom ylim"
    rects = [(0.07 + j * 0.235, 0.58, 0.19, 0.22) for j in range(4)]
    for step in (1, 2, 3):
        fig = S.frame()
        m = fig.add_axes([0.07, 0.07, 0.91, 0.27])            # Manhattan, SV events only
        for i, ch in enumerate(Z.CHROM_LEN):
            v = sv[(sv.chrom == ch) & (sv.nlp < bs)]
            m.scatter(v.x, v.nlp, s=6, c=GREEN[i % 2], lw=0, rasterized=True, zorder=1)
        h = sv[sv.nlp >= bs]; m.scatter(h.x, h.nlp, s=26, c=C_SVHIT, edgecolor="white", lw=0.4, zorder=3)
        m.axhline(bs, color=C_SVHIT, lw=0.9, ls=(0, (3, 2)), zorder=2)
        m.set_xlim(0, Z.GENOME / 1e6); m.set_ylim(0, 9.5); m.set_yticks([0, 3, 6, 9])
        m.set_xticks([(Z.OFF[c] + Z.CHROM_LEN[c] / 2) / 1e6 for c in Z.CHROM_LEN]); m.set_xticklabels([c[3:] for c in Z.CHROM_LEN], fontsize=13)
        m.tick_params(axis="x", length=0, pad=1); m.tick_params(axis="y", labelsize=12)
        for sp in ("left", "bottom"): m.spines[sp].set_visible(False)
        m.set_ylabel("SV events\n–log10 $p$", fontsize=14)
        for j, (k, u, name, verdict, fr) in enumerate(LOCI):
            if fr > step: continue
            row, d = Dz[k]
            zoom(fig, rects[j], row, d, bs, bn, GN, SYM, k, name, verdict)
            m.scatter([row.x], [row.nlp], s=90, facecolor="none", edgecolor=C_LEAD, lw=1.5, zorder=5)
            p0 = fig.transFigure.inverted().transform(m.transData.transform((row.x, row.nlp)))
            x, y, w, _ = rects[j]                                   # dashed grey line: peak -> under the zoom's case text
            fig.add_artist(plt.Line2D([p0[0], x + w * 0.5], [p0[1] + 0.012, y - 0.125], color="0.6", lw=0.9, ls=(0, (2, 2))))
        fig.text(0.035, 0.69, "–log10 $p$", rotation=90, ha="center", va="center", fontsize=14)   # zoom axis label, once, at the left
        # legend and r2 scale inside the Manhattan, above chromosomes 2-4 where no peak reaches (the connectors pass higher)
        fig.add_artist(plt.Line2D([0.4, 0.43], [0.315, 0.315], color=C_SVHIT, lw=1.1, ls=(0, (3, 2))))
        fig.text(0.435, 0.315, "SV threshold", va="center", fontsize=12, color=C_SVHIT)
        fig.add_artist(plt.Line2D([0.4, 0.43], [0.29, 0.29], color="0.3", lw=1.1, ls=(0, (1, 1.5))))
        fig.text(0.435, 0.29, "SNP threshold (zooms)", va="center", fontsize=12, color="0.3")
        cb = fig.add_axes([0.66, 0.305, 0.09, 0.016])
        cb.imshow(np.linspace(0, 1, 100)[None, :], aspect="auto", cmap=Z.LD, extent=(0, 1, 0, 1)); cb.set_yticks([])
        cb.set_xticks([0, 1]); cb.tick_params(labelsize=11, length=0, pad=1)
        cb.text(-0.05, 0.5, "r² with the SV", transform=cb.transAxes, ha="right", va="center", fontsize=12)
        S.save(fig, TOPIC, f"sv_snp_tag_{step}")


if __name__ == "__main__":
    main()
