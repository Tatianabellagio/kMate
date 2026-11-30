"""Chapter 3 defense slides, the bridge into the GEA examples: the SV-event Manhattan on climate PC1 at slide size, without the
paper's zoom panels (notebooks/figure_gea_pc1_zoom.py draws the full version; its data, zoom list and gene names are reused here).
    KMATE_PANEL=arch3v2 python defense_slides/make_gea_manhattan_slides.py     (compute node, env kmate, ~1 min)
Frames (defense_slides/geas/):
  manhattan_pc1_1   every tested SV event, significant ones in red, SV Bonferroni line
  manhattan_pc1_2   adds the names of the five zoomed loci (the examples)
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

TOPIC = "geas"


def main():
    sv = pd.read_csv(f"{Z.E.TILE}/lfmm_sv_gen9_{Z.AXIS}.csv", usecols=["chrom", "pos", "ref_len", "alt_len", "pval", "unit"])
    sv["nlp"] = -np.log10(sv.pval.clip(lower=1e-300))
    assert sv.unit.is_unique
    bs = -np.log10(0.05 / len(sv))
    sv["x"] = (sv.chrom.map(Z.OFF) + sv.pos) / 1e6
    hits = sv[sv.nlp >= bs]
    GN, SYM = Z.gene_models(), Z.load_symbols()
    names = {}
    for u, _ in Z.ZOOM.values():
        r = sv[sv.unit == u].iloc[0]; assert r.nlp >= bs
        names[u] = Z.HEAD[u][2] if u in Z.HEAD else (lambda g: SYM.get(g, g))(Z.where(r, GN, SYM)[1][0])
    print(f"{Z.AXIS}: {len(sv):,} SV events tested, Bonferroni -log10 p {bs:.2f}, {len(hits)} significant; named {sorted(names.values())}")

    for step in (1, 2):
        fig = plt.figure(figsize=(12, 4.8)); m = fig.add_axes([0.08, 0.14, 0.9, 0.78])
        for i, ch in enumerate(Z.CHROM_LEN):
            v = sv[(sv.chrom == ch) & (sv.nlp < bs)]
            m.scatter(v.x, v.nlp, s=5, c=Z.GREY[i % 2], lw=0, rasterized=True, zorder=2)
        m.scatter(hits.x, hits.nlp, s=28, c=Z.C_HIT, lw=0, zorder=3)
        m.axhline(bs, color=Z.C_HIT, lw=1.2, ls=(0, (3, 2)), zorder=1)
        m.text(Z.GENOME / 1e6, bs + 0.15, "Bonferroni", color=Z.C_HIT, fontsize=13, ha="right", va="bottom")
        if step == 2:
            for u, nm in names.items():
                r = sv[sv.unit == u].iloc[0]
                m.scatter([r.x], [r.nlp], s=90, marker="D", color=Z.C_LEAD, edgecolor="black", lw=0.7, zorder=5)
                m.text(r.x, r.nlp + 0.45, nm, ha="center", va="bottom", fontsize=15, fontstyle="italic", color=Z.C_LEAD, zorder=6)
        m.set_xlim(0, Z.GENOME / 1e6); m.set_ylim(0, max(sv.nlp.max() * 1.18, bs))
        m.set_xticks([(Z.OFF[c] + Z.CHROM_LEN[c] / 2) / 1e6 for c in Z.CHROM_LEN]); m.set_xticklabels([f"Chr {c[3:]}" for c in Z.CHROM_LEN], fontsize=15)
        m.tick_params(axis="x", length=0); m.tick_params(axis="y", labelsize=14)
        for c in list(Z.CHROM_LEN)[1:]:
            m.axvline(Z.OFF[c] / 1e6, color="0.88", lw=0.8, zorder=0)
        m.set_ylabel("–log10 $p$, SV events", fontsize=17)
        m.text(0.995, 0.98, "Climate PC1", transform=m.transAxes, va="top", ha="right", fontsize=15, color="0.3")
        m.grid(False)
        S.save(fig, TOPIC, f"manhattan_pc1_{step}")


if __name__ == "__main__":
    main()
