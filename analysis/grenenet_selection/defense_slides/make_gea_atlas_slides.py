"""Chapter 3 defense slides, the GEA atlas before the examples: Manhattan on climate PC1 (cold and wet to warm and dry; the
least inflated axis, lambda 1.9 against 2.4-3.2 on bio1, bio15 and PC3), one panel in the style of paper Figure 1E, the two
classes overlaid: short variants (<= 50 bp) in grey underneath, SV events in green on top, each class with its own Bonferroni
line (the GEA's per-class test). Example genes are placed at their most significant PC1 variant among the units the v2
candidate list assigns them (lib.V2_LIST/v2_candidate_list.csv). The ABA-pathway genes are significant on other axes
(bio15, PC3), so they are named in a side list, not placed.
    KMATE_PANEL=arch3v2 python defense_slides/make_gea_atlas_slides.py     (compute node, env kmate, ~1 min)
Frames (defense_slides/geas/):
  atlas_pc1_1   every tested variant, significant ones coloured
  atlas_pc1_2   adds the ABA-pathway genes found on other axes, as a list
  atlas_pc1_3   adds the examples on PC1: PKP3 (the top SV peak) and AT1G52180
  atlas_pc1_sv_1..3   the same axis, SV events only: all; + three known genes (grey); + the two examples (red). Each
                      label carries the SV's size, from the GEA table's REF/ALT lengths
"""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import slide_style as S  # noqa: E402
sys.path.insert(0, S.G)
import lib  # noqa: E402

TOPIC, AXIS, AXIS_LABEL = "geas", "pc1", "Climate PC1, cold and wet → warm and dry"
CHROM_LEN = {"Chr1": 30427671, "Chr2": 19698289, "Chr3": 23459830, "Chr4": 18585056, "Chr5": 26975502}
OFF = dict(zip(CHROM_LEN, np.cumsum([0] + list(CHROM_LEN.values())[:-1])))
GENOME = sum(CHROM_LEN.values())
GREY = ("0.74", "0.83")                                     # short variants, alternating chromosomes
GREEN = ("#66A86B", "#9CCB9F")                              # SV events, alternating chromosomes
C_SVHIT, C_SHHIT = "#1B5E20", "0.42"                         # significant SV events / short variants
C_RING, C_EX = "#B71C1C", "#B71C1C"                          # open circle on labelled variants; example names
EXAMPLES = {"PKP3": "PKP3", "AT1G52180": "AT1G52180\n(aquaporin-like)"}
# label lanes above the point cloud, set by eye on the frame: (x shift in Mb, label height in -log10 p)
POS = {"PKP3": (-4, 12), "AT1G52180": (6, 12)}
# ABA-pathway genes among the candidates, by the axis they are significant on (all short variants); named, not placed
ABA_LIST = [("Summer heat (PC3)", "ABI5, ABA4"), ("Precipitation seasonality (bio15)", "PYL6, CPK32, AFP2, CYP707A4, GORK")]
# SV-only frames: (label, x shift in Mb, label height in -log10 p)
SV_KNOWN = {"PLDZETA1": ("PLDζ1", 0, 9.3), "NAI1": ("NAI1", 0, 9.3), "PGIP1": ("PGIP1", 0, 9.3)}
SV_EX = {"PKP3": ("PKP3", -5, 9.9), "AT1G52180": ("AT1G52180\naquaporin-like", 4, 9.9)}
YMAX, FLOOR = 14, 2.0   # -log10 p below the floor not drawn, both classes (a solid band at slide size; 650k short variants)


def load(cls):
    d = pd.read_csv(f"{lib.GEA_TILE}/lfmm_{cls}_gen9_{AXIS}.csv", usecols=["chrom", "pos", "pval", "unit"])
    assert d.unit.is_unique
    d["nlp"] = -np.log10(d.pval.clip(lower=1e-300)); d["x"] = (d.chrom.map(OFF) + d.pos) / 1e6
    return d, -np.log10(0.05 / len(d))


def place(D, L, syms):
    """each symbol at its most significant variant on AXIS among its candidate-list units: (cls, row); must be significant"""
    out = {}
    for s in syms:
        r = L[L.symbol == s]
        assert len(r) == 1, f"{s}: {len(r)} rows in the candidate list"
        units = {int(u) for u in str(r.units.iloc[0]).replace(";", ",").split(",") if u.strip().isdigit()}
        best = None
        for cls, (d, bs) in D.items():
            q = d[d.unit.isin(units) & (d.nlp >= bs)]
            if len(q) and (best is None or q.nlp.max() / bs > best[1].nlp / D[best[0]][1]):
                best = (cls, q.loc[q.nlp.idxmax()])
        assert best is not None, f"{s}: not significant on {AXIS}"
        out[s] = best
    return out


def lab(m, r, s, col, text):
    dx, y = POS[s]
    m.scatter([r.x], [r.nlp], s=80, facecolor="none", edgecolor=C_RING, lw=1.5, zorder=7)
    m.plot([r.x, r.x + dx], [r.nlp + 0.25, y - 0.15], color="0.35", lw=0.7, zorder=6)
    m.text(r.x + dx, y, text, ha="center", va="bottom", fontsize=16, color=col, linespacing=0.95, zorder=8)


def main():
    D = {c: load(c) for c in ("sv", "smallindel")}
    for c, (d, bs) in D.items():
        print(f"{AXIS} {c}: {len(d):,} tested, Bonferroni -log10 p {bs:.2f}, {(d.nlp >= bs).sum()} significant")
    L = pd.read_csv(f"{lib.V2_LIST}/v2_candidate_list.csv", usecols=["symbol", "units"])
    PE = place(D, L, EXAMPLES)
    for s, (c, r) in PE.items():
        print(f"  {s}: {c} {r.chrom}:{r.pos:,} -log10 p {r.nlp:.2f}")
    (sv, bsv), (sh, bsh) = D["sv"], D["smallindel"]
    assert max(sv.nlp.max(), sh.nlp.max()) < min(y for _, y in POS.values()) - 0.8, "a point would reach the label lanes"
    for step in (1, 2, 3):
        fig = S.frame(); m = fig.add_axes([0.07, 0.1, 0.91, 0.76])
        for i, ch in enumerate(CHROM_LEN):                  # short variants underneath
            v = sh[(sh.chrom == ch) & (sh.nlp < bsh) & (sh.nlp > FLOOR)]
            m.scatter(v.x, v.nlp, s=4, c=GREY[i % 2], lw=0, rasterized=True, zorder=1)
        h = sh[sh.nlp >= bsh]; m.scatter(h.x, h.nlp, s=12, c=C_SHHIT, lw=0, zorder=2)
        for i, ch in enumerate(CHROM_LEN):                  # SV events on top
            v = sv[(sv.chrom == ch) & (sv.nlp < bsv) & (sv.nlp > FLOOR)]
            m.scatter(v.x, v.nlp, s=8, c=GREEN[i % 2], lw=0, rasterized=True, zorder=3)
        h = sv[sv.nlp >= bsv]; m.scatter(h.x, h.nlp, s=36, c=C_SVHIT, edgecolor="white", lw=0.4, zorder=4)
        m.axhline(bsv, color=C_SVHIT, lw=0.9, ls=(0, (3, 2)), zorder=5)
        m.axhline(bsh, color="0.3", lw=0.9, ls=(0, (3, 2)), zorder=5)
        tk = [3, 6, 9, 12]
        for y in tk: m.axhline(y, color="0.93", lw=0.7, zorder=0)
        m.set_yticks(tk); m.set_xlim(0, GENOME / 1e6); m.set_ylim(FLOOR, YMAX)
        m.set_xticks([(OFF[c] + CHROM_LEN[c] / 2) / 1e6 for c in CHROM_LEN]); m.set_xticklabels([c[3:] for c in CHROM_LEN], fontsize=15)
        m.tick_params(axis="x", length=0); m.tick_params(axis="y", labelsize=14)
        for sp in ("left", "bottom"): m.spines[sp].set_visible(False)
        m.set_ylabel("–log10 $p$", fontsize=16); m.set_xlabel("Chromosome", fontsize=16)
        m.text(0.0, 1.0, AXIS_LABEL, transform=m.transAxes, ha="left", va="bottom", fontsize=16, fontstyle="italic", color="0.3")
        m.legend(handles=[plt.Line2D([], [], marker="o", ls="", color=C_SVHIT, ms=8, label="SV events"),
                          plt.Line2D([], [], marker="o", ls="", color=C_SHHIT, ms=8, label="short variants")],
                 loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=2, fontsize=15, handletextpad=0.2, columnspacing=1.4, borderaxespad=0.2)
        if step >= 2:                                       # ABA genes from other axes: a list in the empty top right
            y = 0.97
            m.text(0.995, y, "ABA pathway, other climate axes", transform=m.transAxes, ha="right", va="top", fontsize=15, color="0.2")
            for ax_lab, genes in ABA_LIST:
                y -= 0.075
                m.text(0.995, y, genes, transform=m.transAxes, ha="right", va="top", fontsize=15, fontstyle="italic", color="0.2")
                m.text(0.995, y - 0.05, ax_lab, transform=m.transAxes, ha="right", va="top", fontsize=13, color="0.45")
                y -= 0.05
        if step >= 3:
            for s, (c, r) in PE.items():
                lab(m, r, s, C_EX, EXAMPLES[s])
        S.save(fig, TOPIC, f"atlas_{AXIS}_{step}")


def size_txt(r):
    n = int(r.alt_len - r.ref_len)
    sz = f"{abs(n) / 1000:.1f} kb" if abs(n) >= 1000 else f"{abs(n)} bp"
    return f"{sz} {'insertion' if n > 0 else 'deletion'}"


def sv_only():
    d, bs = load("sv")
    full = pd.read_csv(f"{lib.GEA_TILE}/lfmm_sv_gen9_{AXIS}.csv", usecols=["unit", "ref_len", "alt_len"]).set_index("unit")
    L = pd.read_csv(f"{lib.V2_LIST}/v2_candidate_list.csv", usecols=["symbol", "units"])
    P = {k: v[1] for k, v in place({"sv": (d, bs)}, L, list(SV_KNOWN) + list(SV_EX)).items()}
    for k, r in P.items():
        print(f"  {k}: {r.chrom}:{r.pos:,} -log10 p {r.nlp:.2f}, {size_txt(full.loc[r.unit])}")
    assert d.nlp.max() < min(y for _, _, y in {**SV_KNOWN, **SV_EX}.values()) - 0.6, "a point would reach the label lanes"
    for step in (1, 2, 3):
        fig = S.frame(); m = fig.add_axes([0.07, 0.1, 0.91, 0.76])
        for i, ch in enumerate(CHROM_LEN):
            v = d[(d.chrom == ch) & (d.nlp < bs)]
            m.scatter(v.x, v.nlp, s=12, c=GREEN[i % 2], lw=0, rasterized=True, zorder=1)
        h = d[d.nlp >= bs]; m.scatter(h.x, h.nlp, s=55, c=C_SVHIT, edgecolor="white", lw=0.5, zorder=3)
        m.axhline(bs, color=C_SVHIT, lw=0.9, ls=(0, (3, 2)), zorder=2)
        tk = [2, 4, 6, 8]
        for y in tk: m.axhline(y, color="0.93", lw=0.7, zorder=0)
        m.set_yticks(tk); m.set_xlim(0, GENOME / 1e6); m.set_ylim(0, 12)
        m.set_xticks([(OFF[c] + CHROM_LEN[c] / 2) / 1e6 for c in CHROM_LEN]); m.set_xticklabels([c[3:] for c in CHROM_LEN], fontsize=15)
        m.tick_params(axis="x", length=0); m.tick_params(axis="y", labelsize=14)
        for sp in ("left", "bottom"): m.spines[sp].set_visible(False)
        m.set_ylabel("–log10 $p$, SV events", fontsize=16); m.set_xlabel("Chromosome", fontsize=16)
        m.text(0.0, 1.0, AXIS_LABEL, transform=m.transAxes, ha="left", va="bottom", fontsize=16, fontstyle="italic", color="0.3")
        for grp, col, it, on in ((SV_KNOWN, "0.25", True, step >= 2), (SV_EX, C_EX, False, step >= 3)):
            if not on: continue
            for k, (txt, dx, y) in grp.items():
                r = P[k]
                m.scatter([r.x], [r.nlp], s=95, facecolor="none", edgecolor=C_RING, lw=1.5, zorder=7)
                m.plot([r.x, r.x + dx], [r.nlp + 0.2, y - 0.1], color="0.35", lw=0.7, zorder=6)
                m.text(r.x + dx, y + 0.42, txt, ha="center", va="bottom", fontsize=16, color=col, fontstyle="italic" if it else "normal", linespacing=0.95, zorder=8)
                m.text(r.x + dx, y, size_txt(full.loc[r.unit]), ha="center", va="bottom", fontsize=13, color="0.4", zorder=8)
        S.save(fig, TOPIC, f"atlas_{AXIS}_sv_{step}")


if __name__ == "__main__":
    main()
    sv_only()
