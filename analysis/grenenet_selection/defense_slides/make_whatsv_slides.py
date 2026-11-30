"""Chapter 3 defense slide, "what is a structural variant": a redraw of the NHGRI Talking Glossary illustration
"Structural Variation" (genome.gov/genetics-glossary/Structural-Variation; credit: Courtesy of the National Human Genome
Research Institute), with a SNP panel added in front (two copies that differ by one letter, zoomed into the sequence),
insertion simplified to the mirror of a deletion and moved second, and no chromosome numbers. Schematic,
no data. One frame (no build).
    python defense_slides/make_whatsv_slides.py          (env basic, seconds)
Output: defense_slides/intro/what_sv.{svg,png}
"""
import os
import sys

import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import slide_style as S  # noqa: E402

TOPIC = "intro"
# greys + the paper palette (genes/convergence/plot_theme.py: GREENS, LABEL)
PURPLE, LAV = "#A9A9A9", "#3F9B49"          # chromosome 4 (mid grey), its highlighted segment (paper green)
ORANGE, PEACH = "#5E5E5E", "#8CC98C"        # chromosome 20 (dark grey), its highlighted segment (light green)
NAVY, GREEN, RED = "#333333", "#8CC98C", "#1B5E20"   # outlines, inverted segment, the SNP base (dark green)
W = 4.0                                     # chromosome width
TOP = 78                                    # every chromosome starts here


def chrom(a, x, bottom, cen, col, top=TOP, segs=()):
    """a chromosome from top to bottom with a centromere pinch at cen; segs: (y0, y1, fill) drawn inside"""
    r = W / 2
    for y0, y1 in ((cen + 0.5, top), (bottom, cen - 0.5)):
        a.add_patch(FancyBboxPatch((x - r, y0), W, y1 - y0, boxstyle=f"round,pad=0,rounding_size={r}",
                                   color=col, lw=0, zorder=2))
    for y0, y1, fill in segs:
        a.add_patch(Rectangle((x - r, y0), W, y1 - y0, color=fill, lw=0, zorder=3))


def box(a, x, y0, y1, pad=1.2):
    a.add_patch(Rectangle((x - W / 2 - pad, y0), W + 2 * pad, y1 - y0, fill=False, ec=NAVY, lw=1.1, zorder=4))


def dashed(a, p, q, zorder=4):
    a.plot([p[0], q[0]], [p[1], q[1]], color=NAVY, lw=1.1, ls=(0, (2.5, 2)), zorder=zorder)


def bracket(a, x0, x1, y, label, size=17, weight="bold", dy=4):
    a.plot([x0, x0, x1, x1], [y - 1.2, y, y, y - 1.2], color="#555555", lw=1.1)
    a.text((x0 + x1) / 2, y + dy, label, ha="center", va="center", fontsize=size, weight=weight, color="#222222")


def arrow(a, x0, x1, y):
    a.annotate("", (x1, y), (x0, y), arrowprops=dict(arrowstyle="-|>", color=NAVY, lw=2, mutation_scale=18))


def draw():
    fig = S.frame(); a = fig.add_axes([0.01, 0.03, 0.98, 0.8])
    a.set_xlim(0, 182); a.set_ylim(4, 104); a.set_aspect("equal"); a.axis("off")

    # ---- SNP: two copies of chromosome 4, one letter different
    seq = "ACGTTAGC"; alt = 4                                 # position of the differing base
    yb, step = 54, 3.7                                        # band on the chromosome; letter spacing in the zoom
    ytop = yb + (len(seq) - 1) / 2 * step + 2.2; ybot = yb - (len(seq) - 1) / 2 * step - 2.2
    for k, (x, xs) in enumerate(((4.6, 12.4), (17.4, 25.2))):  # chromosome, its zoomed sequence column
        chrom(a, x, 30, 70, PURPLE)
        a.add_patch(Rectangle((x - W / 2 - 0.5, yb - 1.2), W + 1.0, 2.4, fill=False, ec=NAVY, lw=1.1, zorder=4))
        a.add_patch(Rectangle((xs - 1.9, ybot), 3.8, ytop - ybot, fill=False, ec=NAVY, lw=1.1, zorder=4))
        dashed(a, (x + W / 2 + 0.5, yb + 1.2), (xs - 1.9, ytop)); dashed(a, (x + W / 2 + 0.5, yb - 1.2), (xs - 1.9, ybot))
        for i, b in enumerate(seq):
            hit = i == alt; b_ = "C" if (k == 1 and hit) else b
            a.text(xs, yb + ((len(seq) - 1) / 2 - i) * step, b_, ha="center", va="center", fontsize=15,
                   family="DejaVu Sans Mono", color=RED if hit else "#333333", weight="bold" if hit else "normal",
                   zorder=6)
    bracket(a, 2, 28, 86, "SNP")

    # ---- Deletion: a segment is missing from the second copy
    xl, xr = 40, 50
    chrom(a, xl, 30, 70, PURPLE, segs=[(36, 48, LAV)]); box(a, xl, 36, 48)
    chrom(a, xr, 42, 70, PURPLE)
    a.plot([xr - W / 2 - 1.2, xr + W / 2 + 1.2], [48, 48], color=NAVY, lw=1.1, zorder=4)
    dashed(a, (xl + W / 2 + 1.2, 48), (xr - W / 2 - 1.2, 48)); dashed(a, (xl + W / 2 + 1.2, 36), (xr - W / 2 - 1.2, 48))
    bracket(a, 34, 56, 86, "Deletion")

    # ---- Insertion: the mirror of a deletion, new sequence in the second copy
    xl, xr = 66, 76
    chrom(a, xl, 30, 70, PURPLE)
    a.plot([xl - W / 2 - 1.2, xl + W / 2 + 1.2], [52, 52], color=NAVY, lw=1.1, zorder=4)
    chrom(a, xr, 20, 70, PURPLE, segs=[(42, 52, LAV)]); box(a, xr, 42, 52)
    dashed(a, (xl + W / 2 + 1.2, 52), (xr - W / 2 - 1.2, 52)); dashed(a, (xl + W / 2 + 1.2, 52), (xr - W / 2 - 1.2, 42))
    bracket(a, 60, 82, 86, "Insertion")

    # ---- Duplication
    xl, xr = 92, 102
    chrom(a, xl, 30, 70, PURPLE, segs=[(52, 60, LAV)]); box(a, xl, 52, 60)
    chrom(a, xr, 22, 70, PURPLE, segs=[(44, 60, LAV)]); box(a, xr, 52, 60); box(a, xr, 44, 52)
    dashed(a, (xl + W / 2 + 1.2, 60), (xr - W / 2 - 1.2, 60)); dashed(a, (xl + W / 2 + 1.2, 52), (xr - W / 2 - 1.2, 44))
    bracket(a, 86, 108, 86, "Duplication")

    # ---- Inversion
    xl, xr = 118, 128
    for x, d in ((xl, -1), (xr, 1)):
        chrom(a, x, 30, 70, PURPLE, segs=[(44, 58, GREEN)]); box(a, x, 44, 58)
        y0, y1 = (57, 45) if d < 0 else (45, 57)
        a.annotate("", (x + (W / 2 + 0.2) * (-1 if d < 0 else 1), y1), (x + (W / 2 + 0.2) * (-1 if d < 0 else 1), y0),
                   arrowprops=dict(arrowstyle="-|>", color=NAVY, lw=1.6, mutation_scale=12), zorder=6)
    dashed(a, (xl + W / 2 + 1.2, 58), (xr - W / 2 - 1.2, 44)); dashed(a, (xl + W / 2 + 1.2, 44), (xr - W / 2 - 1.2, 58))
    bracket(a, 112, 134, 86, "Inversion")

    # ---- Translocation: the two chromosomes exchange their ends; the first gives a long piece and gets a short one
    xa, xb, xc, xd = 145, 154, 165, 174
    chrom(a, xa, 30, 70, PURPLE, segs=[(30, 43, LAV)]); box(a, xa, 30, 43, pad=1.0)
    chrom(a, xb, 58, 73, ORANGE, segs=[(58, 64, PEACH)]); box(a, xb, 58, 64, pad=1.0)
    xm = (xa + xb) / 2                                        # dashed path: from the partner's tip into the first's end
    a.plot([xb - W / 2 - 1.0, xm, xm], [61, 61, 36.5], color=NAVY, lw=1.1, ls=(0, (2.5, 2)), zorder=4)
    a.annotate("", (xa + W / 2 + 1.0, 36.5), (xm, 36.5),
               arrowprops=dict(arrowstyle="-|>", color=NAVY, lw=1.1, mutation_scale=10), zorder=4)
    arrow(a, 157.5, 161.5, 62)
    chrom(a, xc, 37, 70, PURPLE, segs=[(37, 43, PEACH)]); box(a, xc, 37, 43, pad=1.0)
    chrom(a, xd, 51, 73, ORANGE, segs=[(51, 64, LAV)]); box(a, xd, 51, 64, pad=1.0)
    bracket(a, 140, 158, 80, "Before", size=13, weight="normal", dy=2.6)
    bracket(a, 161, 179, 80, "After", size=13, weight="normal", dy=2.6)
    bracket(a, 140, 179, 86, "Translocation")

    # ---- groups: SNPs vs structural variants
    a.plot([30.5, 30.5], [12, 96], color="#bbbbbb", lw=1, ls=(0, (1, 3)))
    a.text(15, 99, "SNPs", ha="center", va="center", fontsize=19, color="#555555")
    a.text(106.5, 99, "Structural variants (\u2265 50 bp)", ha="center", va="center", fontsize=19, color="#555555")
    fig.text(0.99, 0.015, "Structural variant panels redrawn from NHGRI Talking Glossary (genome.gov), courtesy of the "
             "National Human Genome Research Institute", ha="right", fontsize=9.5, color="#8a8a8a", style="italic")
    S.save(fig, TOPIC, "what_sv")


if __name__ == "__main__":
    draw()
