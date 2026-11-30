"""Chapter 3 defense slide, "how do structural variants arise": three mechanisms in the style of what_sv and sv_function.
Unequal recombination between misaligned repeats (reciprocal deletion and duplication), imprecise repair of a DNA break
(deletion, small insertion) and transposition (copy and paste, cut and paste). Schematic, no data. Builds with an identical
layout, so flipping between slides works as an animation.
    python defense_slides/make_svorigin_slides.py        (env basic, seconds)
Output: defense_slides/intro/sv_origin_{1,2,3}.{svg,png}
"""
import os
import sys

import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Polygon, Rectangle

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import slide_style as S  # noqa: E402

plt.rcParams["savefig.transparent"] = True                           # these frames sit on the slide's own background
TOPIC = "intro"
BAR, OUT, ARC = "#A9A9A9", "#333333", "#b58b2a"                      # greys and the arc as what_sv, sv_function
SV, TE, REG = "#3F9B49", "#1B5E20", "#8CC98C"                        # paper greens
H = 2.4                                                              # bar height
PANELS = [(6, 38), (48, 80), (90, 129)]                              # x range of each mechanism
Y1, Y2, Y3, Y4 = 51, 43, 29, 21                                      # the rows, top to bottom


def bar(a, x, y, w, col=BAR, alpha=1.0):
    a.add_patch(Rectangle((x, y - H / 2), w, H, color=col, alpha=alpha, lw=0, zorder=3))


def row(a, x, y, segs):
    """Consecutive segments (length, colour); returns the end coordinate."""
    for l, c in segs:
        bar(a, x, y, l, c)
        x += l
    return x


def te(a, x, y, w, ends="direct"):
    """ends: direct = long terminal repeats (retrotransposon, as in sv_function), inverted = inverted terminal repeats
    (DNA transposon), None = an element of either kind."""
    bar(a, x, y, w, TE)
    if ends is None:
        return
    for k, xx in enumerate((x + 0.25, x + w - 1.25)):
        tip, base = (xx + 1.0, xx) if ends == "direct" or k == 0 else (xx, xx + 1.0)
        a.add_patch(Polygon([(base, y - H / 2 + 0.3), (tip, y), (base, y + H / 2 - 0.3)], closed=True, color="white",
                            alpha=0.6, lw=0, zorder=4))


def dashed(a, p, q):
    a.plot([p[0], q[0]], [p[1], q[1]], color=OUT, lw=1.1, ls=(0, (2.5, 2)), zorder=1)


def down(a, x, y0, y1):
    a.add_patch(FancyArrowPatch((x, y0), (x, y1), arrowstyle="-|>", mutation_scale=15, color=OUT, lw=1.6, zorder=5,
                                shrinkA=0, shrinkB=0))


def outcome(a, x, y, s, ha="center"):
    a.text(x, y, s, fontsize=14, color=SV, style="italic", ha=ha, va="center", zorder=6)


def header(a, p, title):
    x0, x1 = p
    a.text((x0 + x1) / 2, 62.5, title, fontsize=18, weight="bold", ha="center", va="center", color=S.TXT)
    a.plot([x0, x0, x1, x1], [58.8, 60, 60, 58.8], color=OUT, lw=1.1, solid_capstyle="butt")


def recombination(a):
    p = PANELS[0]
    header(a, p, "Unequal recombination")
    L, R, M, E = 5.4, 2.3, 7.4, 5.4                                  # flank, repeat, segment between repeats, flank
    x = p[0]
    shift = M + R
    # two copies misaligned on their repeats, with a crossover where they pair
    row(a, x + shift, Y1, [(L, BAR), (R, SV), (M, REG), (R, SV), (E, BAR)])
    row(a, x, Y2, [(L, BAR), (R, SV), (M, REG), (R, SV), (E, BAR)])
    cx = x + L + R + M + R / 2
    a.plot([cx - 1.2, cx + 1.2], [Y2 + H / 2 + 0.3, Y1 - H / 2 - 0.3], color=OUT, lw=1.5, zorder=5)
    a.plot([cx - 1.2, cx + 1.2], [Y1 - H / 2 - 0.3, Y2 + H / 2 + 0.3], color=OUT, lw=1.5, zorder=5)
    down(a, (p[0] + p[1]) / 2, Y2 - 3.2, Y3 + 3.2)
    # the reciprocal products
    end = row(a, x, Y3, [(L, BAR), (R, SV), (E, BAR)])
    outcome(a, end + 1.5, Y3, "Deletion", ha="left")
    row(a, x, Y4, [(L, BAR), (R, SV), (M, REG), (R, SV), (M, REG), (R, SV), (E, BAR)])
    outcome(a, x + 16, Y4 - 4.2, "Duplication")


def repair(a):
    p = PANELS[1]
    header(a, p, "Imprecise DNA repair")
    L, M, E, G = 11, 6, 11, 1.5
    x = p[0] + (p[1] - p[0] - (L + M + E)) / 2
    row(a, x, Y1, [(L, BAR), (M, REG), (E, BAR)])
    # the break, drawn on the intact molecule
    bx = x + L + M / 2
    zig = [(bx - 0.5, Y1 + H / 2 + 1.5), (bx + 0.5, Y1 + 0.7), (bx - 0.5, Y1 - 0.4), (bx + 0.5, Y1 - H / 2 - 1.5)]
    a.plot(*zip(*zig), color=OUT, lw=1.6, zorder=5)
    # the two ends after the break, with the sequence around it being lost
    bar(a, x - G, Y2, L, BAR)
    bar(a, x - G + L + G, Y2, M / 2 - 0.2, REG, alpha=0.45)
    bar(a, bx + 0.2, Y2, M / 2 - 0.2, REG, alpha=0.45)
    bar(a, x + L + M + G, Y2, E, BAR)
    down(a, (p[0] + p[1]) / 2, Y2 - 3.2, Y3 + 3.2)
    # two possible repairs
    w = L + E
    x3 = x
    row(a, x3, Y3, [(L, BAR), (E, BAR)])
    a.plot([x3 + L, x3 + L], [Y3 - H / 2 - 0.5, Y3 + H / 2 + 0.5], color=OUT, lw=1.1, zorder=4)
    outcome(a, x3 + w + 1.2, Y3, "Deletion", ha="left")
    row(a, x3, Y4, [(L, BAR), (M / 2, REG), (2.6, SV), (M / 2, REG), (E, BAR)])     # longer than the intact molecule
    outcome(a, (p[0] + p[1]) / 2, Y4 - 4.2, "Small insertion")


def transposition(a):
    p = PANELS[2]
    header(a, p, "Transposable elements")
    W, A, B, C = 5.4, 3.4, 9, 5
    x = p[0]
    # donor and target on one molecule
    y = (Y1 + Y2) / 2 - 2
    bar(a, x, y, A)
    te(a, x + A, y, W, ends=None)
    bar(a, x + A + W, y, B + C)
    tx = x + A + W + B
    a.plot([tx, tx], [y - H / 2 - 0.5, y + H / 2 + 0.5], color=OUT, lw=1.1, zorder=4)
    a.add_patch(FancyArrowPatch((x + A + W / 2, y + H / 2 + 0.2), (tx, y + H / 2 + 0.6), arrowstyle="-|>", mutation_scale=13,
                                color=ARC, lw=1.5, connectionstyle="arc3,rad=-0.45", zorder=6, shrinkA=0, shrinkB=0))
    down(a, (p[0] + p[1]) / 2, Y2 - 3.2, Y3 + 3.2)
    # copy and paste: both copies stay, and the molecule gains one element
    bar(a, x, Y3, A)
    te(a, x + A, Y3, W)
    bar(a, x + A + W, Y3, B)
    te(a, tx, Y3, W)
    bar(a, tx + W, Y3, C)
    lx = tx + W + C + 1
    outcome(a, lx, Y3, "Copy and\npaste", ha="left")
    # cut and paste: the element leaves the donor site, so the molecule keeps its length
    bar(a, x, Y4, A + B)
    te(a, x + A + B, Y4, W, ends="inverted")
    bar(a, x + A + B + W, Y4, C)
    outcome(a, lx, Y4, "Cut and\npaste", ha="left")
    outcome(a, (p[0] + p[1]) / 2, Y4 - 4.2, "Insertion")


def main():
    steps = [recombination, repair, transposition]
    for n in range(1, len(steps) + 1):
        fig = S.frame()
        a = fig.add_axes([0, 0, 1, 1])
        a.set_xlim(0, 133.3)
        a.set_ylim(0, 75)
        a.axis("off")
        for fn in steps[:n]:
            fn(a)
        S.save(fig, TOPIC, f"sv_origin_{n}")


if __name__ == "__main__":
    main()
