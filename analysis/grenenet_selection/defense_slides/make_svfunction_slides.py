"""Chapter 3 defense slide, "how structural variants change genes": a simplified schematic after the idea of
Karageorgiou et al. 2024, Curr Opin Genet Dev ("Deciphering the role of structural variation in human evolution: a
functional perspective", Fig. 1B), redrawn in the style of what_sv (make_whatsv_slides.py). Eight cases, each a
reference gene above the gene with the SV. Top row, the coding sequence: exon deletion, exon gain, transposon insertion,
gene fusion. Bottom row, whole genes and their regulation: gene deletion, gene duplication, regulatory deletion,
regulatory insertion. Schematic, no data, one frame.
    python defense_slides/make_svfunction_slides.py      (env basic, seconds)
Output: defense_slides/intro/sv_function.{svg,png}
"""
import os
import sys

from matplotlib.patches import Circle, Polygon, Rectangle

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import slide_style as S  # noqa: E402

TOPIC = "intro"
EXON, EXON2, LINE, OUT = "#8A8A8A", "#C4C4C4", "#555555", "#333333"   # greys as what_sv; EXON2 = a second gene
SV, TE, REG, ARC = "#3F9B49", "#1B5E20", "#8CC98C", "#b58b2a"         # paper greens; the regulatory arc
H = 2.2                                                               # exon height
U = 0.72                                                              # horizontal scale of every gene
EX = [(s * U, l * U) for s, l in [(0, 3), (5, 2), (9, 2.5), (13.5, 2), (17.5, 3)]]   # five exons, length 14.8
SMALL = [(s * U, l * U) for s, l in [(0, 2), (3.5, 1.5), (6.5, 2), (10, 2)]]         # four exons, length 8.6
YR, YS = 15.5, 6.5                                                    # reference / SV rows inside a panel
PW = 25                                                               # panel width


def end(ex):
    return ex[-1][0] + ex[-1][1]


def gene(a, x, y, exons, col=EXON, alpha=1.0, tss=True, fill=None):
    """intron line + exons; fill: {exon index: colour}; a bent arrow at the transcription start"""
    lo, hi = x + exons[0][0], x + end(exons)
    a.plot([lo, hi], [y, y], color=LINE, lw=1.3, alpha=alpha, zorder=2)
    for i, (s, l) in enumerate(exons):
        a.add_patch(Rectangle((x + s, y - H / 2), l, H, color=(fill or {}).get(i, col), alpha=alpha, lw=0, zorder=3))
    if tss:
        a.plot([lo, lo], [y + H / 2, y + H / 2 + 1.3], color=OUT, lw=1.2, alpha=alpha, zorder=3)
        a.annotate("", (lo + 1.5, y + H / 2 + 1.3), (lo, y + H / 2 + 1.3),
                   arrowprops=dict(arrowstyle="-|>", color=OUT, lw=1.2, mutation_scale=8, alpha=alpha))


def box(a, x0, x1, y, pad=0.5):
    a.add_patch(Rectangle((x0 - pad, y - H / 2 - pad), x1 - x0 + 2 * pad, H + 2 * pad, fill=False, ec=OUT, lw=1.1,
                          zorder=4))


def tick(a, x, y):
    a.plot([x, x], [y - H / 2 - 0.5, y + H / 2 + 0.5], color=OUT, lw=1.1, zorder=4)


def dashed(a, p, q):
    a.plot([p[0], q[0]], [p[1], q[1]], color=OUT, lw=1.1, ls=(0, (2.5, 2)), zorder=1)


def fan(a, x_from, xs_to, y_from, y_to, down=True):
    """dashed lines from one point (or two) on one row to points on the other"""
    for xf, xt in zip(x_from, xs_to):
        dashed(a, (xf, y_from - H / 2 - 0.5), (xt, y_to + H / 2 + 0.5))


def te(a, x, y, w):
    a.add_patch(Rectangle((x, y - H / 2), w, H, color=TE, lw=0, zorder=3))
    for xx in (x + 0.2, x + w - 1.2):                               # long terminal repeats
        a.add_patch(Polygon([(xx, y - H / 2 + 0.3), (xx + 1.0, y), (xx, y + H / 2 - 0.3)], closed=True,
                            color="white", alpha=0.6, lw=0, zorder=4))


def arc(a, x0, x1, y):
    a.annotate("", (x1, y + H / 2 + 0.2), (x0, y + 1.1),
               arrowprops=dict(arrowstyle="-", color=ARC, lw=1.3, connectionstyle="arc3,rad=-0.45"))


def panel(a, x0, y0, title, outcome):
    a.text(x0 + PW / 2 - 0.5, y0 + 23, title, ha="center", va="center", fontsize=15, weight="bold", color="#222222")
    a.plot([x0 + 0.5, x0 + 0.5, x0 + PW - 1.5, x0 + PW - 1.5], [y0 + 19.9, y0 + 21, y0 + 21, y0 + 19.9], color=LINE,
           lw=1.1)
    a.text(x0 + PW / 2 - 0.5, y0 + 1.2, outcome, ha="center", va="center", fontsize=11.5, color=SV, style="italic",
           linespacing=1.25)


def draw():
    fig = S.frame(); a = fig.add_axes([0.01, 0.06, 0.98, 0.78])
    a.set_xlim(-13, 100); a.set_ylim(-3, 55); a.set_aspect("equal"); a.axis("off")
    for y0 in (29, 0):                                              # row labels, once per row of panels
        a.text(-1.5, y0 + YR, "Reference", ha="right", va="center", fontsize=12.5, color="#8a8a8a")
        a.text(-1.5, y0 + YS, "With the SV", ha="right", va="center", fontsize=12.5, color="#8a8a8a")
    top, bot = 29, 0

    # ---- 1 exon deletion
    x0 = 0; gx = x0 + 2.5
    gene(a, gx, top + YR, EX, fill={2: SV, 3: SV}); box(a, gx + EX[2][0], gx + end(EX[:4]), top + YR)
    cut = EX[4][0] - EX[2][0]                                       # exons 3-4 gone, exon 5 moves up
    kept = EX[:2] + [(EX[4][0] - cut, EX[4][1])]
    gene(a, gx, top + YS, kept); tick(a, gx + EX[2][0] - 0.3, top + YS)
    fan(a, [gx + EX[2][0] - 0.5, gx + end(EX[:4]) + 0.5], [gx + EX[2][0] - 0.3] * 2, top + YR, top + YS)
    panel(a, x0, top, "Exon deletion", "exons lost:\naltered protein")

    # ---- 2 exon gain
    x0 = 25; gx = x0 + 2.5; ins = (EX[1][0] + EX[1][1] + EX[2][0]) / 2; w = 2.2
    gene(a, gx, top + YR, EX); tick(a, gx + ins, top + YR)
    gain = EX[:2] + [(ins + 0.9, w)] + [(s + w + 1.8, l) for s, l in EX[2:]]
    gene(a, gx, top + YS, gain, fill={2: SV}); box(a, gx + ins + 0.9, gx + ins + 0.9 + w, top + YS)
    fan(a, [gx + ins, gx + ins], [gx + ins + 0.4, gx + ins + 0.9 + w + 0.5], top + YR, top + YS)
    panel(a, x0, top, "Exon gain", "new exon:\nnew protein domain")

    # ---- 3 transposon insertion in an exon
    x0 = 50; gx = x0 + 1.5; mid = EX[2][0] + EX[2][1] / 2; w = 6
    gene(a, gx, top + YR, EX); tick(a, gx + mid, top + YR)
    split = EX[:2] + [(EX[2][0], EX[2][1] / 2), (mid + w, EX[2][1] / 2)] + [(s + w, l) for s, l in EX[3:]]
    gene(a, gx, top + YS, split); te(a, gx + mid, top + YS, w); box(a, gx + mid, gx + mid + w, top + YS)
    fan(a, [gx + mid, gx + mid], [gx + mid - 0.5, gx + mid + w + 0.5], top + YR, top + YS)
    panel(a, x0, top, "Transposon insertion", "coding sequence broken:\ngene disrupted")

    # ---- 4 gene fusion: a deletion joins two neighbouring genes
    x0 = 75; gx = x0 + 1.5; A = SMALL[:3]; bx = gx + end(A) + 3.2   # gene A, then gene B
    gene(a, gx, top + YR, A); a.plot([gx + end(A), bx], [top + YR] * 2, color=LINE, lw=1.3)
    gene(a, bx, top + YR, SMALL[:3], col=EXON2)
    d0, d1 = gx + A[2][0], bx + SMALL[0][1]                         # deleted: A's last exon .. B's first exon
    box(a, d0, d1, top + YR)
    fused = A[:2] + [(A[2][0] + 0.6 + s - SMALL[1][0], l) for s, l in SMALL[1:3]]
    gene(a, gx, top + YS, fused, fill={2: EXON2, 3: EXON2}); tick(a, gx + A[2][0] + 0.3, top + YS)
    fan(a, [d0 - 0.5, d1 + 0.5], [gx + A[2][0] + 0.3] * 2, top + YR, top + YS)
    panel(a, x0, top, "Gene fusion", "two genes joined:\nchimeric protein")

    # ---- 5 gene deletion: presence / absence of a whole gene
    x0 = 0; gx = x0 + 5
    a.plot([x0 + 1.5, gx], [bot + YR] * 2, color=LINE, lw=1.3); a.plot([gx + end(SMALL), x0 + 20], [bot + YR] * 2, color=LINE, lw=1.3)
    gene(a, gx, bot + YR, SMALL, fill={i: SV for i in range(4)}); box(a, gx - 0.3, gx + end(SMALL) + 0.3, bot + YR)
    a.plot([x0 + 1.5, gx - 0.3], [bot + YS] * 2, color=LINE, lw=1.3); a.plot([gx - 0.3 + 1.0, x0 + 20 - end(SMALL)], [bot + YS] * 2, color=LINE, lw=1.3)
    tick(a, gx + 0.2, bot + YS)
    fan(a, [gx - 0.8, gx + end(SMALL) + 0.8], [gx + 0.2] * 2, bot + YR, bot + YS)
    panel(a, x0, bot, "Gene deletion", "gene absent:\npresence / absence variation")

    # ---- 6 gene duplication
    x0 = 25; gx = x0 + 2.5
    gene(a, gx, bot + YR, SMALL, fill={i: SV for i in range(4)}); box(a, gx - 0.3, gx + end(SMALL) + 0.3, bot + YR)
    for k in range(2):
        gene(a, gx + k * (end(SMALL) + 2), bot + YS, SMALL, fill={i: SV for i in range(4)})
        box(a, gx + k * (end(SMALL) + 2) - 0.3, gx + k * (end(SMALL) + 2) + end(SMALL) + 0.3, bot + YS)
    a.plot([gx + end(SMALL), gx + end(SMALL) + 2], [bot + YS] * 2, color=LINE, lw=1.3)
    fan(a, [gx - 0.8, gx + end(SMALL) + 0.8], [gx - 0.8, gx + 2 * end(SMALL) + 2 + 0.8], bot + YR, bot + YS)
    panel(a, x0, bot, "Gene duplication", "extra copy:\nmore gene product")

    # ---- 7 regulatory deletion: an enhancer is lost
    x0 = 50; ex = x0 + 3; gx = x0 + 7.5
    a.plot([x0 + 0.8, gx], [bot + YR] * 2, color=LINE, lw=1.3); gene(a, gx, bot + YR, EX)
    a.add_patch(Circle((ex, bot + YR), 1.0, color=REG, zorder=3)); box(a, ex - 1.0, ex + 1.0, bot + YR, pad=0.4)
    arc(a, ex, gx + 0.3, bot + YR)
    a.plot([x0 + 0.8, ex - 1.4], [bot + YS] * 2, color=LINE, lw=1.3); a.plot([ex + 1.4, gx], [bot + YS] * 2, color=LINE, lw=1.3)
    a.plot([ex - 1.4, ex + 1.4], [bot + YS] * 2, color=OUT, lw=1.1, ls=(0, (1.5, 1.5)))
    gene(a, gx, bot + YS, EX, alpha=0.3)
    fan(a, [ex - 1.4, ex + 1.4], [ex, ex], bot + YR, bot + YS)
    panel(a, x0, bot, "Regulatory deletion", "enhancer lost:\ngene silenced")

    # ---- 8 regulatory insertion: a transposon in the promoter brings new regulation
    x0 = 75; gx = x0 + 9; p = x0 + 4.5; w = 3.6
    a.plot([x0 + 0.8, gx], [bot + YR] * 2, color=LINE, lw=1.3); gene(a, gx, bot + YR, EX[:4], alpha=0.45)
    tick(a, p, bot + YR)
    a.plot([x0 + 0.8, p], [bot + YS] * 2, color=LINE, lw=1.3); te(a, p, bot + YS, w)
    a.plot([p + w, gx + w - 1.5], [bot + YS] * 2, color=LINE, lw=1.3)
    box(a, p, p + w, bot + YS); arc(a, p + w / 2, gx + w - 1.5 + 0.3, bot + YS)
    gene(a, gx + w - 1.5, bot + YS, EX[:4])
    fan(a, [p, p], [p - 0.5, p + w + 0.5], bot + YR, bot + YS)
    panel(a, x0, bot, "Regulatory insertion", "transposon in the promoter:\nexpression changed")

    fig.text(0.99, 0.015, "Cases after Karageorgiou et al. 2024, Curr Opin Genet Dev", ha="right", fontsize=9.5,
             color="#8a8a8a", style="italic")
    S.save(fig, TOPIC, "sv_function")


if __name__ == "__main__":
    draw()
