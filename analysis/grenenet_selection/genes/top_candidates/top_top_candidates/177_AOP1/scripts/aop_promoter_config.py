"""Zoom on the Ra-0 (22 kb event) allele showing exactly which AOP3 copy carries the relocated AOP2 promoter.
Gene arrows at their real assembly positions (aop_copies.csv), the three AOP3 copies numbered #1/#2/#3 in order; an amber
AOP2-promoter flag sits in front of the two duplicated copies (#2 and #3), a grey native-promoter flag in front of the
ancestral copy (#1). Positions of the AOP2 promoter are from aop_structure_summary.py (AOP3@32492, AOP3@47954). Colours
match the synteny figures. Transparent, no chart title. Writes 177_AOP1/aop_promoter_config.{png,pdf}.  env kmate."""
import os
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow, FancyArrowPatch, Rectangle
import pandas as pd

mpl.rcParams["font.family"] = "sans-serif"; mpl.rcParams["font.sans-serif"] = ["Nimbus Sans", "DejaVu Sans", "Arial"]
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = f"{HERE}/out"; FOLD = os.path.dirname(HERE)
GCOL = {"AOP3": "#2E7D32", "AOP2": "#C0392B", "AOP1": "#E67E22", "AT4G03040": "0.62", "AT4G03063": "0.78", "BSL1": "0.45"}
GSTRAND = {"AT4G03040": 1, "AOP3": 1, "AOP2": -1, "AT4G03063": 1, "AOP1": 1, "BSL1": -1}
AMBER, GREY = "#D4A017", "0.55"
C = pd.read_csv(f"{OUT}/aop_copies.csv", dtype={"asm": str}); C = C[(C.asm == "100988") & (C.qcov >= 0.8)].sort_values("start")

fig, ax = plt.subplots(figsize=(12, 3.3)); ax.set_xlim(12, 61); ax.set_ylim(-1.05, 1.25); ax.axis("off")
y, Hb = 0.0, 0.12
ax.add_patch(Rectangle((12, y - Hb), 49, 2 * Hb, facecolor="white", edgecolor="0.4", lw=0.8, zorder=2))

lastlvl = [-1e9, -1e9]
aop3 = {}
for c in C.itertuples():
    s, e = c.start / 1e3, c.end / 1e3; ori = GSTRAND[c.gene] * (1 if c.strand == "+" else -1)
    x0, w = (s, e - s) if ori > 0 else (e, -(e - s))
    ax.add_patch(FancyArrow(x0, y, w, 0, width=0.19, head_width=0.32, head_length=min(1.0, abs(w) * 0.45),
                            length_includes_head=True, facecolor=GCOL[c.gene], edgecolor="none", zorder=4))
    name = c.gene
    if c.gene == "AOP3":
        n = len(aop3) + 1; aop3[n] = (s, e, ori); name = f"AOP3 #{n}"
    xm = (s + e) / 2; lvl = 0 if xm - 2.2 > lastlvl[0] else 1; lastlvl[lvl] = xm + 2.2
    ax.text(xm, y - 0.26 - 0.19 * lvl, name, ha="center", va="top", fontsize=8.5,
            color=GCOL[c.gene] if c.gene.startswith("AOP") else "0.4",
            fontweight="bold" if c.gene == "AOP3" else "normal", zorder=6)

def prom(x, direction, col):                               # bent arrow flag = promoter, above the bar
    ax.plot([x, x], [y + Hb + 0.04, y + Hb + 0.30], color=col, lw=2.8, solid_capstyle="round", zorder=7)
    ax.annotate("", xy=(x + 0.9 * direction, y + Hb + 0.30), xytext=(x, y + Hb + 0.30),
                arrowprops=dict(arrowstyle="-|>", color=col, lw=2.8), zorder=7)

s1, e1, _ = aop3[1]; prom(s1 - 0.3, 1, GREY)               # #1 ancestral -> native promoter
s2, e2, _ = aop3[2]; prom(s2 - 0.3, 1, AMBER)              # #2 duplicated, forward -> AOP2 promoter fires right
s3, e3, _ = aop3[3]; prom(e3 + 0.3, -1, AMBER)             # #3 duplicated, inverted -> AOP2 promoter fires left
for sx, lab, col in [((s1 - 0.3), "native\npromoter", GREY), ((s2 - 0.3), "AOP2\npromoter", AMBER), ((e3 + 0.3), "AOP2\npromoter", AMBER)]:
    ax.text(sx + 0.3, y + Hb + 0.42, lab, ha="center", va="bottom", fontsize=7.5, color=col, fontweight="bold", linespacing=1.0)

ax.text(12, 1.15, "Ra-0 (22 kb event): the relocated AOP2 promoter sits in front of AOP3 copies #2 and #3 (both duplicated); copy #1 keeps its ancestral promoter",
        ha="left", va="top", fontsize=10.5, color="0.2")
for ext in ("png", "pdf"):
    fig.savefig(f"{FOLD}/aop_promoter_config.{ext}", dpi=200, transparent=True, bbox_inches="tight", pad_inches=0.12)
print("wrote", f"{FOLD}/aop_promoter_config.png")
