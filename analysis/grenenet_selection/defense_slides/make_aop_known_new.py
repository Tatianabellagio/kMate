"""Known vs resolved at the AOP locus, for the Chan-2010 slide. Top row: the one thing Chan et al. 2010 established from a
single Ler BAC -- the promoter swap (the AOP2 leaf promoter now drives AOP3 -> hydroxyalkyl) -- next to the insertion of
unknown size they drew as a question mark. Bottom row: what the long reads resolve -- the full 22 kb duplication, three
AOP3, two AOP2, two AOP1 -- with the known swap highlighted inside it. Colours match the AOP figures. Transparent, no title.
Writes examples/AOP1/aop_known_new.{png,svg}.    python defense_slides/make_aop_known_new.py (env kmate)."""
import os
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow, FancyArrowPatch, FancyBboxPatch, Rectangle

mpl.rcParams["font.family"] = "sans-serif"
mpl.rcParams["font.sans-serif"] = ["Nimbus Sans", "DejaVu Sans", "Arial"]
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "examples", "AOP1")
C = {"AOP3": "#2E7D32", "AOP2": "#C0392B", "AOP1": "#E67E22", "AT4G03063": "0.62"}
C_PROM, C_OHA, C_KNOWN = "#D4A017", "#2E7D32", "#1F6FB2"

fig, ax = plt.subplots(figsize=(9.6, 4.6))
ax.set_xlim(0, 20); ax.set_ylim(0, 10); ax.axis("off")

def promoter(x, y, h=0.55):                                # bent arrow = the AOP2 leaf promoter
    ax.plot([x, x], [y - 0.1, y + h], color=C_PROM, lw=2.6, solid_capstyle="round", zorder=5)
    ax.add_patch(FancyArrowPatch((x, y + h), (x + 0.55, y + h), arrowstyle="-|>", mutation_scale=13, lw=2.6, color=C_PROM, zorder=5))

def gene(x, y, name, inv=False, w=1.15, lab=True):         # block arrow; inv -> points left
    col = C[name]
    x0, dx = (x + w, -w) if inv else (x, w)
    ax.add_patch(FancyArrow(x0, y, dx, 0, width=0.42, head_width=0.78, head_length=0.42, length_includes_head=True,
                            facecolor=col, edgecolor="none", zorder=4))
    if lab:
        ax.text(x + w / 2, y + 0.55, name, ha="center", va="bottom", fontsize=8.5,
                color=col if name.startswith("AOP") else "0.45", zorder=6)

# ---------- row 1: KNOWN ----------
yk = 7.3
ax.text(0.2, yk + 1.15, "Known", ha="left", va="center", fontsize=13, color=C_KNOWN, fontweight="bold")
ax.text(0.2, yk + 0.7, "Chan et al. 2010, one Ler BAC", ha="left", va="center", fontsize=9.5, color="0.5")
promoter(5.5, yk); gene(6.05, yk, "AOP3")
ax.text(5.8, yk + 1.5, "AOP2 promoter", ha="center", va="center", fontsize=9, color=C_PROM, fontweight="bold")
ax.add_patch(FancyArrowPatch((7.4, yk), (8.2, yk), arrowstyle="-|>", mutation_scale=13, lw=1.8, color="0.4"))
ax.text(8.35, yk, "hydroxyalkyl", ha="left", va="center", fontsize=11, color=C_OHA, fontweight="bold")
ax.add_patch(FancyBboxPatch((11.8, yk - 0.75), 6.0, 1.5, boxstyle="round,pad=0.02", fill=False, ec="0.55",
                            lw=1.3, ls=(0, (5, 3)), zorder=3))
ax.text(12.8, yk, "?", ha="center", va="center", fontsize=30, color="0.5", fontweight="bold")
ax.text(13.8, yk, "insertion of\nunknown size", ha="left", va="center", fontsize=9.5, color="0.45", linespacing=1.1)

# ---------- row 2: RESOLVED ----------
yr = 2.5
ax.text(0.2, yr + 1.35, "Resolved here", ha="left", va="center", fontsize=13, color="#B06A00", fontweight="bold")
ax.text(0.2, yr + 0.9, "long reads + pangenome", ha="left", va="center", fontsize=9.5, color="0.5")
# the event cassette (gene order from the Ra-0 copy table), schematic even spacing
EVENT = [("AOP3", False), ("AOP2", False), ("AOP1", True), ("AT4G03063", True), ("AOP3", False),
         ("AOP2", True), ("AOP3", True), ("AT4G03063", False), ("AOP1", False)]
x = 4.0; W = 1.15; GAP = 0.45; swap_x = None
for i, (name, inv) in enumerate(EVENT):
    gene(x, yr, name, inv, W)
    if i == 4: swap_x = x                                  # the promoter-driven AOP3 copy (the known swap)
    x += W + GAP
x_end = x - GAP
# highlight the known swap inside the new structure
ax.add_patch(FancyBboxPatch((swap_x - 0.75, yr - 0.7), W + 1.0, 1.75, boxstyle="round,pad=0.02", fill=True,
                            fc=C_KNOWN, ec=C_KNOWN, lw=1.3, alpha=0.12, zorder=2))
promoter(swap_x - 0.62, yr, h=0.45)
ax.text(swap_x + W / 2 - 0.3, yr - 1.0, "the promoter swap", ha="center", va="top", fontsize=8.5, color=C_KNOWN, fontweight="bold")
# bracket under the whole duplication
ax.plot([4.0, 4.0, x_end, x_end], [yr - 1.55, yr - 1.75, yr - 1.75, yr - 1.55], color="0.3", lw=1.1)
ax.text((4.0 + x_end) / 2, yr - 2.05, "22 kb duplication   ·   3× AOP3,  2× AOP2,  2× AOP1", ha="center", va="top",
        fontsize=9.5, color="0.25", fontweight="bold")

# connector: the "?" resolves into the full structure
ax.add_patch(FancyArrowPatch((14.4, yk - 0.8), (11.5, yr + 2.0), arrowstyle="-|>", mutation_scale=16,
                             lw=1.8, color="0.5", ls=(0, (4, 2)), connectionstyle="arc3,rad=-0.2"))
ax.text(14.9, (yk + yr) / 2 + 0.4, "resolved", ha="left", va="center", fontsize=9.5, color="0.45", fontstyle="italic")

os.makedirs(OUT, exist_ok=True)
for ext in ("png", "svg"):
    fig.savefig(os.path.join(OUT, f"aop_known_new.{ext}"), dpi=200, transparent=True, bbox_inches="tight", pad_inches=0.12)
print("wrote examples/AOP1/aop_known_new.{png,svg}")
