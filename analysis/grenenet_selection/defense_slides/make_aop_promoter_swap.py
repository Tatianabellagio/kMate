"""The AOP promoter swap, as a standalone schematic (the synteny plot shows gene bodies, not promoters).
The same strong AOP2 leaf promoter drives AOP2 in the reference / alkenyl allele and AOP3 in the 22 kb event,
so hydroxyalkyl is made in the leaf (Chan et al. 2010; the insertion they could not size is the 22 kb duplication here).
Colours match the chemotype bar (alkenyl red, hydroxyalkyl green); promoter in amber. No title, transparent.
Writes examples/AOP1/aop_promoter_swap.{png,svg}.    python defense_slides/make_aop_promoter_swap.py (env kmate)."""
import os
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow, FancyArrowPatch

mpl.rcParams["font.family"] = "sans-serif"
mpl.rcParams["font.sans-serif"] = ["Nimbus Sans", "DejaVu Sans", "Arial"]
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "examples", "AOP1")

C_ALK, C_OHA, C_PROM, C_EVT = "#C0392B", "#2E7D32", "#D4A017", "#1F6FB2"
PX = 4.1                                                   # promoter x (shared by both rows)

fig, ax = plt.subplots(figsize=(9.0, 3.9))
ax.set_xlim(0, 13.2); ax.set_ylim(0, 6.4); ax.axis("off")

def promoter(y):                                          # bent arrow = the AOP2 leaf promoter / TSS
    ax.plot([PX, PX], [y - 0.1, y + 0.55], color=C_PROM, lw=3, solid_capstyle="round", zorder=4)
    ax.add_patch(FancyArrowPatch((PX, y + 0.55), (PX + 0.72, y + 0.55), arrowstyle="-|>",
                                 mutation_scale=16, lw=3, color=C_PROM, zorder=4))

def gene(y, col, name):                                   # block arrow = the gene driven by that promoter
    ax.add_patch(FancyArrow(PX + 0.35, y, 2.25, 0, width=0.34, head_width=0.62, head_length=0.55,
                            length_includes_head=True, color=col, zorder=3))
    ax.text(PX + 1.4, y, name, ha="center", va="center", fontsize=14, color="white",
            fontstyle="italic", fontweight="bold", zorder=5)

def product(y, col, txt):
    ax.add_patch(FancyArrowPatch((PX + 2.75, y), (PX + 3.5, y), arrowstyle="-|>", mutation_scale=16, lw=2, color="0.4"))
    ax.text(PX + 3.65, y, txt, ha="left", va="center", fontsize=18, color=col, fontweight="bold")

# reference / alkenyl (top)
yr = 4.55
ax.text(0.15, yr + 0.2, "Reference allele", ha="left", va="center", fontsize=13, color="0.3", fontweight="bold")
ax.text(0.15, yr - 0.45, "functional AOP2", ha="left", va="center", fontsize=10.5, color="0.5")
promoter(yr); gene(yr, C_ALK, "AOP2"); product(yr, C_ALK, "Alkenyl")

# 22 kb event / hydroxyalkyl (bottom)
ye = 1.5
ax.text(0.15, ye + 0.2, "22 kb event", ha="left", va="center", fontsize=13, color=C_EVT, fontweight="bold")
ax.text(0.15, ye - 0.45, "AOP3 duplicated ×3", ha="left", va="center", fontsize=10.5, color="0.5")
promoter(ye); gene(ye, C_OHA, "AOP3"); product(ye, C_OHA, "Hydroxyalkyl")
ax.text(PX + 1.4, ye - 0.75, "AOP2 copies keep coding but lose this promoter", ha="center", va="center",
        fontsize=9, color="0.55")

# the swap: curved arrow from the reference promoter down to the event promoter
ax.add_patch(FancyArrowPatch((PX - 0.2, yr - 0.1), (PX - 0.2, ye + 0.6), connectionstyle="arc3,rad=0.3",
                             arrowstyle="-|>", mutation_scale=16, lw=1.8, color="0.45", ls=(0, (4, 2))))
ax.text(1.55, (yr + ye) / 2 + 0.15, "inversion +\nduplication\nswaps the gene\nbehind the\npromoter",
        ha="center", va="center", fontsize=9.5, color="0.4", linespacing=1.15)

# amber key for the promoter glyph
ax.text(PX + 0.1, yr + 1.15, "AOP2 leaf promoter", ha="left", va="center", fontsize=11, color=C_PROM, fontweight="bold")

os.makedirs(OUT, exist_ok=True)
for ext in ("png", "svg"):
    fig.savefig(os.path.join(OUT, f"aop_promoter_swap.{ext}"), dpi=200, transparent=True, bbox_inches="tight", pad_inches=0.12)
print("wrote examples/AOP1/aop_promoter_swap.{png,svg}")
