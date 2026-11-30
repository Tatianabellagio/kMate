"""Clean AOP pathway schematic: the methylsulfinyl precursor branches to alkenyl (AOP2) or hydroxyalkyl (AOP3),
and stays methylsulfinyl when neither enzyme is active. Colours match the chemotype bar on the AOP slide
(alkenyl red, hydroxyalkyl green, methylsulfinyl purple) and the enzyme label takes its product's colour.
No title, transparent. Writes examples/AOP1/aop_pathway.{png,svg}.
    python defense_slides/make_aop_pathway.py        (env kmate; no panel data, runs anywhere)."""
import os
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch

mpl.rcParams["font.family"] = "sans-serif"
mpl.rcParams["font.sans-serif"] = ["Nimbus Sans", "DejaVu Sans", "Arial"]
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "examples", "AOP1")

C_MSO, C_ALK, C_OHA = "#7D3C98", "#C0392B", "#2E7D32"

fig, ax = plt.subplots(figsize=(8.2, 3.6))
ax.set_xlim(0, 12.2); ax.set_ylim(0, 6); ax.axis("off")

# precursor (left)
ax.text(0.15, 3.25, "Methylsulfinyl", ha="left", va="center", fontsize=22, color=C_MSO, fontweight="bold")
ax.text(0.15, 2.45, "aliphatic glucosinolate precursor", ha="left", va="center", fontsize=11.5, color="0.45")

bx, by = 4.7, 3.25
# AOP2 -> alkenyl (up), AOP3 -> hydroxyalkyl (down)
for (ex, ey), col, enz, enz_y, prod, pv in [
        ((8.7, 4.95), C_ALK, "AOP2", 4.45, "Alkenyl", "bottom"),
        ((8.7, 1.55), C_OHA, "AOP3", 2.05, "Hydroxyalkyl", "top")]:
    ax.add_patch(FancyArrowPatch((bx, by), (ex, ey), arrowstyle="-|>", mutation_scale=26,
                                 lw=2.6, color="0.3", shrinkA=2, shrinkB=8))
    ax.text((bx + ex) / 2 + 0.1, enz_y, enz, ha="center", va=pv, fontsize=16,
            color=col, fontstyle="italic", fontweight="bold")
    ax.text(ex + 0.25, ey, prod, ha="left", va="center", fontsize=20, color=col, fontweight="bold")

# third outcome: no active enzyme -> stays methylsulfinyl
ax.text(bx - 0.05, 0.42, "no active AOP enzyme  →  stays methylsulfinyl  (e.g. Col-0)",
        ha="center", va="center", fontsize=11, color="0.5")

os.makedirs(OUT, exist_ok=True)
for ext in ("png", "svg"):
    fig.savefig(os.path.join(OUT, f"aop_pathway.{ext}"), dpi=200, transparent=True,
                bbox_inches="tight", pad_inches=0.12)
print("wrote examples/AOP1/aop_pathway.{png,svg}")
