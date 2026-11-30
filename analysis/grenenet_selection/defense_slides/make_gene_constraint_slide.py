"""Chapter 3 defense slide, are genes with coding SVs less constrained: median piN/piS against genes matched on coding length and
rosette expression, from the table behind the paper's supplementary figure (burden/figures.ipynb, coding_gene_constraint;
r1_sv_negative_selection/results/sv_adaptive_arch3v2/cds_gene_evolution_checks.csv). Coding SVs of any content.
    python defense_slides/make_gene_constraint_slide.py       (env basic, seconds)
Output: defense_slides/purifying_selection/gene_constraint.{svg,png}
"""
import os
import sys

import pandas as pd
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import slide_style as S  # noqa: E402

TOPIC = "purifying_selection"
R = f"{S.G}/r1_sv_negative_selection/results/sv_adaptive_arch3v2"
C = pd.read_csv(f"{R}/cds_gene_evolution_checks.csv"); C = C[C.measure == "pnps"].set_index("founders")
CDS = "#3F6B35"                                              # the burden slides' coding colour
ROWS = [("all", "All founders"), ("noncarriers", "Without SV carriers")]

fig = plt.figure(figsize=(6.6, 3.6))
a = fig.add_axes([0.34, 0.24, 0.6, 0.52])
for i, (k, lab) in enumerate(ROWS):
    y, r = len(ROWS) - 1 - i, C.loc[k]
    a.plot([r.lo, r.hi], [y, y], color="0.55", lw=2.0, zorder=2)
    a.scatter([r.matched_median], [y], s=140, color="white", edgecolor="0.4", linewidth=2.0, zorder=3)
    a.scatter([r.hit_median], [y], s=150, color=CDS, zorder=4)
    a.text(-0.012, y, lab, ha="right", va="center", fontsize=15, color=S.TXT, transform=a.get_yaxis_transform())
a.set_xlim(0.2, 0.5); a.set_ylim(-0.6, len(ROWS) - 0.4); a.set_yticks([])
a.set_xticks([0.2, 0.3, 0.4, 0.5]); a.tick_params(axis="x", labelsize=14, length=0, pad=6)
for sp in ("left", "bottom"):
    a.spines[sp].set_visible(False)
a.set_xlabel("Median πN/πS", fontsize=16, labelpad=6)
hs = [plt.Line2D([], [], marker="o", ls="", color=CDS, ms=11, label="genes with a coding SV"),
      plt.Line2D([], [], marker="o", ls="-", color="0.55", mfc="white", mec="0.4", mew=2, ms=10, lw=2, label="matched genes")]
fig.legend(handles=hs, loc="upper center", bbox_to_anchor=(0.56, 1.0), ncol=2, frameon=False, fontsize=13.5, handletextpad=0.3, columnspacing=1.4)
S.save(fig, TOPIC, "gene_constraint")
print(C[["n_hit", "hit_median", "matched_median", "lo", "hi", "ratio", "p"]].round(3).to_string())
