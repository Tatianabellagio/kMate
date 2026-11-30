"""Chapter 3 defense slide, what genes carry coding SVs: enrichment of gene families against length-matched genes, from the table
behind the paper's text (r1_sv_negative_selection/results/sv_adaptive_arch3v2/cds_matched_families.csv). Colours and markers as the
burden slides: filled when p < 0.05 in that table.
    python defense_slides/make_gene_family_slide.py       (env basic, seconds)
Output: defense_slides/purifying_selection/gene_families_{1,2}.{svg,png}
  1 TE-content coding SVs; 2 adds non-TE coding SVs
Output: defense_slides/purifying_selection/gene_families_significant.{svg,png}: only the estimates with p < 0.05, and their families
"""
import os
import sys

import pandas as pd
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import slide_style as S  # noqa: E402

TOPIC = "purifying_selection"
T = pd.read_csv(f"{S.G}/r1_sv_negative_selection/results/sv_adaptive_arch3v2/cds_matched_families.csv")
TE, NON = "#2A4A24", "#94AF8E"                               # the burden slides' TE and non-TE coding colours
ROWS = [("F-box", "F-box"), ("receptor-like kinase / LRR", "Receptor-like kinase / LRR"), ("NLR disease resistance", "NLR disease resistance"),
        ("defensin-like / small secreted", "Defensin-like"), ("cytochrome P450", "Cytochrome P450"), ("PPR", "PPR"),
        ("uncharacterised", "Uncharacterised"), ("no name", "Unnamed gene"), ("other named", "Other named genes")]
SETS = [("TE content", TE, "o", 0.0), ("non-TE content", NON, "^", -0.24)]
assert set(k for k, _ in ROWS) == set(T.family)


def draw(step):
    fig = S.frame()
    a = fig.add_axes([0.28, 0.13, 0.52, 0.72])
    a.axvline(1, color="0.45", lw=1.2, ls=(0, (3, 2)), zorder=1)
    for i, (fam, lab) in enumerate(ROWS):
        y = len(ROWS) - 1 - i
        for st, col, mk, dy in SETS[:step]:
            r = T[(T.set == st) & (T.family == fam)].iloc[0]
            a.scatter([r.ratio], [y + dy], s=170, marker=mk, color=col if r.p < 0.05 else "white", edgecolor=col, linewidth=2.2, zorder=3)
        a.text(0.42, y, lab, ha="right", va="center", fontsize=16, color=S.TXT)
    a.set_xscale("log", base=2); a.set_xlim(0.45, 5); a.set_ylim(-0.7, len(ROWS) - 0.4)
    a.set_xticks([0.5, 1, 2, 4]); a.set_xticklabels(["0.5×", "1×", "2×", "4×"], fontsize=14); a.minorticks_off()
    a.set_yticks([]); a.tick_params(axis="x", length=0, pad=6)
    for sp in ("left", "bottom"):
        a.spines[sp].set_visible(False)
    a.set_xlabel("Enrichment vs genes of the same coding length", fontsize=16, labelpad=8)
    hs = [plt.Line2D([], [], marker="o", ls="", color=TE, ms=10, label="TE coding SVs"),
          plt.Line2D([], [], marker="^", ls="", color=NON, ms=10, label="non-TE coding SVs"),
          plt.Line2D([], [], marker="s", ls="", mfc="white", mec="0.3", ms=9, label="open: p of 0.05 or more")]
    leg = fig.legend(handles=hs, loc="lower center", bbox_to_anchor=(0.54, 0.875), ncol=3, frameon=False, fontsize=13.5, handletextpad=0.2, columnspacing=1.5)
    if step == 1:                                            # same legend in every build, what is not drawn hidden
        leg.legend_handles[1].set_alpha(0); leg.get_texts()[1].set_alpha(0)
    S.save(fig, TOPIC, f"gene_families_{step}")


def significant():
    T2 = T[T.set.isin([x[0] for x in SETS]) & (T.p < 0.05)]
    rows = [(k, l) for k, l in ROWS if k in set(T2.family)]
    fig = S.frame()
    a = fig.add_axes([0.28, 0.2, 0.52, 0.58])
    a.axvline(1, color="0.45", lw=1.2, ls=(0, (3, 2)), zorder=1)
    for i, (fam, lab) in enumerate(rows):
        y = len(rows) - 1 - i
        for st, col, mk, dy in SETS:
            r = T2[(T2.set == st) & (T2.family == fam)]
            if len(r):
                a.scatter(r.ratio, [y + dy * 0.7], s=210, marker=mk, color=col, edgecolor=col, linewidth=2.2, zorder=3)
        a.text(0.42, y, lab, ha="right", va="center", fontsize=18, color=S.TXT)
    a.set_xscale("log", base=2); a.set_xlim(0.45, 5); a.set_ylim(-0.6, len(rows) - 0.4)
    a.set_xticks([0.5, 1, 2, 4]); a.set_xticklabels(["0.5×", "1×", "2×", "4×"], fontsize=15); a.minorticks_off()
    a.set_yticks([]); a.tick_params(axis="x", length=0, pad=6)
    for sp in ("left", "bottom"):
        a.spines[sp].set_visible(False)
    a.set_xlabel("Enrichment vs genes of the same coding length", fontsize=17, labelpad=8)
    hs = [plt.Line2D([], [], marker="o", ls="", color=TE, ms=11, label="TE coding SVs"),
          plt.Line2D([], [], marker="^", ls="", color=NON, ms=11, label="non-TE coding SVs")]
    fig.legend(handles=hs, loc="lower center", bbox_to_anchor=(0.54, 0.8), ncol=2, frameon=False, fontsize=15, handletextpad=0.2, columnspacing=1.8)
    S.save(fig, TOPIC, "gene_families_significant")
    print(T2.round(4).to_string(index=False))


if __name__ == "__main__":
    print(T[T.set.isin(["TE content", "non-TE content"])].round(3).to_string(index=False))
    for s_ in (1, 2):
        draw(s_)
    significant()
