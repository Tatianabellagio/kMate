"""Chapter 3 defense slide, committee question "would a SNP-only scan really miss 43% of the climate regions, or is it
thresholds?". Reads genes/convergence/results_arch3v2/sv_vs_snp_positive/threshold/threshold_overlap.csv
(snp_threshold_overlap.py; nothing re-estimated here), the same-block window only.
Line 1, the 909 blocks only indels / SVs flag, share with a SNP signal in the same block and axis as the SNP threshold is
relaxed below its Bonferroni; dashed = chance (random blocks matched on block size and axis set); dotted marker = the SV
Bonferroni level on the SNP scale. Line 2 (frame 2), the mirror, SNP-only blocks recovered by indels / SVs.
    python defense_slides/make_threshold_overlap_slide.py     (env basic or kmate, seconds)
Frames (defense_slides/geas/): threshold_overlap_1, threshold_overlap_2. Transparent background (slide_style).
"""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import slide_style as S  # noqa: E402

TOPIC = "geas"
F = f"{S.G}/genes/convergence/results_arch3v2/sv_vs_snp_positive/threshold/threshold_overlap.csv"
NOT_SNP, SNP_ONLY = "not-SNP blocks, recovered by SNPs", "SNP-only blocks, recovered by indels / SVs"
SV_GREEN, SNP_GRAY = "#1B5E20", "#7A7A7A"
SNP_BAR, SV_BAR = 7.585, 5.687                                   # -log10 Bonferroni of the SNP and SV scans (0.05 / 1,923,468 and 0.05 / 24,308)


def main():
    T = pd.read_csv(F)
    T = T[T.window == "same block"].sort_values("orders_below_bar")
    a = T[T.panel == NOT_SNP]; b = T[T.panel == SNP_ONLY]
    assert a.n_blocks.iat[0] == 909, a.n_blocks.iat[0]
    sv_mark = SNP_BAR - SV_BAR                                     # the SV bar, in orders below the SNP bar
    for step in (1, 2):
        fig = S.frame(); ax = fig.add_axes([0.10, 0.16, 0.62, 0.76])
        rows = [(a, SV_GREEN, "Regions only indels / SVs flag\nSNP signal in the same block")]
        if step == 2:
            rows.append((b, SNP_GRAY, "Regions only SNPs flag\nindel / SV signal in the same block"))
        for d, c, lab in rows:
            x = d.orders_below_bar.to_numpy()
            ax.fill_between(x, d.recovered_lo * 100, d.recovered_hi * 100, color=c, alpha=0.18, lw=0)
            ax.plot(x, d.recovered * 100, color=c, lw=3, label=lab)
            ax.plot(x, d.chance * 100, color=c, lw=1.8, ls=(0, (4, 3)))
        ax.axvline(sv_mark, color=S.GRAY, lw=1.2, ls=(0, (1, 2)))
        ax.text(sv_mark + 0.06, 97, "SNP threshold\nat the SV level", color=S.GRAY, fontsize=12, va="top")
        r2 = a[np.isclose(a.orders_below_bar, 2)].iloc[0]
        ax.plot([2, 2], [r2.recovered * 100, r2.chance * 100], "o", color=SV_GREEN, ms=8, zorder=5)
        ax.annotate(f"{r2.recovered * 100:.0f}%", (2, r2.recovered * 100), xytext=(1.55, r2.recovered * 100 + 9),
                    color=SV_GREEN, fontsize=17, fontweight="bold", arrowprops=dict(arrowstyle="-", color=SV_GREEN, lw=1))
        ax.annotate(f"chance {r2.chance * 100:.0f}%", (2, r2.chance * 100), xytext=(2.35, r2.chance * 100 + 14),
                    color=SV_GREEN, fontsize=13, arrowprops=dict(arrowstyle="-", color=SV_GREEN, lw=1))
        xt = np.arange(0, 6.01, 1)
        ax.set_xticks(xt); ax.set_xticklabels(["Bonferroni", "10×", "100×", "1,000×", "10⁴×", "10⁵×", "10⁶×"])
        ax.set_xlim(0, 6); ax.set_ylim(0, 100)
        ax.set_xlabel("Threshold relaxed below the class's own Bonferroni")
        ax.set_ylabel("Regions recovered (%)")
        h, l = ax.get_legend_handles_labels()
        h.append(plt.Line2D([], [], color=S.GRAY, lw=1.8, ls=(0, (4, 3)))); l.append("Chance, random blocks\nmatched on size and axes")
        fig.legend(h, l, loc="center left", bbox_to_anchor=(0.74, 0.55), fontsize=13, labelspacing=1.2)
        S.save(fig, TOPIC, f"threshold_overlap_{step}")
    print(a[a.orders_below_bar.isin([0, 1, 2, 3, 4])][["orders_below_bar", "recovered", "chance"]].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
