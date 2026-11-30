"""Chapter 3 defense slides, overview of the climate scan (GEA): which classes find which regions, how well SNPs tag SVs, and where
the SV hits fall. All counts come from the GEA's master tables (genes/convergence/results_arch3v2) and the tagging tables
(r3_persite_gwas/results/sv_snp_ld_v2_arch3v2), nothing is re-estimated. Transparent background (slide_style).
    python defense_slides/make_gea_overview_slides.py     (env basic, seconds)
Frames (defense_slides/geas/):
  gea_venn              significant LD blocks per class, areas proportional to counts (class_signal_blocks.csv)
  sv_tagging_{1,2}      share of SV events whose best SNP within 50 kb reaches r2 of x or more, with a dotted guide and the share at r2 0.95 (testable events, at least 2 carriers of
                        the minor allele, called in at least 50% of founders): 1 short-read SNPs; 2 adds pangenome panel SNPs
  gea_enrichment_{1,2}  odds ratio of being a hit (gea_results_numbers.csv), slide version: 1 by location (CDS, UTR, intron, promoter,
                        intergenic at any distance); 2 adds SVs made of a TE. The full region table is the paper's
"""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib_venn import venn3

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import slide_style as S  # noqa: E402

TOPIC = "geas"
GC = f"{S.G}/genes/convergence/results_arch3v2"
LD = f"{S.G}/r3_persite_gwas/results/sv_snp_ld_v2_arch3v2"
SNP, INDEL, SV = "#BDBDBD", "#8CC98C", "#1B5E20"
NF = 231


def venn():
    b = pd.read_csv(f"{GC}/class_signal_blocks.csv")
    A, I, V = (set(b[b.variant_class == c].block) for c in ("snp", "smallindel", "sv"))
    N = pd.read_csv(f"{GC}/gea_results_numbers.csv").set_index("key")
    assert len(A | I | V) == N.value["blocks_any_class"] and len(V - A - I) == N.value["blocks_sv_only"]
    assert len((I | V) - A) == N.numerator["blocks_not_snp"]
    sub = (len(A - I - V), len(I - A - V), len(A & I - V), len(V - A - I), len(A & V - I), len(I & V - A), len(A & I & V))
    fig = plt.figure(figsize=(7.2, 6.2)); a = fig.add_axes([0.02, 0.02, 0.96, 0.96])
    v = venn3(subsets=sub, set_labels=("SNPs", "Small indels", "SVs"), set_colors=(SNP, INDEL, SV), alpha=0.65, ax=a)
    for pid, col in {"100": SNP, "010": INDEL, "001": SV, "110": "#8FA88F", "101": "#7E8F7E", "011": "#5E9E68", "111": "#5C7F5C"}.items():
        p = v.get_patch_by_id(pid)
        p.set_facecolor(col); p.set_alpha(0.75); p.set_edgecolor("white"); p.set_linewidth(1.2)
    for t in v.subset_labels:
        if t is not None:
            t.set_fontsize(16); t.set_text(f"{int(t.get_text()):,}")
    for t in v.set_labels:
        t.set_fontsize(19)
    v.get_label_by_id("001").set_color("white")
    S.save(fig, TOPIC, "gea_venn")
    print("venn", dict(zip(("SNP", "indel", "SNP+indel", "SV", "SNP+SV", "indel+SV", "all"), sub)))


def tagging():
    p, s = [], []
    for c in ("Chr1", "Chr2", "Chr3", "Chr4", "Chr5"):
        zp, zs = (np.load(f"{LD}/tagging_svevent_{k}_{c}.npz", allow_pickle=True) for k in ("panel", "shortread"))
        assert np.array_equal(zp["pos"], zs["pos"]) and len(zp["pos"]) > 0
        mac = np.minimum(zp["ac"], zp["an"] - zp["ac"])
        keep = (mac >= 2) & (100 * zp["an"] / NF >= 50)
        p.append(zp["best_r2"][keep]); s.append(zs["best_r2"][keep])
    p, s = np.concatenate(p), np.concatenate(s)
    p, s = p[~np.isnan(p)], s[~np.isnan(s)]
    xs = np.linspace(0, 1, 2001)
    surv = lambda v: (v.size - np.searchsorted(np.sort(v), xs, "left")) / v.size
    at = lambda v: 100 * (v >= 0.95).mean()
    print(f"tagging: n panel {p.size:,}, short-read {s.size:,}; r2>=0.95 panel {at(p):.1f}%, short-read {at(s):.1f}%")
    for step in (1, 2):
        fig = plt.figure(figsize=(7.2, 5.2)); a = fig.add_axes([0.14, 0.16, 0.6, 0.78])
        curves = [(s, "0.55", "0.4", "Phase 1\nshort-read SNPs")] + ([(p, SV, SV, "Pangenome\nSNPs")] if step == 2 else [])
        for v, col, tcol, lab in curves:
            a.plot(xs, surv(v), color=col, lw=3.2)
            a.text(1.03, at(v) / 100, lab, color=tcol, fontsize=15, ha="left", va="center", clip_on=False)
            # where the curve crosses r2 = 0.95: dotted guide to the y axis, with the share as the headline number
            a.plot([0, 0.95], [at(v) / 100] * 2, color="0.6", lw=1.1, ls=(0, (1, 2)), zorder=0)
            a.text(0.02, at(v) / 100 + 0.015, f"{at(v):.0f}%", color=tcol, fontsize=17, ha="left", va="bottom")
        a.axvline(0.95, color="0.45", lw=1.1, ls=(0, (3, 2)), zorder=0)
        a.set_xlim(0, 1); a.set_ylim(0, 1.02); a.set_yticks([0, .25, .5, .75, 1]); a.set_yticklabels(["0%", "25%", "50%", "75%", "100%"])
        a.tick_params(labelsize=14, length=0)
        for sp in ("left", "bottom"):
            a.spines[sp].set_visible(False)
        a.set_xlabel("LD with the best nearby SNP ($r^2$)", fontsize=17); a.set_ylabel("SV events at or above this LD", fontsize=17)
        S.save(fig, TOPIC, f"sv_tagging_{step}")


def enrichment():
    """Slide version of the region enrichment: gene-structure order, intergenic at any distance (proximal + gene desert pooled),
    no reference-TE location row (it repeats the TE-content result); the paper keeps the full table."""
    N = pd.read_csv(f"{GC}/gea_results_numbers.csv").set_index("key").value
    REG = {"cds": ("Coding sequence", "#3F6B35"), "utr": ("UTR", "#8A7A2A"), "intron": ("Intron", "#6A5A9A"),
           "promoter": ("Promoter", "#2F7A80"), "intergenic_any": ("Intergenic", "#777777")}
    rows = [(lab, c, N[f"region_{k}_or"], N[f"region_{k}_ci_lo"], N[f"region_{k}_ci_hi"], N[f"region_{k}_p"]) for k, (lab, c) in REG.items()]
    te = ("SV made of a TE", "#A0582A", N["content_TE_or"], N["content_TE_ci_lo"], N["content_TE_ci_hi"], N["content_TE_p"])
    print("enrichment", [(r[0], round(r[2], 2), round(r[3], 2), round(r[4], 2), r[5]) for r in rows + [te]])
    ys = {r[0]: 6 - i for i, r in enumerate(rows)}; ys[te[0]] = 0          # a gap row between location and content
    for step in (1, 2):
        fig = plt.figure(figsize=(8.6, 5.4)); a = fig.add_axes([0.3, 0.16, 0.65, 0.78])
        for r in rows + ([te] if step == 2 else []):
            lab, col, o, lo, hi, p = r; y = ys[lab]
            a.plot([lo, hi], [y, y], color=col, lw=3, solid_capstyle="round", zorder=2)
            a.scatter([o], [y], s=170, marker="o" if r is te else "s", color=col if p < 0.05 else "white", edgecolor=col, linewidth=2.2, zorder=3)
            a.text(-0.02, y, lab, transform=a.get_yaxis_transform(), ha="right", va="center", fontsize=16, color=S.TXT)
        a.axvline(1, color="0.45", lw=1.2, ls=(0, (3, 2)), zorder=1)
        a.set_xscale("log", base=2); a.set_xlim(0.11, 2.5); a.set_ylim(-0.6, 6.6); a.set_yticks([])
        a.set_xticks([0.125, 0.25, 0.5, 1, 2]); a.set_xticklabels(["⅛", "¼", "½", "1", "2"], fontsize=15); a.minorticks_off(); a.tick_params(axis="x", length=0, pad=6)
        for sp in ("left", "bottom"):
            a.spines[sp].set_visible(False)
        a.set_xlabel("Odds ratio of being a climate-associated SV", fontsize=16)
        fig.text(0.95, 0.985, "Open marker: p of 0.05 or more", ha="right", va="top", fontsize=12, color="0.35")
        S.save(fig, TOPIC, f"gea_enrichment_{step}")


if __name__ == "__main__":
    venn(); tagging(); enrichment()
