#!/usr/bin/env python
"""Genome-wide Manhattans of every climate axis that found a candidate, with the candidate marked.

One row per significant axis of the gene's lead unit (v2_unit_evidence `gea_sig_axes`, best axis first). Each row is a
whole-genome Manhattan drawn upside down (-log10 p grows downward from the top edge), chromosomes in alternating greys,
SNPs grey; ONLY the lead's own class is added in colour (an SV lead: SNPs + SVs; an indel lead: SNPs + indels), every unit of that class above the cutoff, filled once it clears its class Bonferroni; dashed = that class's Bonferroni, dotted = SNP, and a vertical red
line at the candidate's position so where it falls genome-wide can be read on every axis at once. The lead unit is
circled on every axis row. Only points with -log10 p >= --min-nlp (default 2.5) are drawn. LFMM, gen 9, tile_cr50, raw p (lambda not applied).

Usage: PY plot_axes_manhattan.py SYM [SYM ...] [--outdir DIR] [--min-nlp 2.5]   (default: the gene's folder in genes/top_candidates/ or genes/unranked/)
env: kmate. Compute node (reads the per-axis scan tables, ~1.8M SNPs each).
"""
import os, sys, json, argparse
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
GENES = os.path.dirname(HERE)
sys.path.insert(0, os.path.dirname(GENES)); sys.path.insert(0, HERE)
import lib                                                       # noqa: E402
TILE = lib.GEA_TILE                 # tile_cr50{lib.VSUF} (KMATE_PANEL)
V2 = lib.V2_LIST
LEN = {"Chr1": 30427671, "Chr2": 19698289, "Chr3": 23459830, "Chr4": 18585056, "Chr5": 26975502}   # TAIR10
OFF, acc = {}, 0
for k, v in LEN.items():
    OFF[k] = acc; acc += v + 1_500_000
TOTAL = acc
BONF = {}                          # (class, axis) -> -log10(0.05 / rows of that table), set by load()
ALT = {"Chr1": 0, "Chr2": 1, "Chr3": 0, "Chr4": 1, "Chr5": 0}          # alternating shade per chromosome
SNPC = ("#3B4048", "#9AA3AD")
CLSC = {"sv": ("#C0392B", "#E8A59B"), "smallindel": ("#D9730D", "#F2BE8A")}
MIN_NLP = 2.5                      # grey points below this are not drawn (override: --min-nlp)


def load(cls, ax):
    cols = ["chrom", "pos", "pval"] + (["unit"] if cls == "sv" else ["ref_len", "alt_len"] if cls != "snp" else [])
    d = pd.read_csv(f"{TILE}/lfmm_{cls}_gen9_{ax}.csv", usecols=cols)
    BONF[(cls, ax)] = -np.log10(0.05 / len(d))                   # per class x axis, this panel version's test count
    d["nlp"] = -np.log10(d.pval.clip(lower=1e-300))
    d = d[d.nlp >= MIN_NLP].copy()
    d["x"] = d.chrom.map(OFF) + d.pos
    return d


ROOTS = ("top_candidates/top_top_candidates", "top_candidates", "unranked", "ranked", "top_snps", "snps_candidate_ranked")                      # dossier folders live in either tree


def find_folder(sym):
    """full path of the gene's dossier folder <rank>_<SYM>, in top_candidates/ or unranked/"""
    for r in ROOTS:
        d = f"{GENES}/{r}"
        hit = [x for x in sorted(os.listdir(d)) if x.endswith("_" + sym)] if os.path.isdir(d) else []
        if not hit and os.path.isdir(d):                      # an AGI for a folder named by its catalog symbol
            hit = [x for x in sorted(os.listdir(d)) if os.path.exists(f"{d}/{x}/candidate.json")
                   and json.load(open(f"{d}/{x}/candidate.json")).get("gene", "").upper() == sym.upper()]
        if hit: return f"{d}/{hit[0]}"
    if os.path.isdir(sym):                                    # a folder path (a dossier nested in another)
        return os.path.abspath(sym)
    raise FileNotFoundError(f"no dossier folder for {sym} in {ROOTS}")


def one(sym, outdir=None):
    c = json.load(open(f"{find_folder(sym)}/candidate.json"))
    U = pd.read_csv(f"{V2}/v2_unit_evidence.csv", low_memory=False, usecols=["unit", "gea_sig_axes", "gea_best_axis"])
    u = U[U.unit == c["unit"]].iloc[0] if c.get("unit") is not None and (U.unit == c["unit"]).any() else None
    axes = str(u.gea_sig_axes).split(",") if u is not None and isinstance(u.gea_sig_axes, str) else [c["axis"]]
    if c.get("axes"):                                            # a dossier can list its own axes (SNP leads carry no unit)
        axes = list(c["axes"])
    if c["axis"] in axes:
        axes = [c["axis"]] + [a for a in axes if a != c["axis"]]
    # MNP leads are drawn with the indel scan; a SNP lead is circled on the SNP side and SVs are mirrored below it
    cls_lead = "sv" if c["vclass"] in ("sv", "snp") else "smallindel"
    xlead = OFF[c["chrom"]] + c["pos"]
    fig, axs = plt.subplots(len(axes), 1, figsize=(11, 1.9 * len(axes) + 0.5), sharex=True)
    axs = np.atleast_1d(axs)
    ymax = 0
    D = {}
    for a in axes:
        D[a] = {cl: load(cl, a) for cl in ("snp", cls_lead)}
        ymax = max(ymax, *(d.nlp.max() for d in D[a].values() if len(d)))
    ymax_s = np.ceil(max(D[a]["snp"].nlp.max() for a in axes) + 0.5)
    ymax_c = np.ceil(max(D[a][cls_lead].nlp.max() for a in axes) + 0.5)
    for ax, a in zip(axs, axes):
        # MIRRORED Manhattan (user's reference): SNPs above the zero line, the lead's own class below it (an SV lead: SNPs + SVs;
        # an indel lead: SNPs + indels). Chromosomes alternate dark / light. The red vertical line marks only THIS candidate.
        snp, cl_d = D[a]["snp"], D[a][cls_lead]
        ax.scatter(snp.x, snp.nlp, s=1.4, c=[SNPC[ALT[k]] for k in snp.chrom], linewidths=0, rasterized=True, zorder=2)
        ax.scatter(cl_d.x, -cl_d.nlp, s=5 if cls_lead == "sv" else 3, c=[CLSC[cls_lead][ALT[k]] for k in cl_d.chrom],
                   linewidths=0, zorder=3)
        ax.axhline(0, color="black", lw=0.8, zorder=1)
        ax.axhline(BONF[("snp", a)], ls=(0, (4, 3)), lw=0.8, color="#444")
        ax.axhline(-BONF[(cls_lead, a)], ls=(0, (4, 3)), lw=0.8, color=CLSC[cls_lead][0])
        ax.axvline(xlead, color="#b2182b", lw=1.0, zorder=5)
        d = D[a][cls_lead]
        if d is not None and len(d) and c["vclass"] != "snp":
            if cls_lead == "sv" and c.get("unit") is not None:
                m = d[d.unit == c["unit"]]
            else:
                m = d[(d.chrom == c["chrom"]) & (d.pos == c["pos"]) & (d.ref_len == c["ref_len"]) & (d.alt_len == c["alt_len"])]
            if len(m) and c["vclass"] != "snp":
                ax.scatter(m.x, -m.nlp, s=70, facecolor="none", edgecolor="#b2182b", linewidths=1.4, zorder=6)
        if c["vclass"] == "snp":
            m = snp[(snp.chrom == c["chrom"]) & (snp.pos == c["pos"])]
            if len(m):
                ax.scatter(m.x, m.nlp, s=70, facecolor="none", edgecolor="#b2182b", linewidths=1.4, zorder=6)
        ax.set_ylim(-ymax_c, ymax_s)
        tk = [t for t in ax.get_yticks() if -ymax_c <= t <= ymax_s]; ax.set_yticks(tk); ax.set_yticklabels([f"{abs(t):g}" for t in tk])
        ax.set_xlim(-1e6, TOTAL - 1.5e6)
        ax.annotate(a, (0.005, 0.93), xycoords="axes fraction", ha="left", va="top", fontsize=9, color="#444")
        ax.set_ylabel(r"$-\log_{10}p$   " + ("SV ↓  SNP ↑" if cls_lead == "sv" else "indel ↓  SNP ↑"), fontsize=7.5)
        ax.tick_params(labelsize=7)
        for sp in ("right", "bottom"):
            ax.spines[sp].set_visible(False)
        ax.xaxis.set_visible(False)
    axs[-1].xaxis.set_visible(True)
    axs[-1].spines["bottom"].set_visible(True)
    axs[-1].set_xticks([OFF[k] + LEN[k] / 2 for k in LEN]); axs[-1].set_xticklabels(list(LEN), fontsize=8)
    axs[-1].tick_params(axis="x", length=0)
    fig.subplots_adjust(hspace=0.12, left=0.06, right=0.995, top=0.995, bottom=0.07)
    base = f"{outdir or find_folder(sym)}/manhattan_axes"
    for ext in ("png", "pdf"):
        lib.save_unlinked(fig, f"{base}.{ext}", dpi=200)           # never write over a (hard-linked) file in place
    print(f"{sym}: {len(axes)} axes ({', '.join(axes)}) -> {base}.png")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("syms", nargs="+"); ap.add_argument("--outdir"); ap.add_argument("--min-nlp", type=float, default=MIN_NLP)
    a = ap.parse_args(); MIN_NLP = a.min_nlp
    for s in a.syms:
        one(s, a.outdir)
