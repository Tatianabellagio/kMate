#!/usr/bin/env python
"""GS-AOP locus in five genomes (Col-0, an alkenyl Col-order accession, a carrier, the +23,562 bp allele and an
unrelated hydroxyalkyl rearrangement): gene copies from aop_copies.csv (>= 80% of the gene), arrows in genome
orientation, hollow = reading frame broken (miniprot: frameshift, stop, or start codons missing); grey ticks = the
Col-0 AOP2 promoter segment. No titles, no bold. Writes 177_AOP1/aop_locus_structure.{png,pdf} (new files)."""
import os, subprocess
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = f"{HERE}/out"; FOLD = os.path.dirname(HERE)
MM2 = "/global/home/users/tbellg/miniforge3/envs/kmate/bin/minimap2"
SHOW = [("TAIR10", "Col-0 reference", "methylsulfinyl"), ("100047", "Gel-1 non-carrier", "alkenyl"),
        ("100988", "Ra-0 carrier", "hydroxyalkyl"), ("100759", "Ler-1 +23.6 kb allele", "hydroxyalkyl"),
        ("100728", "Anz-0 non-carrier", "hydroxyalkyl")]
COL = {"AOP3": "#2E7D32", "AOP2": "#C0392B", "AOP1": "#E67E22", "AT4G03040": "0.6", "AT4G03063": "0.75", "BSL1": "0.45"}
GSTRAND = {"AT4G03040": 1, "AOP3": 1, "AOP2": -1, "AT4G03063": 1, "AOP1": 1, "BSL1": -1}   # Col-0 genome strand
PLEN = {"AOP2": 432, "AOP3": 411, "AOP1": 322}
C = pd.read_csv(f"{OUT}/aop_copies.csv", dtype={"asm": str}); C = C[C.qcov >= 0.8]
SC = pd.read_csv(f"{OUT}/aop_start_codons.csv", dtype={"asm": str})
FUSION = {(a, int(s)) for a, s, g, h in zip(SC.asm, SC.copy_start, SC.gene, SC.has_start) if g == "AOP2" and not h}   # AOP1-like start
M = pd.read_csv(f"{OUT}/aop_orfs.csv", dtype={"asm": str}); M["gene"] = M.prot.str.split("_").str[0]

def broken(a, c):
    if c.gene not in PLEN: return False
    m = M[(M.asm == a) & (M.gene == c.gene) & (M.te >= c.start) & (M.ts <= c.end)].sort_values("identity", ascending=False)
    if not len(m): return True
    b = m.iloc[0]
    return bool(b.frameshift > 0 or b.stop > 0)          # frameshift or stop only: a late alignment start is not a broken frame
                                                          # (carrier AOP2 copies start at an AOP1-like ATG, see aop_start_codons.py)

def promoter_hits(a):
    r = subprocess.run([MM2, "-x", "asm20", "-N", "5", "--secondary=yes", f"{OUT}/fa/{a}.locus.fa", f"{OUT}/aop2_promoter.fa"],
                       capture_output=True, text=True)
    return [(int(l.split("\t")[7]), int(l.split("\t")[8])) for l in r.stdout.splitlines()
            if int(l.split("\t")[3]) - int(l.split("\t")[2]) >= 0.5 * int(l.split("\t")[1])]

fig, ax = plt.subplots(figsize=(7.2, 3.3))
for i, (a, lab, chem) in enumerate(SHOW):
    y = -i; d = C[C.asm == a].sort_values("start"); L = (d.end.max() if len(d) else 50000) / 1e3
    ax.plot([0, 76], [y, y], color="0.85", lw=0.8, zorder=0)
    for _, c in d.iterrows():
        s, e = c.start / 1e3, c.end / 1e3
        ori = GSTRAND[c.gene] * (1 if c.strand == "+" else -1)
        x0, w = (s, e - s) if ori > 0 else (e, -(e - s))
        hl = min(0.9, abs(w) * 0.45)
        ax.add_patch(FancyArrow(x0, y, w, 0, width=0.28, head_width=0.42, head_length=hl, length_includes_head=True,
                                facecolor="white" if broken(a, c) else COL[c.gene], edgecolor=COL[c.gene], lw=1.0))
        if (a, int(c.start)) in FUSION:                      # 5' end of an AOP1/AOP2 fusion copy, in AOP1's colour
            x5 = x0 if w > 0 else x0
            ax.add_patch(plt.Rectangle((min(x5, x5 + 0.45 * np.sign(w)), y - 0.14), 0.45, 0.28, facecolor=COL["AOP1"], edgecolor="none", zorder=4))
    for s, e in promoter_hits(a):
        ax.plot([s / 1e3, e / 1e3], [y + 0.3, y + 0.3], color="0.35", lw=2.2, solid_capstyle="butt")
    ax.text(-1.5, y + 0.05, lab, ha="right", va="center", fontsize=7)
    ax.text(-1.5, y - 0.28, chem, ha="right", va="center", fontsize=6.5, color="0.45")
hs = [plt.Line2D([], [], marker=">", ls="", color=COL[g], ms=7, label=g) for g in ("AOP3", "AOP2", "AOP1")]
hs += [plt.Line2D([], [], marker="s", ls="", color=COL["AOP1"], ms=5, label="AOP2 with an AOP1-like start"),
       plt.Line2D([], [], marker=">", ls="", mfc="white", mec="0.3", ms=7, label="frameshift or stop"),
       plt.Line2D([], [], color="0.35", lw=2.2, label="AOP2 upstream region (Col-0)")]
ax.legend(handles=hs, loc="upper center", bbox_to_anchor=(0.55, -0.16), ncol=3, frameon=False, fontsize=6.5, handletextpad=0.3)
ax.set_xlim(-0.5, 77); ax.set_ylim(-len(SHOW) + 0.4, 0.75); ax.set_yticks([])
ax.set_xlabel("position in the GS-AOP locus (kb from the left Col-0 anchor at Chr4 1,328,000)", fontsize=7)
ax.tick_params(labelsize=7)
for sp in ("top", "right", "left"): ax.spines[sp].set_visible(False)
fig.tight_layout()
for ext in ("png", "pdf"): fig.savefig(f"{FOLD}/aop_locus_structure.{ext}", dpi=300, bbox_inches="tight")
print("wrote", f"{FOLD}/aop_locus_structure.png")
