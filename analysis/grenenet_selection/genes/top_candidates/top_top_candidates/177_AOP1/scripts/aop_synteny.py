#!/usr/bin/env python
"""Synteny ribbon plot of the GS-AOP locus in five genomes (Col-0, Gel-1, Ra-0, Ler-1, Anz-0), so that inversions and
duplications are visible: each genome a horizontal bar (locus cut from aop_locus_structure.py, Col-0 orientation), genes
drawn on it, and ribbons between neighbouring genomes from minimap2 alignments (asm5; each lower-genome region linked to its
best match, so a duplicated segment shows one ribbon per copy; >= 1 kb and >= 90% identity). Grey ribbon = same orientation; coloured,
crossing ribbon = inverted. No titles, no bold. Writes 177_AOP1/aop_synteny.{png,pdf} (new files). Env kmate."""
import os, subprocess, sys
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, FancyArrow
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = f"{HERE}/out"; FOLD = os.path.dirname(HERE)
MM2 = "/global/home/users/tbellg/miniforge3/envs/kmate/bin/minimap2"
# (assembly, name, chemotype and structure, founders in the panel: long-read = has an assembly, short-read = genotyped
# from short reads only; aop_founder_genotypes.csv x aop_structure_per_asm.csv)
# Counts follow aop_configurations.py's founder sets (the Caspian allele is unit 1628228, Chr4 1,341,934; its 2 carriers are
# reference at the 22 kb event, so "reference at the event" = 153 = 151 Col-0 gene order + 2 Caspian).
G_ALL = [("100728", "Anz-0", "hydroxyalkyl, Caspian rearrangement", "2 founders (1 long-read, 1 short-read)"),
     ("100047", "Gel-1", "alkenyl, reference gene order", "151 founders (67 long-read, 84 short-read)"),
     ("TAIR10", "Col-0", "methylsulfinyl", "reference genome"),
     ("100988", "Ra-0", "hydroxyalkyl, 22 kb event", "24 founders (10 long-read, 14 short-read)"),
     ("100759", "Ler-1", "hydroxyalkyl, +23.6 kb allele", "2 founders (1 long-read, 1 short-read)")]
# --pair: a two-genome version for the initial explanation, the functional alkenyl reference (Gel-1) vs the event (Ra-0),
# leaving out Col-0 (whose AOP2 is a frameshift null) and the two rare alleles. Writes aop_synteny_pair.{png,pdf}.
PAIR = any(f in sys.argv for f in ("--pair", "--build", "--promoter"))
BUILD = int(sys.argv[sys.argv.index("--build") + 1]) if "--build" in sys.argv else None   # 1 dup, 2 +inv, 3 +inv2 (full)
PROMO = "--promoter" in sys.argv                          # full structure, ribbons faded, the AOP2 promoter -> AOP3 swap marked
G = [g for g in G_ALL if g[1] in ("Gel-1", "Ra-0")] if PAIR else G_ALL
SUF = (f"_build{BUILD}" if BUILD is not None else ("_promoter" if PROMO else "_pair")) if PAIR else ""
BUILD_SPLIT = 34000                                       # Ra-0 bp: inverted ribbons left of it are the first block, right the second
GCOL = {"AOP3": "#2E7D32", "AOP2": "#C0392B", "AOP1": "#E67E22", "AT4G03040": "0.62", "AT4G03063": "0.75", "BSL1": "0.45"}
GSTRAND = {"AT4G03040": 1, "AOP3": 1, "AOP2": -1, "AT4G03063": 1, "AOP1": 1, "BSL1": -1}
MIN_LEN, MIN_ID = 1000, 0.90
C = pd.read_csv(f"{OUT}/aop_copies.csv", dtype={"asm": str}); C = C[C.qcov >= 0.8]
SC = pd.read_csv(f"{OUT}/aop_start_codons.csv", dtype={"asm": str})
FUSION = {(a, int(s)) for a, s, g, h in zip(SC.asm, SC.copy_start, SC.gene, SC.has_start) if g == "AOP2" and not h}
L = {g[0]: len(open(f"{OUT}/fa/{g[0]}.locus.fa").read().split("\n", 1)[1].replace("\n", "")) for g in G}

WIN = 500                                                 # window size for the segment map (bp)

def links(top, bot):
    """segment map of the lower genome onto the upper one: the lower locus cut into WIN bp windows, each mapped to its
    best hit in the upper locus (minimap2 asm20), and runs of windows that continue the same hit (same strand, upper
    coordinates contiguous within 1.5 windows) merged into one ribbon. A single whole-locus alignment chains across the
    rearrangement at ~80% identity and loses it; windows keep every piece and its orientation."""
    seq = open(f"{OUT}/fa/{bot}.locus.fa").read().split("\n", 1)[1].replace("\n", "")
    q = f"{OUT}/_win.fa"
    with open(q, "w") as f:
        for s0 in range(0, len(seq) - WIN // 2, WIN): f.write(f">{s0}\n{seq[s0:s0 + WIN]}\n")
    r = subprocess.run([MM2, "-x", "asm20", "-c", "-N", "10", "-p", "0.5", "--secondary=yes", f"{OUT}/fa/{top}.locus.fa", q],
                       capture_output=True, text=True, check=True)
    hits = {}
    for l in r.stdout.splitlines():
        f = l.split("\t"); s0 = int(f[0]); nm, al = int(f[9]), int(f[10])
        if al < 0.6 * WIN or nm / al < MIN_ID: continue
        hits.setdefault(s0, []).append((s0 + int(f[2]), s0 + int(f[3]), f[4], int(f[7]), int(f[8]), nm / al))
    def cont(c, h):                                       # does hit h continue ribbon c
        qs, qe, st, ts, te, _ = h
        return st == c["st"] and qs - c["qe"] <= 1.5 * WIN and \
            ((st == "+" and -WIN <= ts - c["te"] <= 1.5 * WIN) or (st == "-" and -WIN <= c["ts"] - te <= 1.5 * WIN))
    rows, cur = [], None
    for s0 in sorted(hits):
        H = hits[s0]; top_id = max(h[-1] for h in H)
        near = [h for h in H if h[-1] >= top_id - 0.01]   # near-ties by identity (not raw matches: a correct partial-window
                                                          # hit at 100% must tie a full paralog hit at 100%)
        nxt = [h for h in H if cur and cont(cur, h) and h[-1] >= top_id - 0.05]   # continuing the ribbon wins unless clearly worse
                                                                                   # (a small indel must not hand it to a paralog)
        h = nxt[0] if nxt else min(near, key=lambda h: abs(h[3] - h[0]))   # else the near-tie nearest the diagonal (paralogs tie)
        qs, qe, st, ts, te, nm = h
        if cur and cont(cur, h):
            cur["qe"] = qe; cur["ts"] = min(cur["ts"], ts); cur["te"] = max(cur["te"], te); cur["n"] += 1
        else:
            if cur: rows.append(cur)
            cur = dict(qs=qs, qe=qe, st=st, ts=ts, te=te, n=1)
    if cur: rows.append(cur)
    D = pd.DataFrame(rows); D = D[D.n >= 2]               # a ribbon = at least two consecutive windows (>= ~1 kb)
    D["ident"] = 1.0
    return D


# block spans (kb, locus coordinates) from the window map: own AOP2 5' end to the AOP2 upstream region (aop_junctions.csv)
BLOCK = {"100988": (25.81, 47.95, "22 kb event (insertion in the panel graph)"), "100759": (25.81, 49.43, "23.6 kb allele")}
Y = {g[0]: -i * 1.0 for i, g in enumerate(G)}
fig, ax = plt.subplots(figsize=(9.2, 3.3) if PAIR else (7.2, 6.4))
H = 0.06                                                  # half height of a genome bar
for (ta, *_), (ba, *_) in zip(G[:-1], G[1:]):
    D = links(ta, ba)
    yt, yb = Y[ta] - H, Y[ba] + H
    up = list(zip(D.ts, D.te, D.qe - D.qs, D.st))
    def dup(r):                                         # its upper span is mostly covered by a LONGER SAME-ORIENTATION ribbon:
        return any(min(r.te, e) - max(r.ts, s) > 0.5 * (r.te - r.ts) and L_ > (r.qe - r.qs) and st_ == r.st   # an extra copy
                   for s, e, L_, st_ in up if (s, e) != (r.ts, r.te))      # (vs an inverted ribbon, the inverted one is the copy)
    for r in D.sort_values("ident").itertuples():
        t0, t1 = r.ts / 1e3, r.te / 1e3
        b0, b1 = (r.qs / 1e3, r.qe / 1e3) if r.st == "+" else (r.qe / 1e3, r.qs / 1e3)   # inverted: the ribbon crosses
        inv = r.st == "-"
        d_ = (not inv) and dup(r)
        grp = (2 if r.qs < BUILD_SPLIT else 3) if inv else (1 if d_ else 0)   # 0 backbone, 1 dup, 2/3 inversions
        if "--debug" in sys.argv: print(f"grp={grp} inv={inv} dup={int(d_)} qs={r.qs:.0f} qe={r.qe:.0f}")
        if BUILD is not None and grp > BUILD: continue     # not revealed at this build step
        col = "#8E44AD" if inv else ("#16A085" if d_ else "0.55")
        if PROMO:               al = 0.12
        elif BUILD is not None: al = 0.1 if grp == 0 else (0.6 if grp == BUILD else 0.3)
        else:                   al = 0.45 if (inv or d_) else 0.22
        ax.add_patch(Polygon([(t0, yt), (t1, yt), (b1, yb), (b0, yb)], closed=True, lw=0, facecolor=col, alpha=al, zorder=1))
for a, lab, chem, cnt in G:
    y = Y[a]
    ax.add_patch(plt.Rectangle((0, y - H), L[a] / 1e3, 2 * H, facecolor="white", edgecolor="0.35", lw=0.6, zorder=2))
    last = [-1e9] * 3                                   # gene names above the arrows; the lowest free of three levels
    for c in C[C.asm == a].sort_values("start").itertuples():
        xm = (c.start + c.end) / 2e3; half = 0.40 * len(c.gene)  # ~0.8 kb per character at 5 pt on this axis
        lvl = next((l for l in range(3) if xm - half > last[l] + 0.4), 2)
        last[lvl] = xm + half
        ax.text(xm, y + H + 0.015 + 0.075 * lvl, c.gene, ha="center", va="bottom", fontsize=5, color=GCOL[c.gene]
                if c.gene in ("AOP3", "AOP2", "AOP1") else "0.35", zorder=6,
                bbox=dict(boxstyle="square,pad=0.05", fc="white", ec="none", alpha=0.8))
    for c in C[C.asm == a].itertuples():
        s, e = c.start / 1e3, c.end / 1e3; ori = GSTRAND[c.gene] * (1 if c.strand == "+" else -1)
        x0, w = (s, e - s) if ori > 0 else (e, -(e - s))
        lof = (a == "TAIR10" and c.gene == "AOP2")        # Col-0 AOP2 is a frameshift null -> drawn hollow (non-functional)
        ax.add_patch(FancyArrow(x0, y, w, 0, width=1.6 * H, head_width=2.6 * H, head_length=min(0.9, abs(w) * 0.4),
                                length_includes_head=True, facecolor="white" if lof else GCOL[c.gene],
                                edgecolor=GCOL[c.gene] if lof else "none", lw=1.2 if lof else 0, zorder=3))
        if (a, int(c.start)) in FUSION and not lof:
            ax.add_patch(plt.Rectangle((min(x0, x0 + 0.45 * np.sign(w)), y - 0.8 * H), 0.45, 1.6 * H, facecolor=GCOL["AOP1"],
                                       edgecolor="none", zorder=4))
    if a in BLOCK:                                        # the span the panel graph stores as one insertion
        b0, b1, bl = BLOCK[a]
        ax.plot([b0, b0, b1, b1], [y - H - 0.03, y - H - 0.06, y - H - 0.06, y - H - 0.03], color="0.25", lw=0.8)
        ax.text((b0 + b1) / 2, y - H - 0.08, bl, ha="center", va="top", fontsize=6.5, color="0.25")
    ax.text(-1.0, y + 0.12, lab, ha="right", va="center", fontsize=7)
    ax.text(-1.0, y, chem, ha="right", va="center", fontsize=6.3, color="0.4")
    ax.text(-1.0, y - 0.12, cnt, ha="right", va="center", fontsize=6.3, color="0.4")
    if PAIR and (BUILD is None or BUILD >= 3):            # gene-copy counts on the right (not during the intermediate build steps)
        xr = max(L.values()) / 1e3 + 1.0
        for k, g in enumerate(("AOP3", "AOP2", "AOP1")):
            ax.text(xr, y + 0.12 - 0.12 * k, f"{int((C[(C.asm == a) & (C.gene == g)]).shape[0])}× {g}",
                    ha="left", va="center", fontsize=7.5, color=GCOL[g], fontweight="bold")
if PROMO:                                                 # isolate the promoter swap: the AOP2 promoter now in front of AOP3
    yR = Y["100988"]; px = 32.49                          # AOP2 5' flank maps here, just upstream of the duplicated AOP3 (34.3 kb)
    ax.plot([px, px], [yR + H + 0.03, yR + H + 0.18], color="#D4A017", lw=2.6, solid_capstyle="round", zorder=7)
    ax.annotate("", xy=(px + 1.1, yR + H + 0.18), xytext=(px, yR + H + 0.18),
                arrowprops=dict(arrowstyle="-|>", color="#D4A017", lw=2.6), zorder=7)
    ax.add_patch(plt.Rectangle((31.7, yR - 0.075), 5.3, 0.30, fill=False, ec="#D4A017", lw=1.8, zorder=6))
    ax.text(1.5, 0.63, "The promoter swap  (Chan et al. 2010)", ha="left", va="top", fontsize=12.5, color="#B06A00", fontweight="bold")
    ax.text(1.5, 0.49, "the AOP2 promoter now sits in front of AOP3", ha="left", va="top", fontsize=9.5, color="0.45")
if BUILD is not None:
    LAB = {1: ("Step 1   a duplication", "an extra copy of AOP3", "#0E8C73"),
           2: ("Step 2   an inversion", "AOP1 + AT4G03063 flipped", "#8E44AD"),
           3: ("Step 3   a second inversion", "AOP2 + AOP3 flipped  →  the full 22 kb event", "#8E44AD")}
    t, sub, col = LAB[BUILD]
    ax.text(1.5, 0.66, t, ha="left", va="top", fontsize=12.5, color=col, fontweight="bold")
    ax.text(1.5, 0.52, sub, ha="left", va="top", fontsize=9.5, color="0.45")
hs = [plt.Line2D([], [], marker=">", ls="", color=GCOL[g], ms=6, label=g) for g in ("AOP3", "AOP2", "AOP1")]
hs += [plt.Line2D([], [], marker=">", ls="", color=GCOL["AT4G03040"], ms=6, label="AT4G03040"),
       plt.Line2D([], [], marker=">", ls="", color=GCOL["AT4G03063"], ms=6, label="AT4G03063"),
       plt.Line2D([], [], marker=">", ls="", color=GCOL["BSL1"], ms=6, label="BSL1"),
       plt.Line2D([], [], marker="s", ls="", color=GCOL["AOP1"], ms=4, label="AOP2 with an AOP1-like start"),
       plt.Rectangle((0, 0), 1, 1, facecolor="0.55", alpha=0.3, label="aligned, same orientation"),
       plt.Rectangle((0, 0), 1, 1, facecolor="#16A085", alpha=0.5, label="extra copy, same orientation"),
       plt.Rectangle((0, 0), 1, 1, facecolor="#8E44AD", alpha=0.5, label="aligned, inverted"),
       plt.Rectangle((0, 0), 1, 1, facecolor="white", edgecolor="0.6", lw=0.5, label="white gap, no match in the next genome")]
if not PAIR:
    hs.append(plt.Line2D([], [], marker=">", ls="", mfc="white", mec=GCOL["AOP2"], mew=1.2, ms=8,
                         label="AOP2 null (Col-0 frameshift, hollow)"))
ax.legend(handles=hs, loc="upper center", bbox_to_anchor=(0.5, -0.42 if PAIR else -0.08), ncol=4, frameon=False, fontsize=6.5)
ax.set_xlim(-0.5, max(L.values()) / 1e3 + (6 if PAIR else 0.5))
ax.set_ylim(Y[G[-1][0]] - 0.3, 0.75 if (BUILD is not None or PROMO) else 0.4); ax.set_yticks([])
ax.set_xlabel("kb along each genome, from where the Col-0 left anchor (Chr4 1,328,000) maps in it", fontsize=7); ax.tick_params(labelsize=7)
for sp in ("top", "right", "left"): ax.spines[sp].set_visible(False)
fig.tight_layout()
for ext in ("png", "pdf"): fig.savefig(f"{FOLD}/aop_synteny{SUF}.{ext}", dpi=300, bbox_inches="tight")
print("wrote", f"{FOLD}/aop_synteny{SUF}.png")
