"""Main GEA figure, PKP3 version (Fig. 5): the PKP3 evidence sheet (048_PKP3/evidence_PKP3.py, drawn by that file's own
panel functions, unchanged) on climate PC1. -> paper_figures/panel_figure_gea/figure_gea_pkp3.{pdf,png}
2026-11-01: the Manhattan (old panel E) is dropped, since the PC1 SV Manhattan with its PKP3 zoom is Fig. 4
(figure_gea_pc1_zoom.py); manhattan() stays for reference. The freed height goes to larger panels and a narrower locus
window (advisor: zoom in so it reads cleaner), and the trajectory panel (C) shows the garden lines without the per-pool
dots, so its y axis fits the lines instead of a few single pools near 0.9.
Panel: arch3v2 (2026-10-23): every data path is the PKP3 script's (E.TILE, E.RES, ... from lib; KMATE_PANEL=arch3v2), so
this figure follows that script; the axis must be PKP3's best axis on that panel (asserted).
Run: python figure_gea_pkp3.py   (compute node, env kmate)"""
import os, sys, json, glob, importlib.util
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.patches import Polygon
from matplotlib.ticker import FuncFormatter

G = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
FOLDER = f"{G}/genes/top_candidates/top_top_candidates/048_PKP3"
spec = importlib.util.spec_from_file_location("evidence_PKP3", f"{FOLDER}/evidence_PKP3.py")
E = importlib.util.module_from_spec(spec); spec.loader.exec_module(E)
PS, TH = E.PS, E.TH
assert E.lib.PANEL == "arch3v2", "the PKP3 evidence script is the arch3v2 version: run with KMATE_PANEL=arch3v2"
LW, TN = PS.LW, PS.THIN

AXIS, SYM = "pc1", "PKP3"
CHROM_LEN = {"Chr1": 30427671, "Chr2": 19698289, "Chr3": 23459830, "Chr4": 18585056, "Chr5": 26975502}
OFF, _a = {}, 0
for _c, _l in CHROM_LEN.items(): OFF[_c] = _a; _a += _l
GENOME = _a
SNPC, SVC, C_SV = ("0.55", "0.78"), (TH.CLASS["sv"], "#8FBF9F"), TH.CLASS["sv"]
CEN = {"Chr1": 15.086, "Chr2": 3.607, "Chr3": 13.587, "Chr4": 3.956, "Chr5": 11.725}


def pericentromeres(bin_=100_000, frac=0.25):
    # gene-poor block around each centromere midpoint (as genes/convergence/logs/_manhattan_sv_snp_mirror.py)
    gff = "/global/home/users/tbellg/ara_key_files/TAIR10_GFF3_genes_transposons.gff"
    g = pd.read_csv(gff, sep="\t", header=None, comment="#", usecols=[0, 2, 3], names=["chrom", "feat", "start"])
    g = g[g.feat == "gene"]; out = {}
    for ch, mid in CEN.items():
        n = np.bincount((g[g.chrom == ch].start // bin_).astype(int), minlength=CHROM_LEN[ch] // bin_ + 1).astype(float)
        low = pd.Series(n).rolling(5, center=True, min_periods=1).mean().to_numpy() < frac * np.median(n)
        i = lo = hi = int(mid * 1e6 // bin_)
        while lo > 0 and low[lo - 1]: lo -= 1
        while hi < len(low) - 1 and low[hi + 1]: hi += 1
        out[ch] = (lo * bin_, (hi + 1) * bin_)
    return out


def load(k):
    d = pd.read_csv(f"{E.TILE}/lfmm_{k}_gen9_{AXIS}.csv", usecols=lambda c: c in ("chrom", "pos", "pval", "unit"))
    d["nlp"] = -np.log10(d.pval.clip(lower=1e-300)); d["x"] = d.chrom.map(OFF) + d.pos
    return d


def manhattan(a, c):
    sv, snp = load("sv"), load("snp")
    bs, bn = -np.log10(0.05 / len(sv)), -np.log10(0.05 / len(snp))
    snp = snp[(snp.nlp >= 1) | (np.random.default_rng(0).random(len(snp)) < 0.2)]
    me = sv[sv.unit == c["unit"]].nlp.max(); xm = OFF[c["chrom"]] + int(c["pos"])
    for i, ch in enumerate(CHROM_LEN):
        s, v = snp[snp.chrom == ch], sv[sv.chrom == ch]
        a.scatter(s.x / 1e6, -s.nlp, s=1.2, c=SNPC[i % 2], lw=0, rasterized=True, zorder=1)
        a.scatter(v.x / 1e6, v.nlp, s=3.0, c=SVC[i % 2], lw=0, rasterized=True, zorder=2)
    a.axhline(bs, color=C_SV, lw=PS.REF_LW, ls=(0, (3, 2))); a.axhline(-bn, color="0.35", lw=PS.REF_LW, ls=(0, (3, 2)))
    a.axhline(0, color="black", lw=TN)
    for ch, (s0, e0) in pericentromeres().items():
        a.axvspan((OFF[ch] + s0) / 1e6, (OFF[ch] + e0) / 1e6, color="0.92", lw=0, zorder=0)
    a.scatter([xm / 1e6], [me], s=14, marker="o", color=SVC[0], lw=0, zorder=5)   # the candidate: its own dot, enlarged; the wedge marks it
    # names only (no markers) for the other dossier candidates whose SV event passes the SV Bonferroni line on this axis:
    # the top_top_candidates first, then top_candidates
    seen = {SYM}
    for root in ("top_candidates/top_top_candidates", "top_candidates"):
        for f in sorted(glob.glob(f"{G}/genes/{root}/*/candidate.json")):
            q = json.load(open(f))
            if q.get("panel") != E.lib.PANEL: continue          # a folder not (re)made on this panel: its unit id is another panel's
            if q["sym"] in seen or E.cand_cls(q) != "sv": continue
            seen.add(q["sym"]); v = sv[sv.unit == q["unit"]]
            if not len(v) or v.nlp.max() < bs: continue
            low = q["sym"] == "AT1G32430"                         # AT1G32430 below-right, every other name above-right of its dot:
            a.annotate(q["sym"], ((OFF[q["chrom"]] + int(q["pos"])) / 1e6, v.nlp.max()), xytext=(4, -1 if low else 2),   # AGL100 (Chr1 start)
                       textcoords="offset points", fontstyle="italic", color="0.25", ha="left", va="top" if low else "bottom")  # kept off the y ticks
    top, bot = max(sv.nlp.max(), bs) * 1.08, max(snp.nlp.max(), bn) * 1.05
    a.set_ylim(-bot, top); a.set_xlim(0, GENOME / 1e6)
    a.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{abs(v):g}"))
    a.set_xticks([(OFF[ch] + CHROM_LEN[ch] / 2) / 1e6 for ch in CHROM_LEN])
    a.set_xticklabels([ch.replace("Chr", "") for ch in CHROM_LEN]); a.set_xlabel("Chromosome")
    a.set_ylabel("–log10 p, climate PC1")
    for ch in list(CHROM_LEN)[1:]: a.axvline(OFF[ch] / 1e6, color="0.9", lw=TN, zorder=0)
    y0_ = bot / (bot + top)
    a.text(1.008, y0_ + (1 - y0_) / 2, "SV events", transform=a.transAxes, rotation=90, ha="left", va="center", color=C_SV)
    a.text(1.008, y0_ / 2, "SNPs", transform=a.transAxes, rotation=90, ha="left", va="center", color="0.35")
    a.tick_params(axis="x", which="both", grid_alpha=0)
    return xm / 1e6, me


def build():
    c = json.load(open(f"{FOLDER}/candidate.json"))
    AXN, BON = E.axis_cache([c["unit"]])
    car, ref = E.carriers(c)
    assert c.get("panel") == E.lib.PANEL and c["axis"] == AXIS, f"PKP3's dossier is {c.get('panel')} with best axis {c['axis']}, not {AXIS}"
    axis = AXIS                                           # pc1, same axis as the Manhattan (the evidence sheet defaults to bio17)
    D, p0, cl = E.garden(c, axis)
    ATL = pd.read_csv(f"{FOLDER}/atlas.csv") if os.path.exists(f"{FOLDER}/atlas.csv") else None
    E.snp_p(axis, c["chrom"], 0, 0)
    print("display axis:", axis, flush=True)

    W = PS.FULL_W; RH = 1.3
    DS0 = pd.DataFrame(); nf = 0
    if os.path.exists(f"{FOLDER}/dapseq.csv") and os.path.getsize(f"{FOLDER}/dapseq.csv") > 1:
        DS0 = pd.read_csv(f"{FOLDER}/dapseq.csv"); nf = len(DS0)
    ngo = sum(1 for g in ("go_cold", "go_ABA", "go_water_deprivation", "go_salt", "go_osmotic", "go_heat", "go_hypoxia")
              if nf and g in DS0 and DS0[g].astype(bool).any())
    # order top to bottom: frequency change + trajectory (A, B); motifs / ATAC / DAP-seq (C); the locus zoom = gene, GEA,
    # Col-0 vs carriers (D). pan_stack draws its six tracks top-to-bottom as gene, GEA, schematic, motifs,
    # ATAC, DAP-seq; ax_in is wrapped to re-place them (tracks keep their own heights and shared x scale).
    nfam = ngo + 1 if nf else 1
    hg, hG, hS, hM, hA, hD = 0.3, 1.75, 0.55, 0.4, 0.5, 0.2 * max(nfam, 1) + 0.05
    Yl = 0.3                                             # motifs / ATAC / DAP-seq (A and B sit to its right)
    Yz = Yl + hM + 0.06 + hA + 0.08 + hD + 0.3           # gene / GEA / schematic
    Y_zb = Yz + hg + 0.04 + hG + 0.05 + hS + 0.45        # bottom of the zoom block incl. its x axis
    Y_cb = Y_zb                                          # horizontal r2 colour bar under D
    Y_zb = Y_cb + 0.5
    H = Y_zb
    with PS.style():
        fig = plt.figure(figsize=(W, H))
        def ax_in(x, y, w, h): return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])
        X0 = 0.95; SW = 3.2
        newy = [Yz, Yz + hg + 0.04, Yz + hg + 0.04 + hG + 0.05, Yl, Yl + hM + 0.06, Yl + hM + 0.06 + hA + 0.08]
        newh = [hg, hG, hS, hM, hA, hD]                    # pan_stack's six tracks, re-sized as well as re-placed
        made = []
        def ax_re(x, y, w, h):
            k = len(made); ax = ax_in(x, newy[k] if k < 6 else y, w, newh[k] if k < 6 else h); made.append(ax); return ax
        E.pan_stack(fig, ax_re, X0, 0.0, SW, c, car, ref, axis, BON, FOLDER, None, cut=None)
        aE, aG, aS, aM, aA, aD = made[:6]
        cax = fig.axes[-1]; cax.remove()                  # pan_stack's vertical r2 bar -> a horizontal one below D
        cax = fig.add_axes([(X0 + SW - 1.5) / W, 1 - (Y_cb + 0.0) / H, 1.5 / W, 0.08 / H])
        cb = fig.colorbar(plt.cm.ScalarMappable(cmap=E.LDCMAP, norm=plt.Normalize(0, 1)), cax=cax, orientation="horizontal")
        cb.set_label("r² with candidate", labelpad=2); cb.outline.set_linewidth(TN); cb.set_ticks([0, 0.5, 1])
        for t_ in aD.texts:                               # long TF lists on two lines
            txt = t_.get_text()
            if len(txt) > 16 and ", " in txt:
                p_ = txt.split(", "); k = min(range(1, len(p_)), key=lambda j: abs(len(", ".join(p_[:j])) - len(", ".join(p_[j:]))))
                t_.set_text(", ".join(p_[:k]) + ",\n" + ", ".join(p_[k:])); t_.set_linespacing(0.95)
        # C is a zoom on the deletion: its tracks show the deleted span plus ZPAD either side
        fp0, fp1 = int(c["pos"]) + 1, int(c["pos"]) + int(c["ref_len"]) - 1
        ZPAD = 450
        for a_ in (aM, aA, aD): a_.set_xlim((fp0 - ZPAD) / 1e3, (fp1 + ZPAD) / 1e3)
        for a_ in (aE, aG, aS): a_.set_xlim((fp0 - 1200) / 1e3, (fp1 + 1000) / 1e3)   # D: the SNP peak left of the SV to the PKP3 start
        x0_, x1_ = aE.get_xlim()                          # gene names centred on a gene that runs past the narrower window:
        for t_ in aE.texts:                               # re-centre on the visible part of the gene
            tx, ty = t_.get_position()
            if not x0_ <= tx <= x1_:
                xs = [x for l_ in aE.lines if mcolors.same_color(l_.get_color(), t_.get_color()) for x in l_.get_xdata()]
                g0, g1 = max(x0_, min(xs)), min(x1_, max(xs))   # the drawn gene (its line has the label's colour), clipped
                t_.set_position(((g0 + g1) / 2, ty))
        # the x axis (kb) moves from the DAP-seq track to the foot of the zoom block
        xl = aD.get_xlabel(); aD.set_xlabel(""); aD.tick_params(axis="x", labelbottom=False, length=0)
        aS.tick_params(axis="x", labelbottom=True, length=2.5); aS.set_xlabel(xl); aS.xaxis.set_major_formatter(aD.xaxis.get_major_formatter())
        XR, WR, HR = 5.0, 1.75, 2.0                       # right-hand column: change (B) beside A, trajectory (C) beside D
        a = ax_in(XR, Yl + 0.15, WR, HR); E.pan_change(a, E.gea_layer(c, cl), p0, cl, axis)
        a = ax_in(XR, Yz + 0.3, WR, HR); E.pan_traj(a, D, p0, cl, axis)
        a.collections[0].remove(); a.relim(); a.autoscale_view()   # per-pool dots off (garden lines only), y fitted to the lines
        a.set_ylim(0, a.get_ylim()[1])
        h_, l_ = a.get_legend_handles_labels(); a.get_legend().remove()          # legend above the axes: it sat on the lines
        a.legend(h_, l_, loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=1, frameon=False, handlelength=1.0, borderaxespad=0.1)
        PS.letter(fig, X0 - 0.5, Yl - 0.12, "A"); PS.letter(fig, XR - 0.75, Yl - 0.12, "B"); PS.letter(fig, XR - 0.75, Yz - 0.12, "C")
        PS.letter(fig, X0 - 0.5, Yz - 0.12, "D")

        # zoom wedge: the deleted span at the top of the GEA panel (D) widens to the full width of C
        inv = fig.transFigure.inverted()
        gx0, gy = inv.transform(aG.transData.transform((fp0 / 1e3, aG.get_ylim()[1])))
        gx1, _ = inv.transform(aG.transData.transform((fp1 / 1e3, aG.get_ylim()[1])))
        pc = aD.get_position()
        fig.patches.append(Polygon([(gx0, gy), (gx1, gy), (pc.x1, pc.y0), (pc.x0, pc.y0)], closed=True, transform=fig.transFigure,
                                   facecolor=TH.ACCENT, edgecolor="none", alpha=0.12, zorder=-4))
        for ext in ("pdf", "png"):                         # never write over a file in place (backups / hard links)
            f_ = f"{PS.OUT}/panel_figure_gea/figure_gea_pkp3.{ext}"
            if os.path.lexists(f_): os.remove(f_)
        PS.save(fig, "panel_figure_gea", "figure_gea_pkp3", tight=False)
        plt.close(fig)
    print("wrote panel_figure_gea/figure_gea_pkp3.{pdf,png}")


if __name__ == "__main__":
    build()
