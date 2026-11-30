"""One ABA slide: for each ABA gene, the climate gradient (frequency change vs the gene's own climate axis) on top and
the Manhattan-zoom locus below (gene track + SNPs coloured by r2 with the variant + the lead diamond + SV/SNP thresholds),
laid out as columns to fit a single 16:9 slide. No expression / stress / DAP-seq panels. Transparent, no chart titles.
    KMATE_PANEL=arch3v2 python defense_slides/make_aba_slide.py        (compute node, env kmate, a few minutes)
Writes defense_slides/aba_slide/aba_examples.{png,svg}."""
import importlib.util, os, sys, json
import numpy as np, pandas as pd
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import slide_style as S  # noqa: E402

def _imp(n, p):
    sp = importlib.util.spec_from_file_location(n, p); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m

Z = _imp("zoom_pc1", f"{S.G}/notebooks/figure_gea_pc1_zoom.py"); lib = Z.lib

GENES = [("ABI5", "genes/top_candidates/top_top_candidates/303_ABI5", "pc3"),
         ("CIPK3", "genes/top_candidates/top_top_candidates/016_CIPK3", "bio3"),
         ("AFP2", "genes/top_candidates/top_top_candidates/297_AFP2", "bio15"),
         ("GORK", "genes/candidates/260_GORK", "bio15")]
AXLAB = {"pc1": "PC1 (cold-wet → warm-dry)", "pc3": "PC3 (summer heat)",
         "bio15": "precip. seasonality", "bio3": "isothermality", "bio1": "mean annual temp"}
C_LEAD, C_SVHIT = "#B71C1C", "#1B5E20"; HALF = 7000
_LF = {}

def lfmm(axis):
    if axis not in _LF:
        T = lib.GEA_TILE
        sv = pd.read_csv(f"{T}/lfmm_sv_gen9_{axis}.csv", usecols=["chrom", "pos", "ref_len", "alt_len", "pval", "unit"])
        si = pd.read_csv(f"{T}/lfmm_smallindel_gen9_{axis}.csv", usecols=["chrom", "pos", "ref_len", "alt_len", "pval", "unit"])
        snp_n = sum(1 for _ in open(f"{T}/lfmm_snp_gen9_{axis}.csv")) - 1
        for d in (sv, si): d["nlp"] = -np.log10(d.pval.clip(lower=1e-300))
        _LF[axis] = (sv, si, -np.log10(0.05 / len(sv)), -np.log10(0.05 / snp_n))
    return _LF[axis]

def gradient(ax, M, fol, axis):
    c = json.load(open(f"{fol}/candidate.json"))
    D, p0, cl = M.garden(c, axis); norm, cmap = M.TH.climate_norm(axis), M.TH.climate_cmap(axis)
    gm = D.groupby("site").agg(af=("af", "mean"), clim=("clim", "first")); gm["y"] = gm.af - p0
    r = float(np.corrcoef(gm.clim, gm.y)[0, 1]); b, a0 = np.polyfit(gm.clim, gm.y, 1)
    ax.set_facecolor("white"); ax.grid(True, color="0.93", lw=0.5, zorder=0)
    ax.scatter(D.clim, (D.af - p0) * 100, s=15, c=cmap(norm(D.clim)), alpha=0.5, lw=0, zorder=1)
    xs = np.array([D.clim.min(), D.clim.max()]); ax.plot(xs, (a0 + b * xs) * 100, color="0.2", lw=2.0, zorder=3)
    ax.axhline(0, color="0.6", ls=(0, (3, 2)), lw=0.8, zorder=0)
    ax.set_xlabel(AXLAB.get(axis, axis), fontsize=11); ax.tick_params(labelsize=9)
    ax.set_ylim(-25, 90)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    ax.text(0.04, 0.96, f"r = {r:+.2f}", transform=ax.transAxes, ha="left", va="top", fontsize=11, color="0.2")

def zoom(fig, rect, sym, fol, axis):
    c = json.load(open(f"{fol}/candidate.json")); unit = int(c["unit"])
    sv, si, bs, bn = lfmm(axis)
    row = sv[sv.unit == unit]
    row = row.iloc[0] if len(row) else si[si.unit == unit].iloc[0]
    d = Z.zoom_data(row, HALF, sv, si); GN, SYM = Z.gene_models(), Z.load_symbols()
    x, y, w, h = rect
    t = fig.add_axes([x, y + h + 0.003, w, 0.02])
    g = GN[(GN.chrom == row.chrom) & (GN.end > d["lo"]) & (GN.start < d["hi"])]
    for q in g.itertuples():
        main = SYM.get(q.gene, q.gene) == sym
        t.plot([max(q.start, d["lo"]), min(q.end, d["hi"])], [0, 0], color=C_LEAD if main else "0.72", lw=4, solid_capstyle="butt")
    t.set_xlim(d["lo"], d["hi"]); t.set_ylim(-0.6, 1.6); t.axis("off")
    a = fig.add_axes(rect)
    for k in ("S", "si"):
        q = d[k].sort_values("r2", na_position="first")
        a.scatter(q.pos, q.nlp, s=10, c=[Z.LD(Z.NORM(v)) if np.isfinite(v) else "white" for v in q.r2], edgecolors="0.5", lw=0.2, zorder=2)
    a.scatter(d["hollow"].pos, d["hollow"].nlp, s=9, facecolors="white", edgecolors="0.6", lw=0.4, zorder=1)
    if len(d["sv"]):
        a.scatter(d["sv"].pos, d["sv"].nlp, s=26, marker="D", c=[Z.LD(Z.NORM(v)) if np.isfinite(v) else "white" for v in d["sv"].r2], edgecolors="0.25", lw=0.4, zorder=3)
    a.scatter([row.pos], [row.nlp], s=120, marker="D", color=C_LEAD, edgecolors="black", lw=0.7, zorder=5)
    a.axhline(bs, color=C_SVHIT, lw=0.9, ls=(0, (3, 2))); a.axhline(bn, color="0.3", lw=0.9, ls=(0, (1, 1.5)))
    a.set_xlim(d["lo"], d["hi"]); a.set_ylim(0, 13); a.set_yticks([0, 3, 6, 9, 12])
    a.set_xticks([]); a.tick_params(labelsize=9)
    a.spines["bottom"].set_visible(False)
    x1 = d["hi"] - (d["hi"] - d["lo"]) * 0.04
    a.plot([x1 - 5000, x1], [-0.06, -0.06], color="k", lw=1.3, transform=a.get_xaxis_transform(), clip_on=False)
    a.text(x1 - 2500, -0.12, "5 kb", transform=a.get_xaxis_transform(), ha="center", va="top", fontsize=9, clip_on=False)

def main():
    mods = {sym: _imp(f"evidence_{sym}", f"{S.G}/{fol}/evidence_{sym}.py") for sym, fol, _ in GENES}
    PS = mods[GENES[0][0]].PS
    with PS.style():
        fig = plt.figure(figsize=(15, 7.2))
        xs = [0.065 + i * 0.235 for i in range(len(GENES))]; w = 0.205
        for i, (sym, fol, axis) in enumerate(GENES):
            x = xs[i]; folder = f"{S.G}/{fol}"
            fig.text(x + w / 2, 0.97, sym, ha="center", va="top", fontsize=17, fontstyle="italic", color="#B71C1C")
            gw = 0.15                                         # top (gradient) panels narrower, centred over the zoom
            gradient(fig.add_axes([x + (w - gw) / 2, 0.60, gw, 0.29]), mods[sym], folder, axis)
            try:
                zoom(fig, [x, 0.12, w, 0.29], sym, folder, axis)
            except Exception as e:
                print(f"zoom {sym} failed: {e!r}")
        fig.text(0.018, 0.745, "Frequency change, %", rotation=90, va="center", ha="center", fontsize=12, color="0.3")
        fig.text(0.018, 0.27, "–log10 $p$", rotation=90, va="center", ha="center", fontsize=12, color="0.3")
        cb = fig.add_axes([0.9, 0.025, 0.075, 0.012]); cb.imshow(np.linspace(0, 1, 100)[None, :], aspect="auto", cmap=Z.LD, extent=(0, 1, 0, 1))
        cb.set_yticks([]); cb.set_xticks([0, 1]); cb.tick_params(labelsize=8, length=0, pad=1)
        cb.text(-0.06, 0.5, "r² with variant", transform=cb.transAxes, ha="right", va="center", fontsize=9)
        out = os.path.join(HERE, "aba_slide"); os.makedirs(out, exist_ok=True)
        for ext in ("png", "svg"):
            fig.savefig(os.path.join(out, f"aba_examples.{ext}"), dpi=200, transparent=True, bbox_inches="tight", pad_inches=0.1)
        print("wrote aba_slide/aba_examples.{png,svg}")

if __name__ == "__main__":
    main()
