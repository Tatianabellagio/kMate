"""PKP3 example (defense slide 79), presentation-ready. Two clean panels, reusing the familiar styles:
  top    climate gradient  - frequency change (p - p0) vs climate PC1, per garden, as the sheet's pan_change (slide-72 look)
  bottom Manhattan zoom     - the SV-event locus in the make_gea_tagging_slides.zoom style (gene track + SNPs coloured by r2
                              with the SV + the lead diamond + SV/SNP thresholds), with ATAC and DAP-seq tracks beneath it.
Data reuse: the gradient from evidence_PKP3.py (pan_change/garden); the zoom from notebooks/figure_gea_pc1_zoom.py (zoom_data);
ATAC from atac_overlap.csv (per-tissue peak flags at the footprint); DAP-seq from the folder's dapseq.csv (stress TFs).
    KMATE_PANEL=arch3v2 python defense_slides/make_pkp3_slide.py        (compute node, env kmate)
Writes defense_slides/examples/PKP3/PKP3_slide79.{png,svg} (transparent)."""
import importlib.util, os, sys, json
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import slide_style as S  # noqa: E402

def _imp(name, path):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m); return m

Z = _imp("zoom_pc1", f"{S.G}/notebooks/figure_gea_pc1_zoom.py")
lib = Z.lib
FOLDER = f"{S.G}/genes/top_candidates/top_top_candidates/048_PKP3"
M = _imp("evidence_PKP3", f"{FOLDER}/evidence_PKP3.py")

UNIT, AXIS, HALF = 556065, "pc1", 8000
GENES = {  # sym -> (folder relative to repo root, scatter climate axis)
    "PKP3": ("genes/top_candidates/top_top_candidates/048_PKP3", "pc1"),
    "AT1G52180": ("genes/top_candidates/top_top_candidates/047_AT1G52180", "pc1"),
    "ABI5": ("genes/top_candidates/top_top_candidates/303_ABI5", "pc3"),
    "AFP2": ("genes/top_candidates/top_top_candidates/297_AFP2", "bio15"),
    "GORK": ("genes/candidates/260_GORK", "bio15"),
    "CIPK3": ("genes/top_candidates/top_top_candidates/016_CIPK3", "bio3"),
    "AOP1": ("genes/top_candidates/top_top_candidates/177_AOP1", "pc3"),
}
AXLAB = {"pc1": "Climate PC1  (cold, wet → warm, dry)", "pc3": "Climate PC3  (summer heat)",
         "bio15": "Precipitation seasonality (bio15)", "bio1": "Mean annual temperature (°C)",
         "bio3": "Isothermality (bio3)", "bio14": "Precipitation of driest month (bio14)"}

def load_gene(sym):
    folder = f"{S.G}/{GENES[sym][0]}"
    return _imp(f"evidence_{sym}", f"{folder}/evidence_{sym}.py"), folder, GENES[sym][1]
C_LEAD, C_SVHIT = "#B71C1C", "#1B5E20"
# DAP-seq stress categories -> colour
CAT = {"cold": "#2C6FB2", "ABA": "#1B9E77", "water": "#E08214"}
def tf_cat(go):
    go = str(go)
    if "ABA" in go: return "ABA"
    if "cold" in go and "water" not in go: return "cold"
    if "water" in go or "osmotic" in go or "salt" in go or "heat" in go: return "water"
    return "cold" if "cold" in go else "water"


def gradient(ax):
    c = json.load(open(f"{FOLDER}/candidate.json"))
    M.AXLAB[AXIS] = "Climate PC1  (cold, wet → warm, dry)"
    if hasattr(M, "SPLIT"): M.SPLIT[AXIS] = ("cold, wet", "warm, dry")
    D, p0, cl = M.garden(c, AXIS)
    M.pan_change(ax, M.gea_layer(c, cl), p0, cl, AXIS)
    ax.set_title("")


def trajectory(axis="pc1"):
    """Standalone 'frequency change over generations' across ALL gardens: per-plot dots coloured along the climate
    gradient, with the cold-third and warm-third mean trajectories (bold line + 95% CI ribbon). Bigger dots, narrow x."""
    c = json.load(open(f"{FOLDER}/candidate.json"))
    D, p0, cl = M.garden(c, axis)                         # D: site, generation, af; clim = garden value on axis
    norm, cmap = M.TH.climate_norm(axis), M.TH.climate_cmap(axis)
    g = D.drop_duplicates("site").set_index("site").clim  # per-garden climate
    q1, q2 = np.quantile(g, [1 / 3, 2 / 3])
    Sg = D.groupby(["site", "generation"]).agg(af=("af", "mean"), clim=("clim", "first")).reset_index()  # each garden once per gen
    with M.PS.style():
        for k in ("font.size", "axes.labelsize", "xtick.labelsize", "ytick.labelsize", "axes.titlesize", "legend.fontsize"):
            v = plt.rcParams[k]
            if isinstance(v, (int, float)): plt.rcParams[k] = v * 1.35
        fig = plt.figure(figsize=(3.3, 3.4)); ax = fig.add_axes([0.23, 0.16, 0.73, 0.78])
        rng = np.random.default_rng(0)
        ax.scatter(D.generation + rng.uniform(-0.1, 0.1, len(D)), (D.af - p0) * 100, s=17,
                   c=cmap(norm(D.clim)), alpha=0.45, lw=0, zorder=1)
        for sel, v, lab in [(g <= q1, cl.min(), "cold, wet"), (g >= q2, cl.max(), "warm, dry")]:
            sub = Sg[Sg.site.isin(g.index[sel])]
            m = sub.groupby("generation").af.agg(["mean", "sem"])
            gens = [0] + list(m.index)
            mean = [0] + list((m["mean"] - p0) * 100)
            lo = [0] + list((m["mean"] - p0 - 1.96 * m["sem"]) * 100)
            hi = [0] + list((m["mean"] - p0 + 1.96 * m["sem"]) * 100)
            col = cmap(norm(v))
            ax.fill_between(gens, lo, hi, color=col, alpha=0.16, lw=0, zorder=2)
            ax.plot(gens, mean, color=col, lw=2.6, marker="o", ms=6, mec="white", mew=1.1, zorder=3, label=lab)
        ax.axhline(0, color="0.65", ls=(0, (3, 2)), lw=1, zorder=0)
        ax.set_xticks([1, 2, 3]); ax.set_xlim(0.5, 3.35)
        ax.set_yticks([-25, 0, 25, 50, 75]); ax.set_yticklabels(["–25%", "0", "+25%", "+50%", "+75%"])
        ax.set_xlabel("Generations"); ax.set_ylabel("Allele frequency change")
        for sp in ("top", "right"): ax.spines[sp].set_visible(False)
        ax.legend(loc="upper left", frameon=False, handlelength=1.1, borderaxespad=0.1, labelspacing=0.3)
        out = os.path.join(HERE, "examples", "PKP3"); os.makedirs(out, exist_ok=True)
        for ext in ("png", "svg"):
            fig.savefig(os.path.join(out, f"PKP3_freqchange_all.{ext}"), dpi=200, transparent=True, bbox_inches="tight", pad_inches=0.06)
        print(f"wrote PKP3_freqchange_all ({len(D)} plots, {g.size} gardens, axis {axis})")


def scatter(sym="PKP3", axis=None):
    """Frequency change (p - p0) against the full climate gradient, clean aesthetics: per-plot dots coloured along the
    axis, the garden-mean regression line and r. White background, bigger dots, tidy spines."""
    M, FOLDER, gaxis = load_gene(sym); axis = axis or gaxis
    c = json.load(open(f"{FOLDER}/candidate.json"))
    D, p0, cl = M.garden(c, axis)
    norm, cmap = M.TH.climate_norm(axis), M.TH.climate_cmap(axis)
    gm = D.groupby("site").agg(af=("af", "mean"), clim=("clim", "first")); gm["y"] = gm.af - p0
    r = float(np.corrcoef(gm.clim, gm.y)[0, 1]); b, a0 = np.polyfit(gm.clim, gm.y, 1)
    with M.PS.style():
        for k in ("font.size", "axes.labelsize", "xtick.labelsize", "ytick.labelsize"):
            v = plt.rcParams[k]
            if isinstance(v, (int, float)): plt.rcParams[k] = v * 1.35
        fig = plt.figure(figsize=(4.0, 3.2)); ax = fig.add_axes([0.2, 0.18, 0.77, 0.75]); ax.set_facecolor("white")
        ax.grid(True, color="0.93", lw=0.6, zorder=0)
        ax.scatter(D.clim, (D.af - p0) * 100, s=16, c=cmap(norm(D.clim)), alpha=0.5, lw=0, zorder=1)
        xs = np.array([D.clim.min(), D.clim.max()]); ax.plot(xs, (a0 + b * xs) * 100, color="0.2", lw=2.2, zorder=3)
        ax.axhline(0, color="0.6", ls=(0, (3, 2)), lw=1, zorder=0)
        ax.set_xlabel(AXLAB.get(axis, axis)); ax.set_ylabel("Frequency change (p – p0), %")
        for sp in ("top", "right"): ax.spines[sp].set_visible(False)
        ax.text(0.03, 0.97, f"r = {r:+.2f}", transform=ax.transAxes, ha="left", va="top",
                fontsize=plt.rcParams["axes.labelsize"], color="0.25")
        out = os.path.join(HERE, "examples", sym); os.makedirs(out, exist_ok=True)
        for ext in ("png", "svg"):
            fig.savefig(os.path.join(out, f"{sym}_freqchange_scatter.{ext}"), dpi=200, transparent=True, bbox_inches="tight", pad_inches=0.06)
        print(f"wrote {sym}_freqchange_scatter (r={r:+.2f}, {g_n(D)} gardens)")


def g_n(D):
    return D.site.nunique()


def zoom(fig, rect):
    T = lib.GEA_TILE
    sv = pd.read_csv(f"{T}/lfmm_sv_gen9_{AXIS}.csv", usecols=["chrom", "pos", "ref_len", "alt_len", "pval", "unit"])
    si = pd.read_csv(f"{T}/lfmm_smallindel_gen9_{AXIS}.csv", usecols=["chrom", "pos", "ref_len", "alt_len", "pval", "unit"])
    snp_n = sum(1 for _ in open(f"{T}/lfmm_snp_gen9_{AXIS}.csv")) - 1
    for df in (sv, si): df["nlp"] = -np.log10(df.pval.clip(lower=1e-300))
    bs, bn = -np.log10(0.05 / len(sv)), -np.log10(0.05 / snp_n)
    GN, SYM = Z.gene_models(), Z.load_symbols()
    row = sv[sv.unit == UNIT].iloc[0]
    d = Z.zoom_data(row, HALF, sv, si)
    x, y, w, h = rect
    # gene track
    t = fig.add_axes([x, y + h + 0.004, w, 0.028])
    g = GN[(GN.chrom == row.chrom) & (GN.end > d["lo"]) & (GN.start < d["hi"])]
    for q in g.itertuples():
        main = SYM.get(q.gene, q.gene) == "PKP3"
        t.plot([max(q.start, d["lo"]), min(q.end, d["hi"])], [0, 0], color=C_LEAD if main else "0.65", lw=6, solid_capstyle="butt")
        if main: t.text((max(q.start, d["lo"]) + min(q.end, d["hi"])) / 2, 0.5, "PKP3", ha="center", va="bottom",
                        fontsize=15, fontstyle="italic", color=C_LEAD, clip_on=False)
    t.set_xlim(d["lo"], d["hi"]); t.set_ylim(-0.6, 1.6); t.axis("off")
    # scatter
    a = fig.add_axes(rect)
    for k in ("S", "si"):
        q = d[k].sort_values("r2", na_position="first")
        a.scatter(q.pos, q.nlp, s=26, c=[Z.LD(Z.NORM(v)) if np.isfinite(v) else "white" for v in q.r2], edgecolors="0.45", lw=0.3, zorder=2)
    a.scatter(d["hollow"].pos, d["hollow"].nlp, s=22, facecolors="white", edgecolors="0.6", lw=0.5, zorder=1)
    a.scatter(d["sv"].pos, d["sv"].nlp, s=70, marker="D", c=[Z.LD(Z.NORM(v)) if np.isfinite(v) else "white" for v in d["sv"].r2],
              edgecolors="0.25", lw=0.5, zorder=3)
    a.scatter([row.pos], [row.nlp], s=230, marker="D", color=C_LEAD, edgecolors="black", lw=0.9, zorder=5)
    a.axhline(bs, color=C_SVHIT, lw=1.1, ls=(0, (3, 2)), zorder=0)
    a.axhline(bn, color="0.3", lw=1.1, ls=(0, (1, 1.5)), zorder=0)
    a.set_xlim(d["lo"], d["hi"]); a.set_ylim(0, 9.5); a.set_yticks([0, 3, 6, 9])
    a.set_xticks([]); a.tick_params(axis="y", labelsize=13)
    a.spines["bottom"].set_visible(False)
    a.set_ylabel("–log10 $p$", fontsize=15)
    x1 = d["hi"] - (d["hi"] - d["lo"]) * 0.03
    a.plot([x1 - 5000, x1], [0.95, 0.95], color="black", lw=1.5, transform=a.get_xaxis_transform(), clip_on=False)
    a.text(x1 - 2500, 0.90, "5 kb", transform=a.get_xaxis_transform(), ha="center", va="top", fontsize=12)
    # r2 colourbar, top-left (the emptiest corner of the window)
    cb = fig.add_axes([x + 0.02, y + h - 0.055, 0.1, 0.013])
    cb.imshow(np.linspace(0, 1, 100)[None, :], aspect="auto", cmap=Z.LD, extent=(0, 1, 0, 1)); cb.set_yticks([])
    cb.set_xticks([0, 1]); cb.tick_params(labelsize=10, length=0, pad=1)
    cb.text(1.08, 0.5, "r² with SV", transform=cb.transAxes, ha="left", va="center", fontsize=11)
    return d, row


def tracks(fig, x, w, lo, hi, fp0, fp1):
    mid = (fp0 + fp1) / 2; fpw = max(fp1 - fp0, (hi - lo) * 0.012)
    # ATAC track: per-tissue peak at the footprint (atac_overlap.csv flags), directly under the zoom
    AO = pd.read_csv(f"{S.G}/genes/convergence/results{lib.VSUF}/atac_overlap.csv")
    r = AO[AO.unit == UNIT].iloc[0]
    aa = fig.add_axes([x, 0.43, w, 0.08]); aa.set_xlim(lo, hi); aa.set_ylim(-0.5, 3.5); aa.axis("off")
    for i, ti in enumerate(["shoot", "root", "leaf", "flower"]):
        aa.text(lo - (hi - lo) * 0.015, i, ti, ha="right", va="center", fontsize=11, color="0.4")
        if int(r[f"atac_{ti}"]) > 0:
            aa.add_patch(plt.Rectangle((fp0, i - 0.3), fpw, 0.6, facecolor="#6BAED6", edgecolor="none"))
    aa.text(lo - (hi - lo) * 0.12, 1.5, "ATAC", ha="right", va="center", fontsize=13, rotation=90, color="0.25")
    # DAP-seq track: the footprint, then the bound stress TFs as a clean colour-grouped list beneath it
    DS = pd.read_csv(f"{FOLDER}/dapseq.csv"); st = DS[DS.is_stress_tf == True].copy()
    st["cat"] = st.stress_go.map(tf_cat)
    da = fig.add_axes([x, 0.15, w, 0.26]); da.set_xlim(lo, hi); da.set_ylim(0, 1); da.axis("off")
    da.text(lo - (hi - lo) * 0.12, 0.72, "DAP-seq", ha="right", va="center", fontsize=13, rotation=90, color="0.25")
    da.add_patch(plt.Rectangle((fp0, 0.86), fpw, 0.09, facecolor="0.82", edgecolor="0.4", lw=0.8))   # footprint
    da.text(mid, 0.985, "deleted TE (1,274 bp)", ha="center", va="bottom", fontsize=12, color="0.3")
    da.annotate("", xy=(mid, 0.70), xytext=(mid, 0.86), arrowprops=dict(arrowstyle="-", color="0.6", lw=0.9))
    groups = [("cold", "cold", sorted(st[st.cat == "cold"].tf_name)),
              ("ABA", "ABA", sorted(st[st.cat == "ABA"].tf_name)),
              ("water", "drought / osmotic", sorted(st[st.cat == "water"].tf_name))]
    yy = 0.60
    for cat, lab, tfs in groups:
        if not tfs: continue
        da.text(mid, yy, f"{lab}:  " + ", ".join(tfs), ha="center", va="center", fontsize=13, color=CAT[cat])
        yy -= 0.19


def main():
    with M.PS.style():
        for k in ("font.size", "axes.labelsize", "xtick.labelsize", "ytick.labelsize", "legend.fontsize"):
            v = plt.rcParams[k]
            if isinstance(v, (int, float)): plt.rcParams[k] = v * 1.25
        fig = plt.figure(figsize=(8.2, 8.3))
        gradient(fig.add_axes([0.28, 0.855, 0.44, 0.12]))                # narrow, centred gradient on top
        d, row = zoom(fig, [0.14, 0.52, 0.72, 0.23])
        fp0, fp1 = row.pos, row.pos + int(row.ref_len) - 1
        try:
            tracks(fig, 0.14, 0.72, d["lo"], d["hi"], fp0, fp1)
        except Exception as e:
            print("tracks failed:", repr(e))
        out = os.path.join(HERE, "examples", "PKP3"); os.makedirs(out, exist_ok=True)
        for ext in ("png", "svg"):
            fig.savefig(os.path.join(out, f"PKP3_slide79.{ext}"), dpi=200, transparent=True, bbox_inches="tight", pad_inches=0.08)
        print("wrote", os.path.join(out, "PKP3_slide79.{png,svg}"))


if __name__ == "__main__":
    if "--scatter" in sys.argv:
        syms = [a for a in sys.argv[1:] if not a.startswith("--")]
        for s in syms or ["PKP3"]:
            scatter(s)
    elif "--traj" in sys.argv:
        trajectory()
    else:
        main()
