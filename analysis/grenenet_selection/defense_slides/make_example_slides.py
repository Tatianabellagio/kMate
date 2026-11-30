"""Chapter 3 defense slides, the GEA examples: each gene's paper evidence sheet (genes/.../<NNN>_<SYM>/evidence_<SYM>.py, the
figure in notebooks/paper_figures/candidate_genes/) split into slide frames. Every panel is drawn by that gene's own script
(same data, same functions); only the layout and the text size change.
    KMATE_PANEL=arch3v2 python defense_slides/make_example_slides.py [SYM ...]     (compute node, env kmate; default: all)
Frames (defense_slides/examples/<SYM>/<SYM>_*.{png,svg}, one folder per gene):
  <SYM>_1_selection   frequency change against the garden climate | trajectories over the three generations
                      (axis: AXIS[sym] if set, else the sheet's display_axis)
  <SYM>_2_locus       GEA -log10 p and LD around the variant, the variant against Col-0, motifs, ATAC, DAP-seq
  <SYM>_3_<panel>     each extra panel of the sheet on its own (stress atlas, expression, flowering, drought compendium)
"""
import importlib.util
import json
import os
import sys

import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import slide_style as S  # noqa: E402

GENES = {"PKP3": "genes/top_candidates/top_top_candidates/048_PKP3",
         "CIPK3": "genes/top_candidates/top_top_candidates/016_CIPK3",
         "AFP2": "genes/top_candidates/top_top_candidates/297_AFP2",
         "GORK": "genes/candidates/260_GORK",
         "AOP1": "genes/top_candidates/top_top_candidates/177_AOP1",
         "AT1G52180": "genes/top_candidates/top_top_candidates/047_AT1G52180",
         "ABI5": "genes/top_candidates/top_top_candidates/303_ABI5",
         "CPK32": "genes/candidates/337_CPK32"}
AXIS = {"PKP3": "pc1"}  # slide axis when it is not the sheet's own choice (display_axis prefers a bioclim variable to a PC)
PC_LABEL = {"pc1": ("Climate PC1 (cold, wet → warm, dry)", ("cold, wet", "warm, dry"))}   # gardens' pc1: +0.84 bio1, -0.93 bio18
TOPIC = "examples"
SCALE = 1.35          # text size relative to the paper sheet
W = 7.2               # frame width (in) at paper text size; the slide shows it ~1.8x larger


def load(sym):
    folder = f"{S.G}/{GENES[sym]}"
    spec = importlib.util.spec_from_file_location(f"evidence_{sym}", f"{folder}/evidence_{sym}.py")
    M = importlib.util.module_from_spec(spec); spec.loader.exec_module(M)
    return M, folder


def bigger():
    for k in ("font.size", "axes.labelsize", "xtick.labelsize", "ytick.labelsize", "legend.fontsize"):
        v = plt.rcParams[k]
        if isinstance(v, (int, float)): plt.rcParams[k] = v * SCALE
    M_PS.LEGEND = 7 * SCALE           # paper_style.LEGEND is 7; set, not multiplied (the module is shared by every gene)


def save(fig, name, tight=True):
    out = os.path.join(S.HERE, TOPIC, name.split("_")[0]); os.makedirs(out, exist_ok=True)
    for ext in ("svg", "png"):
        fig.savefig(os.path.join(out, f"{name}.{ext}"), dpi=200, bbox_inches="tight" if tight else None, pad_inches=0.05)
    plt.close(fig); print(f"  {os.path.relpath(out, S.HERE)}/{name}", flush=True)


def slides(sym):
    global M_PS
    M, folder = load(sym)
    M_PS = M.PS
    # the sheet's data, exactly as figure() prepares it
    c = json.load(open(f"{folder}/candidate.json"))
    AXN, BON = M.axis_cache([c["unit"]])
    car, ref = M.carriers(c)
    axis = AXIS.get(sym) or M.display_axis(c, AXN)
    if axis in PC_LABEL:                                  # slide wording only, the gene's script is not edited
        M.AXLAB[axis], M.SPLIT[axis] = PC_LABEL[axis]
    D, p0, cl = M.garden(c, axis)
    af = f"{folder}/atlas.csv"
    ATL = M.pd.read_csv(af) if os.path.exists(af) else None
    M.snp_p(axis, c["chrom"], 0, 0)
    extra = [k for k in ("stress", "expression", "flowering", "drought") if M.adds(k, c, car, ref, folder, ATL)]
    print(f"{sym}: axis {axis}, extra panels {extra or 'none'}", flush=True)
    with M.PS.style():
        bigger()
        # 1 selection: change against climate | trajectories
        fig = plt.figure(figsize=(W, 3.0))
        a = fig.add_axes([0.08, 0.17, 0.4, 0.7]); M.pan_change(a, M.gea_layer(M.minor(c) if hasattr(M, "minor") else c, cl), p0, cl, axis)   # as the sheet: AFP2's panel A is the minor allele
        a = fig.add_axes([0.6, 0.17, 0.37, 0.7]); M.pan_traj(a, D, p0, cl, axis)
        save(fig, f"{sym}_1_selection")
        # 2 locus stack, top-down inches as in figure()
        Wf, Hf = W, 9.0
        fig = plt.figure(figsize=(Wf, Hf))
        def ax_in(x, y, w, h): return fig.add_axes([x / Wf, 1 - (y + h) / Hf, w / Wf, h / Hf])
        M.pan_stack(fig, ax_in, 1.25, 0.3, 5.0, c, car, ref, axis, BON, folder, None)
        save(fig, f"{sym}_2_locus")
        # 3 each extra panel on its own
        for k in extra:
            if k == "stress":
                fig = plt.figure(figsize=(5.2, 3.6)); a = fig.add_axes([0.3, 0.2, 0.45, 0.75]); M.pan_stress(a, ATL, fig)
                for t in a.get_yticklabels(): t.set_fontsize(plt.rcParams["ytick.labelsize"] * 0.85)   # the sheet sets 5.5 pt
            elif k == "expression":
                fig = plt.figure(figsize=(3.6, 3.0)); a = fig.add_axes([0.25, 0.2, 0.7, 0.68]); M.pan_expr(a, c, car, ref)
            elif k == "flowering":
                fig = plt.figure(figsize=(4.4, 3.0)); a = fig.add_axes([0.18, 0.2, 0.78, 0.62]); M.pan_flowering(a, c, car, ref, folder)
            elif k == "drought":
                fig = plt.figure(figsize=(4.6, 3.6)); a = fig.add_axes([0.14, 0.15, 0.82, 0.72]); M.pan_drought(a, c)
            save(fig, f"{sym}_3_{k}")


if __name__ == "__main__":
    for s in sys.argv[1:] or list(GENES):
        slides(s)
