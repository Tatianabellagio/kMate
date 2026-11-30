"""Chapter 3 defense slide, the two top SV peaks on climate PC1 side by side: PKP3 (1.3 kb) and AT1G52180 aquaporin-like (680 bp).
Each column: the locus zoom of sv_snp_tag (make_gea_tagging_slides.zoom: every tested variant coloured by r2 with the SV event),
the SV against Col-0 (Col-0 carries a TE, the carriers lack it; TE family from the gene's own evidence script, te_record), and
the frequency change of the minor (carrier) allele against garden PC1 (the GEA pool layer, gea_layer; r over the 30 garden means,
as the example slides).
    KMATE_PANEL=arch3v2 python defense_slides/make_gea_pair_slides.py     (compute node, env kmate, a few minutes)
Frames (defense_slides/geas/):
  pair_pc1_1   the two locus zooms
  pair_pc1_2   adds what the SV is
  pair_pc1_3   adds the frequency change across the gardens
"""
import io
import contextlib
import json
import os
import sys

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import slide_style as S  # noqa: E402
import make_gea_tagging_slides as TG  # noqa: E402
import make_example_slides as X  # noqa: E402
Z, lib = TG.Z, TG.lib

TOPIC, AXIS = "geas", "pc1"
GENES = [("PKP3", 556065, "PKP3"), ("AT1G52180", 552990, "AT1G52180 aquaporin-like")]
C_TE, C_LEAD = "#2E7D6E", TG.C_LEAD
W, H = S.W, S.H
COLS = [1.0, 7.45]; CW = 5.4                                  # column left edges and width (in)


def fx(x_in, y_top_in, w_in, h_in):
    """figure-fraction rect from inches measured from the top"""
    return [x_in / W, 1 - (y_top_in + h_in) / H, w_in / W, h_in / H]


def structure(fig, x, sym, c, M, d, n_car, n_ref):
    a = fig.add_axes(fx(x, 3.75, CW, 0.75))
    pos, rl = int(c["pos"]), int(c["ref_len"]); te = M.te_record(c)
    fam = str(te.top_family).split(",")[0] if te is not None and pd.notna(te.top_family) else "TE"
    for yy, lab, gap in ((1, f"Col-0 and {n_ref} founders", False), (0, f"{n_car} carriers", True)):
        if gap:
            a.plot([d["lo"], pos], [yy, yy], color="0.3", lw=2); a.plot([pos + rl, d["hi"]], [yy, yy], color="0.3", lw=2)
        else:
            a.plot([d["lo"], d["hi"]], [yy, yy], color="0.3", lw=2)
            a.add_patch(Rectangle((pos, yy - 0.18), rl, 0.36, color=C_TE, zorder=3))
            n = rl - 1                                      # the deleted segment: REF minus its shared anchor base
            a.text(pos + rl + (d["hi"] - d["lo"]) * 0.01, yy + 0.22, f"{n / 1000:.1f} kb {fam} TE" if n >= 1000 else f"{n} bp {fam} TE",
                   ha="left", va="bottom", fontsize=13, color=C_TE)
        a.text(d["lo"], yy + 0.22, lab, ha="left", va="bottom", fontsize=13, color="0.25")   # above its line, inside the column
    a.set_xlim(d["lo"], d["hi"]); a.set_ylim(-0.5, 1.7); a.axis("off")


def change(fig, x, sym, c, M, first):
    a = fig.add_axes(fx(x, 4.95, CW, 1.95))
    cl = M.GR.climate_series(AXIS)
    with contextlib.redirect_stdout(io.StringIO()):
        D = M.gea_layer(M.minor(c) if hasattr(M, "minor") else c, cl)
    p0 = M.GG.plotted_p0(c)
    norm, cmap = M.TH.climate_norm(AXIS), M.TH.climate_cmap(AXIS)
    a.scatter(D.clim, D.af - p0, s=10, c=cmap(norm(D.clim)), lw=0, alpha=0.5, zorder=2)
    g = D.groupby("site").agg(y=("af", "mean"), x=("clim", "first")); g["y"] -= p0
    a.scatter(g.x, g.y, s=55, c=cmap(norm(g.x)), edgecolor="0.2", lw=0.6, zorder=4)
    b = np.polyfit(g.x, g.y, 1); xx = np.linspace(g.x.min(), g.x.max(), 10)
    a.plot(xx, np.polyval(b, xx), color="0.15", lw=1.6, zorder=5); a.axhline(0, color="0.5", lw=0.8, ls=(0, (3, 2)), zorder=1)
    r, p = stats.pearsonr(g.x, g.y)
    a.text(0.02, 0.97, f"r = {r:+.2f}, {len(g)} gardens".replace("-", "–"), transform=a.transAxes, ha="left", va="top", fontsize=14)
    a.set_xlabel("Climate PC1, cold and wet → warm and dry", fontsize=14)
    a.set_ylim(-0.3, 0.9)                                     # one scale for both genes (data: -0.25 to 0.83)
    assert (D.af - p0).between(-0.3, 0.9).all()
    if first: a.set_ylabel("Change in carrier\nfrequency", fontsize=14)
    a.tick_params(labelsize=12)
    print(f"  {sym}: p0 {p0:.3f}, r over {len(g)} garden means {r:+.3f} (p {p:.2g})")
    return a


def main():
    T = lib.GEA_TILE
    sv = pd.read_csv(f"{T}/lfmm_sv_gen9_{AXIS}.csv", usecols=["chrom", "pos", "ref_len", "alt_len", "pval", "unit"])
    si = pd.read_csv(f"{T}/lfmm_smallindel_gen9_{AXIS}.csv", usecols=["chrom", "pos", "ref_len", "alt_len", "pval", "unit"])
    snp_n = sum(1 for _ in open(f"{T}/lfmm_snp_gen9_{AXIS}.csv")) - 1
    for d in (sv, si): d["nlp"] = -np.log10(d.pval.clip(lower=1e-300))
    bs, bn = -np.log10(0.05 / len(sv)), -np.log10(0.05 / snp_n)
    GN, SYM = Z.gene_models(), Z.load_symbols()
    G = {}
    for sym, u, name in GENES:
        M, folder = X.load(sym); c = json.load(open(f"{folder}/candidate.json")); assert c["unit"] == u
        assert int(c["ref_len"]) > int(c["alt_len"]), f"{sym}: drawn as a deletion against Col-0"
        car, ref = M.carriers(c)
        row = sv[sv.unit == u].iloc[0]; d = Z.zoom_data(row, TG.HALF, sv, si)
        print(f"{sym}: {len(car)} carriers, {len(ref)} non-carriers; TE {M.te_record(c).top_family if M.te_record(c) is not None else None}")
        G[sym] = (M, c, row, d, len(car), len(ref), name)
    for step in (1, 2, 3):
        fig = S.frame()
        for x, (sym, *_) in zip(COLS, GENES):
            M, c, row, d, nc, nr, name = G[sym]
            TG.zoom(fig, fx(x, 1.3, CW, 2.1), row, d, bs, bn, GN, SYM, sym, name, None)
            if step >= 2: structure(fig, x, sym, c, M, d, nc, nr)
            if step >= 3: change(fig, x, sym, c, M, x == COLS[0])
        fig.text(0.45 / W, 1 - 2.35 / H, "–log10 $p$", rotation=90, ha="center", va="center", fontsize=14)
        S.save(fig, TOPIC, f"pair_{AXIS}_{step}")


if __name__ == "__main__":
    main()
