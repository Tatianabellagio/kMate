"""For the GEA example genes: on every climate axis, the candidate's GEA -log10 p (its own class run, against that class's
Bonferroni) and r of garden-mean frequency change against the garden climate, computed exactly as the slide's panel A
(the gene's evidence script: gea_layer, plotted_p0, one point per garden), over all gardens and over the gardens in the
species' native range (every garden outside the USA, from the phase-1 site_info.txt). Helps choose which axis a slide shows.
    KMATE_PANEL=arch3v2 python defense_slides/example_axes.py SYM [SYM ...]     (compute node, env kmate, ~1 min per gene)
Prints only; writes nothing.
"""
import contextlib
import io
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import make_example_slides as X  # noqa: E402


SITE_INFO = "/global/scratch/projects/fc_moilab/projects/grenenet-phase1/drive_zenodo/data/site_info.txt"
_SI = pd.read_csv(SITE_INFO, sep="\t", header=None, skiprows=1, usecols=[0, 3], names=["site", "country"])
US = set(_SI.site[_SI.country.str.strip() == "US"])


def table(sym):
    M, folder = X.load(sym)
    c = json.load(open(f"{folder}/candidate.json"))
    AXN, BON = M.axis_cache([c["unit"]])
    cls = "sv" if c["vclass"] == "sv" else "smallindel"
    cc = M.minor(c) if hasattr(M, "minor") else c             # as the slide: AFP2-style sheets plot the minor allele
    p0 = M.GG.plotted_p0(c)
    rows = []
    for ax in M.AXES:
        with contextlib.redirect_stdout(io.StringIO()):
            D = M.gea_layer(cc, M.GR.climate_series(ax))
        g = D.groupby("site").agg(y=("af", "mean"), x=("clim", "first")); g["y"] -= p0
        r, _ = stats.pearsonr(g.x, g.y)
        n_ = g[~g.index.isin(US)]; rn, pn = stats.pearsonr(n_.x, n_.y)
        a = AXN[(AXN.unit == c["unit"]) & (AXN.axis == ax) & (AXN.cls == cls)]
        nlp = a.nlp.max() if len(a) else np.nan
        rows.append(dict(axis=ax, gea_nlp=round(nlp, 2), bonf=round(BON.loc[ax, cls], 2), sig=bool(nlp > BON.loc[ax, cls]),
                         r_gardens=round(r, 3), gardens=len(g), r_native=round(rn, 3), p_native=float(f"{pn:.2g}"), native=len(n_)))
    T = pd.DataFrame(rows).sort_values("gea_nlp", ascending=False)
    print(f"\n{sym} ({c['gene']}, {c.get('label', '')}); best axis {c['axis']}, slide axis {M.display_axis(c, AXN)}")
    print(T.to_string(index=False), flush=True)


if __name__ == "__main__":
    for s in sys.argv[1:]:
        table(s)
