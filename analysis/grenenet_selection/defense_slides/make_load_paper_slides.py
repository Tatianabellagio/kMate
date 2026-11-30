"""Chapter 3 defense slides, "SVs are a load", in the style of the paper's Figures 2 and 3 (burden/figures.ipynb), enlarged for
a slide and split into builds. Same data, colours, markers and layout logic as the paper panels: the notebook's data cells are
executed as they are, so every number is the paper figure's number (KMATE_PANEL, arch3v2 = 30 gardens, site 33 excluded).
Frames with an identical layout within each series, so flipping between slides works as an animation; transparent background.
    python defense_slides/make_load_paper_slides.py       (env basic, compute node)
Frames (defense_slides/purifying_selection/):
  forest_{1,2,3}      Fig 2C: 1 the six regions and coding SNPs; 2 adds TE and non-TE content; 3 fades all but coding sequence
  (all regions_* frames: column 0 is the coding SNP burden, effect only, per SNP)
  regions_temp_{1,2,3} the same three steps for the change per °C of garden temperature: no refits, refits, split by content
  regions_2_no_refits regions_2 without the equal-size refits, same layout
  regions_{1,2,3,4}   1 number of SVs per region; 2 adds the fitness effect and equal-size refits; 3 the same zoomed out to the
                      axis of 4; 4 the bars opened into TE and non-TE content, the effects of those two classes
  coding_forest_{1,2} Fig 2C reduced to coding sequence for the talk: 1 coding SNPs and coding SVs; 2 adds TE and non-TE content
  gardens_{1,2,3}     Fig 3A: TE-content coding SV effect, each garden fitted on its own (fit.R per_garden), with its 95% CI; the six
                      temperature columns revealed cold, middle, warm
  gardens_4           gardens_3 with the names replaced by one temperature bar, each garden a tick under its own point, and
                      leader lines to evenly spaced labels for the site photos (SITES)
  gardens_5           gardens_4 with gardens whose 95% CI excludes 0 filled, the rest open, and the count per column
  alleles_bar_{1,2}   alleles_{1,2} on the axes and temperature bar of gardens_4, so the two slides flip into each other
  alleles_{1,2}       Fig 3B: frequency change vs matched SNPs; 1 TE-content coding SVs; 2 adds the other three classes
  expression_hist_{1,2,3}  Fig 2B's histogram: no coding SV, + non-TE coding SVs only, + TE-content coding SV
  expression_{1,2}    Fig 2B: 1 expression of genes by coding SV class; 2 adds the paired within-gene comparison
"""
import json
import os
import sys

import numpy as np
import pandas as pd  # noqa: F401  (used by the notebook cells)
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.transforms as mtr

__file__ = os.path.abspath(__file__)                        # lib's panel guard resolves it after the chdir below
sys.path.insert(0, os.path.dirname(__file__))
import slide_style as S  # noqa: E402

TOPIC = "purifying_selection"
BURDEN = os.path.join(S.G, "burden")

# ---------------------------------------------------------------- data: the paper notebook's cells, unchanged
NB = json.load(open(os.path.join(BURDEN, "figures.ipynb")))
ns = {}
cwd = os.getcwd(); os.chdir(BURDEN)                         # the notebook resolves its paths from os.path.abspath("")
for i in (1, 4, 5, 6, 7):
    c = NB["cells"][i]
    assert c["cell_type"] == "code"
    src = "".join(l for l in c["source"] if not l.lstrip().startswith("%"))
    exec(compile(src, f"figures.ipynb cell {i}", "exec"), ns)
os.chdir(cwd)
import importlib; importlib.reload(S)                       # re-apply the slide rcParams after the notebook's imports
plt.rcParams["savefig.transparent"] = True

REG, mixc, M1, CMAPG, NORM = ns["REG"], ns["mixc"], ns["M1"], ns["CMAPG"], ns["NORM"]
LW, TN = 2.0, 1.0                                           # data lines, everything else (the paper's 1 and 0.5 pt, enlarged)
W, H = S.W, S.H
X0, X1, GAPC = 1.15, W - 0.3, 0.14                          # the six garden-temperature columns
WC = (X1 - X0 - 5 * GAPC) / 6
TEXT, TICK = 15, 13


def ax_in(fig, x, y, w, h, **k):
    """axes placed in inches from the top left"""
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H], **k)


def style(a):
    a.spines["top"].set_visible(False); a.spines["right"].set_visible(False)
    a.tick_params(labelsize=TICK)
    a.set_axisbelow(True)


# ---------------------------------------------------------------- Fig 2C, the forest
FROWS, BANDS = ns["FROWS"], ns["bands"]
_lims = lambda vals, dots: (min(min(e - 1.96 * se for e, se, _ in vals), min(d.min() for d in dots)),
                           max(max(e + 1.96 * se for e, se, _ in vals), max(d.max() for d in dots)))
_lo, _hi = _lims([r["L"] for r in FROWS], [r["Ld"] for r in FROWS])
FX = (_lo - 0.3, _hi + 0.17 * (_hi - _lo))                  # room for the counts, as in the paper
_lo, _hi = _lims([r["R"] for r in FROWS if r["R"]], [r["Rd"] for r in FROWS if r["R"]])
FXR = (_lo - 0.03, _hi + 0.03)                              # every whisker and refit inside the axes


def forest(step):
    """step 1: regions; 2: + content; 3: as 2, everything but coding sequence faded."""
    fig = S.frame()
    y0, h, xl = 1.3, 5.25, 2.0
    w = (W - 0.3 - xl - 0.2) / 2
    cL, cR = ax_in(fig, xl, y0, w, h), ax_in(fig, xl + w + 0.2, y0, w, h)
    faded = lambda lab: step == 3 and lab != "CDS"
    for a in (cL, cR):
        style(a); a.spines["left"].set_visible(False)
        for hi, lo, lab in BANDS:
            col = mixc(REG[lab], "white", 0.9) if lab else "0.95"
            a.axhspan(lo, hi, color=col, alpha=0.35 if faded(lab) else 1.0, zorder=0, lw=0)
        a.axvline(0, color="0.45", lw=TN, ls=(0, (3, 2)), zorder=1)
    rng = np.random.default_rng(0)
    group = None
    for r in FROWS:
        group = r["label"] if r["kind"] != "sub" else group
        r["_group"] = group
        show = r["kind"] != "sub" or step >= 2
        alpha = 0.22 if (step == 3 and group != "CDS") else 1.0
        for a, v, dots in ((cL, r["L"], r["Ld"]), (cR, r["R"], r["Rd"])):
            if v is None or not show:
                continue
            e, s_, p = v; big = r["kind"] in ("all", "snp")
            a.plot([e - 1.96 * s_, e + 1.96 * s_], [r["y"]] * 2, color=r["col"], lw=LW, alpha=alpha, solid_capstyle="round", zorder=3)
            a.scatter([e], [r["y"]], s=95 if big else 62, marker=r["mk"], color=r["col"] if p < 0.05 else "white",
                      edgecolor=r["col"], linewidth=LW, alpha=alpha, zorder=4)
            if len(dots):
                a.scatter(dots, r["y"] - 0.28 + rng.uniform(-0.04, 0.04, len(dots)), s=8, color=r["col"], alpha=0.55 * alpha,
                          linewidth=0, zorder=3)
    cL.set_xlim(*FX); cR.set_xlim(*FXR)
    _btr = mtr.blended_transform_factory(cL.transAxes, cL.transData)
    labels = []
    for r in FROWS:
        show = r["kind"] != "sub" or step >= 2
        alpha = 0.3 if (step == 3 and r["_group"] != "CDS") else 1.0
        if r["n"] is not None and show:
            cL.text(0.985, r["y"], f"{r['n']:,}", transform=_btr, ha="right", va="center", fontsize=12, alpha=alpha,
                    color=mixc(r["col"], "black", 0.15))
        labels.append(r["label"] if show else "")
    cL.set_yticks([r["y"] for r in FROWS]); cL.set_yticklabels(labels, fontsize=13)
    for tk, r in zip(cL.get_yticklabels(), FROWS):
        tk.set_color("0.15" if r["kind"] in ("all", "snp") else mixc(r["col"], "black", 0.15))
        tk.set_alpha(0.3 if (step == 3 and r["_group"] != "CDS") else 1.0)
    cL.tick_params(axis="y", length=0)
    cR.set_yticks([]); cR.spines["left"].set_visible(False)
    for a in (cL, cR):
        a.set_ylim(min(b_[1] for b_ in BANDS) - 0.05, BANDS[0][0] + 0.05)
    cL.set_xlabel("Fitness effect per carried SV (%)", fontsize=TEXT); cR.set_xlabel("Change per °C of garden temperature (%)", fontsize=TEXT)
    hs = [plt.Line2D([], [], marker="s", ls="", color="0.3", ms=9, label="all SVs in the location"),
          plt.Line2D([], [], marker="o", ls="", color="0.3", ms=8, label="TE content"),
          plt.Line2D([], [], marker="^", ls="", color="0.3", ms=8, label="non-TE content"),
          plt.Line2D([], [], marker="o", ls="", color="0.3", ms=3.5, alpha=0.6, label="equal-size refits"),
          plt.Line2D([], [], marker="s", ls="", mfc="white", mec="0.3", ms=9, label="open: permutation p of 0.05 or more")]
    leg = fig.legend(handles=hs, loc="lower center", bbox_to_anchor=(0.58, 1 - (y0 - 0.02) / H), ncol=5, frameon=False, fontsize=12,
                     handletextpad=0.2, columnspacing=1.1)
    if step == 1:                                           # same legend in every build, the content entries hidden
        for k_ in (1, 2):
            leg.legend_handles[k_].set_alpha(0); leg.get_texts()[k_].set_alpha(0)
    S.save(fig, TOPIC, f"forest_{step}")


# ---------------------------------------------------------------- Fig 2C reduced to coding sequence, for the talk
CODING = [r for r in FROWS if r["kind"] == "snp" or r["label"] == "CDS"]
_i = FROWS.index(CODING[-1])
CODING += FROWS[_i + 1:_i + 3]                              # the CDS row and its TE and non-TE content rows
assert [r["label"] for r in CODING] == ["coding SNPs", "CDS", "TE content", "non-TE content"]
CODING_LABEL = {"coding SNPs": "Coding SNPs", "CDS": "Coding SVs", "TE content": "TE content", "non-TE content": "non-TE content"}
_cv = [r["L"] for r in CODING]; _cr = [r["R"] for r in CODING if r["R"]]
CX = (min(e - 1.96 * se for e, se, _ in _cv) - 0.4, max(e + 1.96 * se for e, se, _ in _cv) + 0.4)
CXR = (min(e - 1.96 * se for e, se, _ in _cr) - 0.05, max(e + 1.96 * se for e, se, _ in _cr) + 0.05)


def coding_forest(step):
    """step 1: coding SVs against coding SNPs; 2: + TE and non-TE content. One row per class, no refits or counts."""
    fig = S.frame()
    y0, h, xl = 1.55, 4.55, 2.6
    w = (W - 0.4 - xl - 0.35) / 2
    cL, cR = ax_in(fig, xl, y0, w, h), ax_in(fig, xl + w + 0.35, y0, w, h)
    ys = [3.0, 2.0, 1.0, 0.0]
    for a in (cL, cR):
        style(a); a.spines["left"].set_visible(False)
        a.axhspan(2.5, 3.5, color="0.95", zorder=0, lw=0)
        a.axhspan(-0.5, 2.45, color=mixc(REG["CDS"], "white", 0.9), zorder=0, lw=0)
        a.axvline(0, color="0.45", lw=TN, ls=(0, (3, 2)), zorder=1)
        a.set_ylim(-0.5, 3.5); a.set_yticks([])
    for r, y in zip(CODING, ys):
        show = r["kind"] != "sub" or step >= 2
        if show:
            for a, v in ((cL, r["L"]), (cR, r["R"])):
                if v is None:
                    continue
                e, s_, p = v; big = r["kind"] in ("all", "snp")
                a.plot([e - 1.96 * s_, e + 1.96 * s_], [y, y], color=r["col"], lw=LW * 1.6, solid_capstyle="round", zorder=3)
                a.scatter([e], [y], s=230 if big else 190, marker=r["mk"], color=r["col"] if p < 0.05 else "white", edgecolor=r["col"],
                          linewidth=LW * 1.2, zorder=4)
            cL.text(-0.02, y, CODING_LABEL[r["label"]], transform=cL.get_yaxis_transform(), ha="right", va="center", fontsize=17,
                    color="0.15" if r["kind"] != "sub" else mixc(r["col"], "black", 0.15), weight="bold" if r["kind"] == "all" else "normal")
    cL.set_xlim(*CX); cR.set_xlim(*CXR)
    cL.set_xlabel("Fitness effect per carried variant (%)", fontsize=16); cR.set_xlabel("Change per °C of garden temperature (%)", fontsize=16)
    fig.text((W - 0.4) / W, 1 - (y0 - 0.15) / H, "Open marker: permutation p of 0.05 or more", ha="right", va="center", fontsize=12.5, color="0.35")
    S.save(fig, TOPIC, f"coding_forest_{step}")


# ---------------------------------------------------------------- where the SVs are, then their fitness effect by region
REGIONS = [r for r in FROWS if r["kind"] == "all"]
assert sum(r["n"] for r in REGIONS) == len(ns["E"])          # the six locations partition the SV events of the models
SUBROWS = {r["label"]: FROWS[FROWS.index(r) + 1:FROWS.index(r) + 3] for r in REGIONS}
assert all([x["label"] for x in v] == ["TE content", "non-TE content"] for v in SUBROWS.values())
assert all(sum(x["n"] for x in SUBROWS[r["label"]]) == r["n"] for r in REGIONS)
_ry = lambda rows: (min(min(r["L"][0] - 1.96 * r["L"][1], r["Ld"].min()) for r in rows) - 0.2,
                    max(max(r["L"][0] + 1.96 * r["L"][1], r["Ld"].max()) for r in rows) + 0.2)
SNP_ROW = next(r for r in FROWS if r["kind"] == "snp")       # effects only: SNPs have no bar, there are orders of magnitude more
RY_ZOOM = _ry([SNP_ROW] + REGIONS)
RY_WIDE = _ry([SNP_ROW] + REGIONS + [x for v in SUBROWS.values() for x in v])
_ryt = lambda rows: (min(min(r["R"][0] - 1.96 * r["R"][1], r["Rd"].min()) for r in rows) - 0.02,
                     max(max(r["R"][0] + 1.96 * r["R"][1], r["Rd"].max()) for r in rows) + 0.02)
RYT_ZOOM = _ryt(REGIONS)
RYT_WIDE = _ryt(REGIONS + [x for v in SUBROWS.values() for x in v])
BX = 2.35, W - 2.35 - 2.1                                    # left edge and width of the columns: narrower than the slide


def effect(a, x_, r, ms, dx, rng, refits=True, temp=False):
    """one model estimate: 95% CI, marker (filled when permutation p < 0.05), equal-size refits beside it"""
    e, se, p = r["R"] if temp else r["L"]
    dots = r["Rd"] if temp else r["Ld"]
    a.plot([x_, x_], [e - 1.96 * se, e + 1.96 * se], color=r["col"], lw=LW * 1.4, solid_capstyle="round", zorder=3)
    a.scatter([x_], [e], s=ms, marker=r["mk"], color=r["col"] if p < 0.05 else "white", edgecolor=r["col"], linewidth=LW, zorder=4)
    jit = x_ + dx + rng.uniform(-dx / 5, dx / 5, len(dots))
    if refits:
        a.scatter(jit, dots, s=11, color=r["col"], alpha=0.6, linewidth=0, zorder=3)


def regions(step, refits=True, temp=False, name=None):
    """step 1: number of SVs per region; 2: + fitness effect and equal-size refits, axis fitted to the regions;
    3: the same on the axis of step 4 (flipping 2 to 3 zooms out); 4: each region split by TE and non-TE content."""
    fig = S.frame()
    x0, w = BX; xs = np.arange(1, len(REGIONS) + 1)         # column 0 is the coding SNPs
    top = ax_in(fig, x0, 1.45, w, 1.85); bot = ax_in(fig, x0, 3.8, w, 2.85)
    style(top); style(bot)
    rng = np.random.default_rng(0)
    for a in (top, bot):
        a.set_xlim(-0.5, len(REGIONS) + 0.5)
        a.spines["left"].set_visible(False); a.spines["bottom"].set_visible(False)
        a.tick_params(axis="y", length=0)
    OFF, BARW = 0.21, 0.42                                   # TE and non-TE side by side in the effects of step 4; bar width
    for x_, r in zip(xs, REGIONS):
        top.text(x_, r["n"], f"{r['n']:,}", ha="center", va="bottom", fontsize=13, color=mixc(r["col"], "black", 0.15))
        if step < 4:
            top.bar(x_, r["n"], width=BARW, color=r["col"], lw=0)
        else:                                                # the same bar, opened: TE content below, non-TE content above
            bottom = 0
            for q, tc in zip(SUBROWS[r["label"]], ("white", "0.1")):
                top.bar(x_, q["n"], bottom=bottom, width=BARW, color=q["col"], lw=0)
                if q["n"] >= 800:
                    top.text(x_, bottom + q["n"] / 2, f"{q['n']:,}", ha="center", va="center", fontsize=11.5, color=tc)
                else:                                        # too thin to hold its count
                    top.text(x_ + BARW / 2 + 0.03, bottom + q["n"] / 2, f"{q['n']:,}", ha="left", va="center", fontsize=11.5, color=mixc(q["col"], "black", 0.15))
                bottom += q["n"]
    top.set_ylim(0, max(r["n"] for r in REGIONS) * 1.33); top.set_ylabel("Number of SVs", fontsize=TEXT)
    top.set_xticks(np.r_[0, xs]); top.tick_params(axis="x", length=0, pad=8)   # names under the bars, in the same place in every build
    top.set_xticklabels(["" if temp else "coding SNPs"] + ["coding SVs" if r["label"] == "CDS" else r["label"] for r in REGIONS], fontsize=14.5)
    for tk, r in zip(top.get_xticklabels(), [SNP_ROW] + REGIONS):
        tk.set_color(mixc(r["col"], "black", 0.15))
    if temp:                                                 # no coding SNP term with temperature: its column stays empty, so slides align
        bot.set_ylim(*(RYT_ZOOM if step == 2 else RYT_WIDE))
    else:
        bot.set_ylim(*(RY_ZOOM if step == 2 else RY_WIDE))
    bot.set_xticks([])
    if step == 1:
        bot.set_visible(False)
    else:
        if not temp:
            effect(bot, 0, SNP_ROW, 170, 0.16, rng, refits)     # no band: a comparison beside the regions, not a region
        for x_, r in zip(xs, REGIONS):
            bot.axvspan(x_ - 0.46, x_ + 0.46, color=mixc(r["col"], "white", 0.9), zorder=0, lw=0)
            if step < 4:
                effect(bot, x_, r, 170, 0.16, rng, refits, temp)
            else:
                for dx, q in zip((-OFF, OFF), SUBROWS[r["label"]]):
                    effect(bot, x_ + dx, q, 130, 0.09, rng, True, temp)
        bot.axhline(0, color="0.45", lw=TN, ls=(0, (3, 2)), zorder=1)
        bot.set_ylabel("Change in effect per °C\nof garden temperature (%)" if temp else "Fitness effect per\ncarried variant (%)", fontsize=TEXT)
        hs = [plt.Line2D([], [], marker="s", ls="", color="0.3", ms=9, label="all SVs" if temp else "all variants"),
              plt.Line2D([], [], marker="o", ls="", color="0.3", ms=8, label="TE content (dark)"),
              plt.Line2D([], [], marker="^", ls="", color="0.3", ms=8, label="non-TE content (light)"),
              plt.Line2D([], [], marker="o", ls="", color="0.3", ms=3.8, alpha=0.6, label="equal-size refits"),
              plt.Line2D([], [], marker="s", ls="", mfc="white", mec="0.3", ms=9, label="open: permutation p of 0.05 or more")]
        leg = fig.legend(handles=hs, loc="center", bbox_to_anchor=((x0 + w / 2) / W, 1 - 6.9 / H), ncol=5, frameon=False, fontsize=12,
                         handletextpad=0.2, columnspacing=1.1)
        hide = (1, 2) if step < 4 else ((0,) if temp else ())
        for k_ in hide + (() if refits else (3,)):           # same legend in every build, what is not drawn hidden
            leg.legend_handles[k_].set_alpha(0); leg.get_texts()[k_].set_alpha(0)
    S.save(fig, TOPIC, name or f"regions_{step}" + ("" if refits else "_no_refits"))


# ---------------------------------------------------------------- Fig 3A, the coding SV effect per garden
_g, _x, _b, _e = ns["_g"], ns["_x"], ns["_bp"], ns["_ep"]    # TE-content coding burden, each garden on its own (fit.R per_garden)
_mP = ns["_mP"]
GRP6, GL6 = ns["GRP6"], ns["GL6"]
_labs = np.array(ns["_lab"])
GQ = np.array([GRP6[int(s_)] for s_ in _g.garden])


def _gx(q):
    """x limits of garden column q (its temperatures, padded) and its coldest and warmest garden, as gardens() sets them"""
    xs = _x[GQ == q]; lo_, hi_ = xs.min(), xs.max(); pad = max(0.12, 0.12 * (hi_ - lo_))
    return lo_ - pad, hi_ + pad, lo_, hi_


GX = [_gx(q) for q in range(6)]
SITES = [(None, "Lautaret", "France", 0.4), ("Brixen", "Brixen", "Austria"), ("Bergen", "Bergen", "Norway"),
         ("Tuebingen", "Tübingen", "Germany"), ("Barcelona", "Barcelona", "Spain"), ("Duke", "Duke", "USA"),
         ("Cadiz", "Cadiz", "Spain"), ("Sde Boker", "Sde Boker", "Israel")]
# gardens_4 labels: the photo sites of the Chapter 2 diagram, one slot per photo. Lautaret is not one of the 30 gardens
# (no tick on the bar), so it is labelled with its own temperature and gets no leader line.


def temp_bar(fig, cl, ytop):
    """gardens_4: the six columns' temperature axes drawn as one colour bar under the plot, so every garden's tick sits at its
    own x in the plot (column padding takes the colour of its end garden, gaps blend between columns), with leader lines from
    the SITES to evenly spaced labels for the photos."""
    yb, hb = ytop + 0.12, 0.3
    xi = np.linspace(X0, X1, 3000); t = np.empty_like(xi)
    xg = np.empty(len(_x))
    for q, (a0, a1, lo_, hi_) in enumerate(cl):
        c0 = X0 + q * (WC + GAPC)
        m_ = (xi >= c0) & (xi <= c0 + WC)
        t[m_] = np.clip(a0 + (xi[m_] - c0) / WC * (a1 - a0), lo_, hi_)
        if q < 5:
            g_ = (xi > c0 + WC) & (xi < c0 + WC + GAPC)
            t[g_] = hi_ + (xi[g_] - c0 - WC) / GAPC * (cl[q + 1][2] - hi_)
        xg[GQ == q] = c0 + (_x[GQ == q] - a0) / (a1 - a0) * WC
    bx = ax_in(fig, X0, yb, X1 - X0, hb)
    bx.imshow(CMAPG(NORM(t))[None], aspect="auto", extent=(X0, X1, 0, 1), interpolation="bilinear")
    bx.vlines(xg, 0, 1, color="0.15", lw=TN)
    bx.set_xlim(X0, X1); bx.set_ylim(0, 1); bx.axis("off")
    fx, fy = (lambda v: v / W), (lambda v: 1 - v / H)
    slot = (X1 - X0) / len(SITES); yl = yb + hb + 0.62
    for i, (key, name, country, *tc) in enumerate(SITES):
        xs_ = X0 + (i + 0.5) * slot
        if key is None:
            tc = tc[0]
        else:
            j = np.flatnonzero(np.char.find(_labs.astype(str), key) >= 0); assert len(j) == 1, key; j = j[0]; tc = _x[j]
            fig.add_artist(plt.Line2D([fx(xg[j]), fx(xg[j]), fx(xs_)], [fy(yb + hb), fy(yb + hb + 0.1), fy(yl - 0.06)],
                                      color=CMAPG(NORM(tc)), lw=LW * 0.8))
        fig.text(fx(xs_), fy(yl), name, ha="center", va="top", fontsize=14, color=S.TXT)
        fig.text(fx(xs_), fy(yl + 0.27), f"{country}\n{tc:.1f} °C", ha="center", va="top", fontsize=11.5,
                 color=S.GRAY, linespacing=1.3)
        print(f"    gardens_4 label {name}: {_labs[j] if key else 'not one of the 30 gardens'}, {tc:.2f} °C")


def gardens(step, bar=False, summary=False):
    """step 1: the two coldest temperature columns; 2: + the two middle ones; 3: all six.
    bar: the garden names replaced by temp_bar (saved as gardens_4).
    summary: as bar, gardens whose 95% CI excludes 0 filled, the rest open, and the count per column (saved as gardens_5)."""
    fig = S.frame()
    y0, h = 1.55, 2.95
    shown = 2 * step
    axs, cl = [], []
    for q in range(6):
        a = ax_in(fig, X0 + q * (WC + GAPC), y0, WC, h, sharey=axs[0] if axs else None); axs.append(a)
        style(a); a.spines["bottom"].set_visible(False); a.spines["left"].set_visible(False); a.tick_params(axis="y", length=0)
        m_ = GQ == q; xs, ys, es = _x[m_], _b[m_], _e[m_]
        lo_, hi_ = xs.min(), xs.max(); pad = max(0.12, 0.12 * (hi_ - lo_)); a.set_xlim(lo_ - pad, hi_ + pad)
        cl.append((lo_ - pad, hi_ + pad, lo_, hi_))
        a.tick_params(axis="x", which="both", bottom=False, labelbottom=False)
        a.axhline(0, color="0.15", lw=LW, zorder=1)
        a.axhline(_mP, color="0.6", lw=LW, zorder=1)
        if q:
            plt.setp(a.get_yticklabels(), visible=False); a.tick_params(axis="y", length=0); a.spines["left"].set_visible(False)
        if q >= shown:
            continue
        a.errorbar(xs, ys, yerr=es, fmt="none", ecolor="0.72", elinewidth=TN * 1.3, zorder=2)
        cs = [CMAPG(NORM(x_)) for x_ in xs]
        if summary:
            sig = (ys + es) < 0
            a.scatter(xs[sig], ys[sig], s=85, color=[c for c, s_ in zip(cs, sig) if s_], edgecolor="0.3", linewidth=TN, zorder=3)
            a.scatter(xs[~sig], ys[~sig], s=85, facecolor="white", edgecolor=[c for c, s_ in zip(cs, sig) if not s_],
                      linewidth=LW, zorder=3)
            a.text(0.04, 0.03, f"{sig.sum()} of {len(sig)} below 0", transform=a.transAxes, ha="left", va="bottom",
                   fontsize=TEXT, color=CMAPG(NORM(xs.mean())))
        else:
            a.scatter(xs, ys, s=85, color=cs, edgecolor="0.3", linewidth=TN, zorder=3)
        if bar or summary:
            continue
        # garden names under the column: ticks fan from each garden's temperature to its label so none overlap
        gap = 0.2 * (hi_ - lo_ + 2 * pad) / WC; o = np.argsort(xs); xl = xs[o].astype(float).copy()
        for _ in range(2000):
            dd = np.diff(xl); bad = dd < gap
            if not bad.any():
                break
            for i_ in np.where(bad)[0]:
                sh = (gap - dd[i_]) / 2; xl[i_] -= sh; xl[i_ + 1] += sh
        XL = np.empty_like(xl); XL[o] = xl; tr = a.get_xaxis_transform(); f = 1 / h
        for x_, xq, l_ in zip(xs, XL, _labs[m_]):
            a.plot([x_, x_, xq, xq], [0, -0.05 * f, -0.17 * f, -0.22 * f], transform=tr, color="0.5", lw=TN, clip_on=False)
            a.text(xq, -0.26 * f, l_, transform=tr, rotation=90, ha="center", va="top", color="0.2", fontsize=11.5)
    room = 2.6 if bar or summary else 0                     # gardens_4 and 5 alike, for gardens_5's counts under the data
    axs[0].set_ylim(min((_b - _e).min(), 0) - 0.3 - room, max((_b + _e).max(), 0) + 0.3)
    axs[0].set_ylabel("Fitness effect per carried\nTE-content coding SV (%)", fontsize=TEXT)
    # the all-gardens line and the colour bar of the garden points, same map and range as the paper
    cy, cx1 = y0 - 0.22, X1 - 3.65
    yc = 1 - (cy + 0.06) / H
    fig.add_artist(plt.Line2D([X0 / W, (X0 + 0.35) / W], [yc, yc], color="0.6", lw=LW))
    fig.text((X0 + 0.42) / W, yc, "all gardens together", ha="left", va="center", color="0.3", fontsize=13)
    cax = ax_in(fig, cx1 - 1.5, cy, 1.5, 0.12)
    mpl.colorbar.ColorbarBase(cax, cmap=CMAPG, norm=NORM, orientation="horizontal", ticks=[]).outline.set_linewidth(TN / 2)
    fig.text((cx1 - 1.57) / W, yc, f"{NORM.vmin:.0f}", ha="right", va="center", fontsize=13)
    fig.text((cx1 + 0.07) / W, yc, f"{NORM.vmax:.0f}", ha="left", va="center", fontsize=13)
    fig.text(X1 / W, yc, "Garden mean annual temperature (°C)", ha="right", va="center", fontsize=13)
    if summary:                                             # marker key, in the legend row after "all gardens together"
        for i_, (fc, lab) in enumerate((("0.45", "95% CI below 0"), ("white", "95% CI includes 0"))):
            xm = X0 + 2.55 + i_ * 1.95
            fig.add_artist(plt.Line2D([xm / W], [yc], marker="o", ms=9, mfc=fc, mec="0.45", mew=LW if fc == "white" else TN,
                                      ls="none"))
            fig.text((xm + 0.15) / W, yc, lab, ha="left", va="center", color="0.3", fontsize=13)
    if bar or summary:
        temp_bar(fig, cl, y0 + h)
    S.save(fig, TOPIC, "gardens_5" if summary else "gardens_4" if bar else f"gardens_{step}")


# ---------------------------------------------------------------- Fig 3B, allele trajectories
CCOL_T, TRJ, GEX = ns["CCOL_T"], ns["TRJ"], ns["GEX"]
GENS = ns["GENS"]
_all = np.concatenate([np.r_[TRJ[c][1].ravel(), TRJ[c][2].ravel()] for c in CCOL_T]
                      + [GEX[c].to_numpy().ravel() for c in CCOL_T])
YE = (np.nanmin(_all) * 1.02, np.nanmax(_all) * 1.02)


def alleles(step, bar=False):
    """step 1: TE-content coding SVs; 2: + the other three classes.
    bar: the axes of gardens_4 (same columns, same height, room for the tick labels) and its temperature bar, so slide 64
    flips into this one (saved as alleles_bar_{step})."""
    fig = S.frame()
    y0, h = (1.55, 2.55) if bar else (1.75, 4.45)
    t = np.arange(len(GENS) + 1)
    rj = np.random.default_rng(1)
    off = dict(zip(CCOL_T, (-0.15, -0.05, 0.05, 0.15)))
    axs = []
    for q in range(6):
        a = ax_in(fig, X0 + q * (WC + GAPC), y0, WC, h, sharey=axs[0] if axs else None); axs.append(a); style(a)
    for nm, (col, ls, lw, mk) in CCOL_T.items():
        draw = nm == "TE · CDS" or step >= 2
        lo, hi = TRJ[nm][1], TRJ[nm][2]
        for q, a in enumerate(axs):
            st = [s_ for s_ in GEX[nm].index if GRP6[s_] == q]
            for gi, g in enumerate(GEX[nm].columns):
                v = GEX[nm].loc[st, g].dropna().to_numpy()
                jit = np.full(len(v), gi + off[nm]) + rj.uniform(-0.03, 0.03, len(v))      # drawn alike in every step
                if gi and len(v) and draw:
                    a.scatter(jit, v, s=14, marker=mk, color=col, alpha=0.45, linewidth=0, zorder=1)
            if draw:
                a.fill_between(t, lo[q], hi[q], color=col, alpha=0.10, lw=0, zorder=0)
                a.plot(t, TRJ[nm][0][q], ls=ls, marker=mk, ms=8, color=col, lw=lw * 1.8, mec="white", mew=TN, zorder=3)
    for q, a in enumerate(axs):
        a.axhline(0, ls=(0, (3, 2)), lw=TN, color="0.55"); a.set_xticks(t)
        a.annotate(GL6[q], xy=(0.05, 0.04), xycoords="axes fraction", color=CMAPG(q / 5), fontsize=14,
                   weight="normal" if bar else "bold")
        if q:
            plt.setp(a.get_yticklabels(), visible=False); a.tick_params(axis="y", length=0)
    axs[0].set_ylim(*YE)
    axs[0].set_ylabel("Frequency change\nvs matched SNPs", fontsize=TEXT)
    if bar:                                                 # the bar sits where gardens_4 has it: the axis title goes beside the ticks
        fig.text((X0 - 0.12) / W, 1 - (y0 + h + 0.2) / H, "Generation", ha="right", va="center", fontsize=TICK + 1)
        temp_bar(fig, GX, 1.55 + 2.95)
    else:
        fig.text((X0 + X1) / 2 / W, 1 - (y0 + h + 0.42) / H, "Generation", ha="center", va="center", fontsize=TEXT)
    h_ = [plt.Line2D([], [], ls=v[1], marker=v[3], ms=8, color=v[0], lw=v[2] * 1.8, mec="white", mew=TN, label=nm) for nm, v in CCOL_T.items()]
    leg = fig.legend(handles=h_, loc="lower right", bbox_to_anchor=(X1 / W, 1 - (y0 - 0.02) / H), ncol=4, frameon=False, fontsize=13.5,
                     columnspacing=1.6, handlelength=2.2)
    if step == 1:                                           # same legend in every build, the other classes hidden
        for k_ in (1, 2, 3):
            leg.legend_handles[k_].set_alpha(0); leg.get_texts()[k_].set_alpha(0)
    S.save(fig, TOPIC, f"alleles_bar_{step}" if bar else f"alleles_{step}")


# ---------------------------------------------------------------- Fig 2B, expression
_e0, _eN, _eT, PR_, GXC, GXL = ns["_e0"], ns["_eN"], ns["_eT"], ns["PR_"], ns["GXC"], ns["GXL"]


def expression(step):
    """step 1: expression per gene class; 2: + the paired comparison, as its own axes so it can be large."""
    fig = S.frame()
    y0, h = 1.55, 4.75
    b = ax_in(fig, 1.05, y0, 6.85, h); style(b)
    bins = np.linspace(-0.25, 10, 42)
    b.hist(_e0, bins=bins, density=True, color="0.85", lw=0)
    b.hist(_eN, bins=bins, density=True, histtype="step", color=GXC["non-TE"], lw=LW)
    b.hist(_eT, bins=bins, density=True, histtype="step", color=GXC["TE"], lw=LW)
    for v_, c_ in ((np.median(_e0), "0.45"), (np.median(_eN), GXC["non-TE"]), (np.median(_eT), GXC["TE"])):
        b.axvline(v_, color=c_, lw=TN, ls=(0, (3, 2)))
    b.set_xlim(-0.25, 10); b.set_xlabel("Mean gene expression (log2 CPM + 1)", fontsize=TEXT); b.set_ylabel("Density of genes", fontsize=TEXT)
    trb = b.get_xaxis_transform()
    b.text(0, 1.015, "TE-content coding SV", transform=b.transAxes, ha="left", va="bottom", color=GXC["TE"], fontsize=14)
    for v_, c_, l_ in ((np.median(_eN), GXC["non-TE"], "non-TE coding SVs only"), (np.median(_e0), "0.45", "no coding SV")):
        b.text(v_ + 0.09, 0.985, l_, transform=trb, rotation=90, ha="left", va="top", color=c_, fontsize=14)
    if step >= 2:
        ib = ax_in(fig, 9.05, y0, 3.95, h); style(ib); trp = ib.get_xaxis_transform()
        for k_, g in enumerate(("TE", "non-TE")):
            d_ = PR_[PR_.grp == g]; x0 = k_ * 2.3; col = GXC[g]
            for r in d_.itertuples():
                ib.plot([x0, x0 + 1], [r.ref, r.alt], color=col, alpha=0.25, lw=TN, zorder=1)
            ib.plot([x0, x0 + 1], [d_.ref.mean(), d_.alt.mean()], color=mixc(col, "black", 0.15), lw=LW * 1.4, marker="o", ms=9,
                    mec="white", mew=TN, zorder=3)
            ib.text(x0 + 0.5, 1.015, GXL[g], transform=trp, ha="center", va="bottom", color=mixc(col, "black", 0.15), fontsize=14)
        ib.set_xticks([0, 1, 2.3, 3.3]); ib.set_xticklabels(["no SV", "SV"] * 2, fontsize=TICK); ib.tick_params(axis="x", length=0, pad=4)
        ib.set_xlim(-0.35, 3.65); ib.set_ylim(bottom=0); ib.set_ylabel("Expression (log2 CPM + 1)", fontsize=TEXT)
    S.save(fig, TOPIC, f"expression_{step}")


def expression_hist(step):
    """Fig 2B's histogram alone: 1 genes with no coding SV; 2 + genes with only non-TE coding SVs; 3 + genes with a TE-content coding SV."""
    fig = S.frame()
    y0, h = 1.55, 4.75
    b = ax_in(fig, 2.75, y0, 8.0, h); style(b)
    bins = np.linspace(-0.25, 10, 42)
    top_ = max(np.histogram(v_, bins=bins, density=True)[0].max() for v_ in (_e0, _eN, _eT))
    b.hist(_e0, bins=bins, density=True, color="0.85", lw=0)
    trb = b.get_xaxis_transform()
    rows = [(_e0, "0.45", "no coding SV", 1), (_eN, GXC["non-TE"], "non-TE coding SVs only", 2), (_eT, GXC["TE"], None, 3)]
    for d_, c_, l_, st in rows:
        if step < st:
            continue
        if st > 1:
            b.hist(d_, bins=bins, density=True, histtype="step", color=c_, lw=LW)
        b.axvline(np.median(d_), color=c_, lw=TN, ls=(0, (3, 2)))
        if l_:
            b.text(np.median(d_) + 0.09, 0.985, l_, transform=trb, rotation=90, ha="left", va="top", color=c_, fontsize=14)
    if step >= 3:
        b.text(0, 1.015, "TE-content coding SV", transform=b.transAxes, ha="left", va="bottom", color=GXC["TE"], fontsize=14)
    b.set_xlim(-0.25, 10); b.set_ylim(0, top_ * 1.05)        # the same axes in every build
    b.set_xlabel("Mean gene expression (log2 CPM + 1)", fontsize=TEXT); b.set_ylabel("Density of genes", fontsize=TEXT)
    S.save(fig, TOPIC, f"expression_hist_{step}")


if __name__ == "__main__":
    print(f"panel {ns['lib'].PANEL}, {len(ns['GARDENS'])} gardens -> {S.HERE}/{TOPIC}/")
    print(f"    TE coding, each garden on its own: negative in {(_b < 0).sum()} of {len(_b)}; CI below 0 in {((_b + _e) < 0).sum()}, above 0 in "
          f"{((_b - _e) > 0).sum()}; all gardens {_mP:+.2f}%; r with temperature {np.corrcoef(_x, _b)[0, 1]:.2f}; half-width {_e.min():.2f} to {_e.max():.2f}")
    for s_ in (1, 2, 3):
        forest(s_)
    regions(2, refits=False)
    regions(2, refits=False, temp=True, name="regions_temp_1")
    regions(2, temp=True, name="regions_temp_2")
    regions(4, temp=True, name="regions_temp_3")
    for r in [x for r in REGIONS for x in [r] + SUBROWS[r["label"]]]:
        print(f"    temp {r['label']}: {r['R'][0]:+.3f} (p = {r['R'][2]:.2g})")
    for s_ in (1, 2, 3, 4):
        regions(s_)
    for s_ in (1, 2):
        coding_forest(s_)
    for r in REGIONS:
        print(f"    {r['label']}: {r['n']:,} SVs, {r['L'][0]:+.3f}% (p = {r['L'][2]:.2g})")
    for r in CODING:
        print(f"    {r['label']}: {r['L'][0]:+.3f}% (p = {r['L'][2]:.2g}); per °C " + (f"{r['R'][0]:+.3f}% (p = {r['R'][2]:.2g})" if r['R'] else "not fitted"))
    for s_ in (1, 2, 3):
        gardens(s_)
    gardens(3, bar=True)
    gardens(3, summary=True)
    for s_ in (1, 2):
        alleles(s_)
        alleles(s_, bar=True)
    for s_ in (1, 2):
        expression(s_)
    for s_ in (1, 2, 3):
        expression_hist(s_)
