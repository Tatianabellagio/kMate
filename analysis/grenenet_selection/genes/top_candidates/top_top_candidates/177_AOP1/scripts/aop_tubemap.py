#!/usr/bin/env python
"""SV tube map of the GS-AOP locus (Chr4 1.328-1.376 Mb): fork of 013_CRK_cluster/scripts/crk_cluster_tubemap.py
(2026-10-14), drawn from aop_region.py. Same construction (one node per SV site, one box per allele or event, one tube per
distinct founder SV haplotype, no-calls not imputed). Tube colour, AOP_COLOR=chemotype (default) or bio10:
  chemotype  GS-AOP chemotype of the founders (Katz et al. 2021, eLife 10:e67784, Supplementary file 1; dominant class
             among alkenyl / hydroxyalkyl / methylsulfinyl GSLs; grey = not measured); a tube splits where its founders
             differ in chemotype, so each tube is one chemotype
  bio10      median home mean temperature of the warmest quarter (pc3 correlates best with bio10 across the gardens,
             r = 0.55; founders' homes projected on the gardens' pc3 fall outside the gardens' range, so pc3 itself is not used)
Only the tube maps (main(events)) are adapted; the flow map (draw_flow) is the CRK code, unused here.
Writes 177_AOP1/aop_tubemap[_events]_<colour>.{png,pdf} and _haplotypes.csv. Env kmate, compute node.
"""
import os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcol
from matplotlib.patches import FancyBboxPatch, Polygon, ConnectionPatch

HERE = os.path.dirname(os.path.abspath(__file__))                # 013_CRK_cluster/scripts: this cluster's own scripts
GS = "/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection"
CONV = f"{GS}/genes/convergence"                                  # shared, read-only helpers (lib, units, theme)
for p in (HERE, CONV, GS, f"{CONV}/v2"):
    if p not in sys.path: sys.path.insert(0, p)
import lib                                                        # noqa: E402
import plot_theme as TH                                           # noqa: E402
import units as UN                                                # noqa: E402
import aop_region as CR                                           # noqa: E402

TH.apply()
COLOR = os.environ.get("AOP_COLOR", "chemotype"); assert COLOR in ("chemotype", "bio10")
CHEMO = {"alkenyl": "#C0392B", "hydroxyalkyl": "#2E7D32", "methylsulfinyl": "#7D3C98", "not measured": "#BDBDBD"}
MIN_BRANCH, MIN_SITE = 5, 5
W_NODE, GAP_X, GAP_Y = 1.6, 1.7, 7
EV_COL = CR.EV_COL
EVC = {1: "#1B9E77", 2: "#7570B3", 3: "#E7298A", 4: "#66A61E", 5: "#D95F02"}   # event colours, as the cluster evidence sheet


def box_event(ix, R, I):
    """(event number, pure) of a box: the significant event its allele records belong to; pure = every record does
    (a pooled 'rarer' box can mix a significant event with others). (None, False) when it holds no significant event."""
    if ix is None or not len(ix): return None, False
    ev = I.set_index("unit").event_n.reindex(list(R.loc[list(ix)].unit))
    evs = set(ev.dropna().astype(int))
    return (evs.pop(), bool(ev.notna().all())) if len(evs) == 1 else (None, False)


def outline(at, x, y0, y1, w, ev, pure, rounding, lw=2.4, fs=5.4):
    """thick outline of a significant event's box in the event's colour (dashed when the box also holds other events)"""
    at.add_patch(FancyBboxPatch((x, y0), w, y1 - y0, boxstyle=f"round,pad=0,rounding_size={rounding}", fill=False, ec=EVC[ev],
                                lw=lw, ls="-" if pure else (0, (3, 1.5)), zorder=7))
    at.text(x - 0.08, y0 + 0.5, f"event {ev}", ha="right", va="top", fontsize=fs, color=EVC[ev], zorder=8)
CR_AXLAB = {"bio1": "annual mean temp., °C", "bio11": "coldest-quarter temp., °C", "bio15": "precipitation seasonality, CV %",
            "bio6": "min. temp. coldest month, °C", "bio4": "temperature seasonality"}


def size_range(sizes):
    """label of a box in words: insertion / deletion and its size, or the range of a pooled box (AOP fork: '+105 bp'
    read poorly, the kind of change is spelled out and marked with a glyph, see KIND)"""
    lo_, hi_ = int(min(sizes)), int(max(sizes))
    if lo_ > 0: return f"insertion {lo_:,} bp" if lo_ == hi_ else f"insertions {lo_:,} to {hi_:,} bp"
    if hi_ < 0: return f"deletion {-hi_:,} bp" if lo_ == hi_ else f"deletions {-hi_:,} to {-lo_:,} bp"
    return f"mixed, {-lo_:,} bp deletion to {hi_:,} bp insertion"


def kind_of(lab):
    return "ins" if lab.startswith("insertion") else ("del" if lab.startswith("deletion") else ("mix" if lab.startswith("mixed") else None))
KIND = {"ins": ("^", "insertion (founders carry extra sequence)"), "del": ("v", "deletion (founders lack Col-0 sequence)"),
        "mix": ("D", "pooled rare alleles, deletions and insertions")}


def sites():
    """SV units (|alt - ref| > 50 bp) in the region, grouped into sites; per-unit GEA (SV-only run, 22 axes)."""
    U = UN._units()
    idx = np.where((U["chrom"].astype(str) == CR.CHROM) & (U["pos"] >= CR.LO) & (U["pos"] <= CR.HI))[0]
    I = UN.info(idx)
    I = I[(I.alt_len - I.ref_len).abs() > 50].sort_values(["pos", "unit"]).reset_index(drop=True)
    P = []
    for ax in CR.AXES:
        d = pd.read_csv(f"{CR.TILE}/lfmm_sv_gen9_{ax}.csv", usecols=["chrom", "unit", "pval"])
        d = d[d.unit.isin(I.unit)]
        P.append(d.assign(axis=ax, nlp=-np.log10(d.pval.clip(lower=1e-300))))
    P = pd.concat(P)
    P["sig"] = P.nlp > CR.BON.sv.iloc[0]
    I["tested"] = I.unit.isin(P.unit)
    best = P.sort_values("nlp").groupby("unit").tail(1).set_index("unit")
    I["best_axis"] = I.unit.map(best.axis); I["best_nlp"] = I.unit.map(best.nlp)
    I["sig_axes"] = I.unit.map(P[P.sig].groupby("unit").axis.apply(lambda a: ",".join(sorted(set(a), key=CR.AXES.index)))).fillna("")
    # sites: a shared position, or a REF span overlap with a TESTED unit. AOP fork: untested replacement alleles with long
    # REF spans (1,341,934 REF 11,867 bp; 1,350,811 REF 2,862 bp) chained 18 SVs into one node, where each founder sits in
    # one box only, which hid the 22 kb event (shown as 8 founders); they now sit at their start position only
    site, end, k = [], -1, -1
    for r in I.itertuples():
        if r.pos > end: k += 1
        span = r.pos + max(r.ref_len, 1) - 1 if r.tested else r.pos
        site.append(k); end = max(end if r.pos <= end else -1, span)
    I["site"] = site
    sig = I[I.sig_axes != ""].sort_values("pos")
    I["event_n"] = I.unit.map(dict(zip(sig.unit, range(1, len(sig) + 1))))
    return I


def prepare(events=False, sig_only=False):
    """sites, allele / event branches, founder states and tubes (distinct paths): the data behind every tube / flow map.
    events=False: one box per allele record; events=True: alleles merged into their SV event.
    sig_only: only the sites holding a significant event, and there the alleles of non-significant events pooled into one box."""
    AGG = "mean" if events else "median"
    I = sites()
    fid, car, cal, R = CR.record_matrix(I.unit.tolist())
    R = CR.describe(R)
    C = CR.founder_climate(fid)
    keep = [s for s, d in I.groupby("site") if d.tested.any() or car[:, R.index[R.unit.isin(d.unit)]].any(1).sum() >= MIN_SITE]
    if sig_only: keep = [s for s in keep if I[I.site == s].event_n.notna().any()]
    dropped = I[~I.site.isin(keep)]
    sigu = set(I[I.event_n.notna()].unit)
    I = I[I.site.isin(keep)]
    S = sorted(keep)
    NF = len(fid)
    state = np.zeros((NF, len(S)), int)                  # branch index per founder per site
    branches = []                                        # per site: list of (label, kind, record indices or None)
    for j, s in enumerate(S):
        units = I[I.site == s].unit.tolist()
        rec = R[R.unit.isin(units)].sort_values("carriers", ascending=False)
        anyc = car[:, rec.index].any(1); anycal = cal[:, rec.index].any(1)
        br = [("REF", "ref", None)]
        if events:                                       # one branch per SV event: carriers of any member allele
            ev = I[I.site == s].copy()
            ev["cols"] = [list(R.index[R.unit == u]) for u in ev.unit]
            ev["ncar"] = [int(car[:, c].any(1).sum()) for c in ev.cols]
            ev = ev.sort_values("ncar", ascending=False)
            for r in ev[ev.ncar >= MIN_BRANCH].itertuples():
                br.append((size_range([r.alt_len - r.ref_len]), "alt", r.cols))
            rare_ev = ev[ev.ncar < MIN_BRANCH]
            if len(rare_ev):                             # rare events pooled, labelled by their size range
                br.append((size_range(rare_ev.alt_len - rare_ev.ref_len), "rare", [c for cs in rare_ev.cols for c in cs]))
        else:                                            # one branch per allele record
            other = rec[~rec.unit.isin(sigu)] if sig_only else rec.iloc[:0]
            rec_ = rec[rec.unit.isin(sigu)] if sig_only else rec
            big = rec_[rec_.carriers >= MIN_BRANCH]
            rare = rec_[rec_.carriers < MIN_BRANCH]
            for ix, r in big.iterrows():                 # same-length alleles that differ in sequence: separate boxes, same label
                br.append((size_range([r["size"]]), "alt", [ix]))
            # rare records pooled: one box per significant event (so its box holds only that event), one for all others
            pools = [list(d.index) for _, d in rare[rare.unit.isin(sigu)].groupby("unit")]
            if (~rare.unit.isin(sigu)).any(): pools.append(list(rare.index[~rare.unit.isin(sigu)]))
            if len(other): pools.append(list(other.index))  # sig_only: the site's non-significant events, one box
            for cols_ in pools:
                br.append((size_range(rec.loc[cols_, "size"]), "rare", cols_))
        br.append(("no call", "nocall", None))
        st = np.full(NF, -1)
        st[anycal & ~anyc] = 0
        for b, (lab, kind, ix) in enumerate(br):         # a founder goes to the first (most carried) box it carries
            if kind in ("alt", "rare"):
                cx = car[:, ix].any(1); st[cx & ((st == -1) | (st == 0))] = b
        st[st == -1] = len(br) - 1
        state[:, j] = st
        branches.append(br)
    # haplotypes (tubes): distinct state rows, ordered lexicographically left to right
    H = pd.DataFrame(state).assign(f=fid, bio1=C.bio1.to_numpy(), bio10=C.bio10.to_numpy(), chemo=C.chemotype.to_numpy())
    key = list(range(len(S))) + (["chemo"] if COLOR == "chemotype" else [])
    H["chemo"] = pd.Categorical(H.chemo, categories=list(CHEMO), ordered=True)
    T = (H.groupby(key, sort=True, observed=True)
          .agg(n=("f", "size"), founders=("f", lambda x: " ".join(map(str, sorted(x)))),
               bio1=("bio1", AGG), bio10=("bio10", AGG)).reset_index())
    if "chemo" not in T: T["chemo"] = ""
    print(f"{len(S)} SV sites drawn ({len(dropped)} rare untested events left out), {NF} founders, {len(T)} distinct SV haplotypes; "
          f"largest: {', '.join(map(str, T.n.sort_values(ascending=False).head(8)))}")

    return dict(I=I, R=R, C=C, fid=fid, S=S, branches=branches, state=state, T=T, NF=NF, dropped=dropped, events=events, AGG=AGG)


def layout(P):
    """node x, box spans (site, branch) -> (y0, y1) and tube spans (tube, site) -> (y0, y1); y in founder units, top-down"""
    S, branches, state, T = P["S"], P["branches"], P["state"], P["T"]
    X = np.arange(len(S)) * (W_NODE + GAP_X)
    box = {}
    for j in range(len(S)):
        y = 0.0
        for b in range(len(branches[j])):
            n = int((state[:, j] == b).sum())
            if n == 0: continue
            box[j, b] = (y, y + n); y += n + GAP_Y
    span, fill = {}, {k: v[0] for k, v in box.items()}
    for t, r in T.iterrows():
        for j in range(len(S)):
            b = int(r[j]); y0 = fill[j, b]; span[t, j] = (y0, y0 + r.n); fill[j, b] = y0 + r.n
    return X, box, span, max(v[1] for v in box.values())


def draw_tubes(at, P, fs_in=5.6, fs_out=4.6, min_in=9, small_labels=True, ev_lw=2.4, ev_fs=5.4, tube_lw=0.15):
    """tubes, boxes (event boxes outlined in the event's colour) and box labels into `at`; returns (X, norm, cmap)"""
    S, branches, state, T, C, I, R, events = P["S"], P["branches"], P["state"], P["T"], P["C"], P["I"], P["R"], P["events"]
    X, box, span, Hmax = layout(P)
    norm, cmap = mcol.Normalize(np.nanpercentile(C.bio10, 2), np.nanpercentile(C.bio10, 98)), TH.climate_cmap("bio1")
    colr = (lambda t: CHEMO[str(T.chemo[t])]) if COLOR == "chemotype" else \
           (lambda t: cmap(norm(T.bio10[t])) if np.isfinite(T.bio10[t]) else (0.6, 0.6, 0.6, 1))
    # tubes
    t_order = list(T.index)
    for t in t_order:
        col = colr(t)
        for j in range(len(S)):
            y0, y1 = span[t, j]
            at.add_patch(Polygon([(X[j], y0), (X[j] + W_NODE, y0), (X[j] + W_NODE, y1), (X[j], y1)], closed=True,
                                 facecolor=col, edgecolor="white", lw=tube_lw))
            if j + 1 < len(S):
                a0, a1 = span[t, j]; b0, b1 = span[t, j + 1]
                xs = np.linspace(X[j] + W_NODE, X[j + 1], 40); u = (xs - xs[0]) / (xs[-1] - xs[0]); sm = 3 * u ** 2 - 2 * u ** 3
                top = a0 + (b0 - a0) * sm; bot = a1 + (b1 - a1) * sm
                at.add_patch(Polygon(np.r_[np.c_[xs, top], np.c_[xs[::-1], bot[::-1]]], closed=True, facecolor=col,
                                     edgecolor="white", lw=tube_lw, alpha=0.9))
    # boxes and labels
    for (j, b), (y0, y1) in box.items():
        lab, kind, ix = branches[j][b]
        n = int(y1 - y0)
        ec = "black" if kind != "nocall" else "0.55"
        at.add_patch(FancyBboxPatch((X[j], y0), W_NODE, y1 - y0, boxstyle="round,pad=0,rounding_size=0.25",
                                    fill=False, ec=ec, lw=0.9 if kind != "nocall" else 0.6, ls="-" if kind != "nocall" else (0, (2, 1.5))))
        k_ = kind_of(lab)
        if k_:                                            # the kind of change, as a glyph at the box's top left corner
            at.scatter([X[j] + 0.16], [y0 + 1.8], marker=KIND[k_][0], s=22, color="0.15", zorder=7, lw=0)
        ev_, pure_ = box_event(ix, R, I) if kind in ("alt", "rare") else (None, False)
        if ev_: outline(at, X[j], y0, y1, W_NODE, ev_, pure_, 0.25, ev_lw, ev_fs)
        txt = f"{lab}\n{n}"
        if n >= min_in:
            at.text(X[j] + W_NODE / 2, (y0 + y1) / 2, txt, ha="center", va="center", fontsize=fs_in, color="black",
                    bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.75), zorder=6)
        elif small_labels:
            at.text(X[j] + W_NODE + 0.05, (y0 + y1) / 2, f"{lab} · {n}", ha="left", va="center", fontsize=fs_out, color="0.25", zorder=6)
    at.set_xlim(X[0] - 0.4, X[-1] + W_NODE + 1.4); at.set_ylim(Hmax + 3, -3); at.axis("off")

    return X, norm, cmap


def draw_headers(ah, P, X, fs=5.8, y=0.62, compact=False):
    """one header per node (position; significant events with their axes, else n.s. / not tested), coloured by event;
    compact: position + "event k" only (the details then go in a key). Returns [(site position, node centre x, event)]"""
    I, S = P["I"], P["S"]
    ah.set_ylim(0, 1); ah.axis("off")
    links = []
    for j, s in enumerate(S):
        d = I[I.site == s]
        p0 = int(d.pos.min()); xm = X[j] + W_NODE / 2
        sig = d[d.event_n.notna()]
        lines = [f"{(sig.pos.min() if len(sig) else p0) / 1e3:,.1f}" if compact else f"{p0 / 1e3:,.2f} kb"]
        if len(sig):
            for r in sig.itertuples():
                lines.append(f"event {int(r.event_n)}" if compact else f"event {int(r.event_n)} ({r.pos / 1e3:,.2f}) on {r.sig_axes}")
            col, fw = EVC[int(sig.event_n.iloc[0])], "bold"
        elif d.tested.any():
            lines.append("n.s." if compact else f"n.s. (best {d.best_axis[d.tested].iloc[0]} {d.best_nlp[d.tested].max():.1f})")
            col, fw = "0.3", "normal"
        else:
            lines.append("not tested"); col, fw = "0.55", "normal"
        ah.text(xm, y, "\n".join(lines), ha="center", va="top", fontsize=fs, color=col, linespacing=1.15)
        links.append((int(sig.pos.min()) if len(sig) else p0, xm, int(sig.event_n.iloc[0]) if len(sig) else None))
    return links


def main(events=False, flow=False, by_axis=False):
    """events=False: one box per allele record; events=True: alleles merged into their SV event (one box per event,
    carrier = carries any member allele), boxes and tubes coloured by the MEAN home bio1 of their founders."""
    events = events or flow
    SUF = "_events" if events else ""
    P = prepare(events)
    S, I, R, T, branches, state, C, NF, dropped, AGG = (P[k] for k in ("S", "I", "R", "T", "branches", "state", "C", "NF", "dropped", "AGG"))
    if flow:
        draw_flow(S, I, R, branches, state, C, NF, dropped, by_axis)
        return
    figw = max(12, 0.62 * len(S) * (W_NODE + GAP_X)); figh = 11.5
    fig = plt.figure(figsize=(figw, figh))
    ag = fig.add_axes([0.06, 0.86, 0.9, 0.09])        # genes
    at = fig.add_axes([0.06, 0.09, 0.9, 0.64])        # tube map
    ah = fig.add_axes([0.06, 0.735, 0.9, 0.1], sharex=at)   # node headers
    G = lib.load_genes(); G = G[(G.chrom == CR.CHROM) & (G.end > CR.LO) & (G.start < CR.HI)].sort_values("start").reset_index(drop=True)
    sym = dict(CR.SYM); sym.update(CR.LEADS)
    G["label"] = [sym.get(g, g) for g in G.gene]
    CR.gene_track(ag, G); ag.set_xlim(CR.LO / 1e3, CR.HI / 1e3); ag.axis("on")
    for s_ in ("left", "right", "top"): ag.spines[s_].set_visible(False)
    ag.set_yticks([]); ag.tick_params(axis="x", labelsize=7); ag.set_xlabel(f"{CR.CHROM} (kb)", fontsize=7, labelpad=1)
    X, norm, cmap = draw_tubes(at, P)
    for p0, xm, ev in draw_headers(ah, P, X):
        fig.add_artist(ConnectionPatch(xyA=(p0 / 1e3, ag.get_ylim()[0]), coordsA=ag.transData, xyB=(xm, 0.66), coordsB=ah.transData,
                                       color=EVC[ev] if ev else "0.6", lw=0.8 if ev else 0.5, ls=(0, (3, 2))))
    if COLOR == "chemotype":
        from matplotlib.patches import Patch
        nch = pd.Series(P["C"].chemotype).value_counts()
        at.legend(handles=[Patch(color=c, label=f"{k} ({int(nch.get(k, 0))})") for k, c in CHEMO.items()], loc="lower right",
                  frameon=False, fontsize=7, title="GS-AOP chemotype, Katz et al. 2021", title_fontsize=7)
    else:
        cax = fig.add_axes([0.965, 0.25, 0.008, 0.3])
        cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax)
        cb.set_label(f"{AGG} home mean temperature of the warmest quarter (bio10, °C)", fontsize=7); cb.ax.tick_params(labelsize=6)
    note = (f"tubes = distinct SV haplotypes of the {NF} founders (width = founders); boxes = "
            + (f"SV events at each site (member alleles merged; events with ≥ {MIN_BRANCH} carriers separately, rarer pooled); "
               f"box label: event net size, founders"
               if events else f"alleles at each SV site (records with >= {MIN_BRANCH} carriers separately; rarer records pooled per significant event and for the rest, labelled by size range)")
            + "; no-calls not imputed" + ("; tubes split by chemotype" if COLOR == "chemotype" else ""))
    if len(dropped):
        note += f"; not drawn, {len(dropped)} untested event(s) with < {MIN_SITE} carriers at " + \
                ", ".join(f"{p / 1e3:,.2f} kb" for p in sorted(set(dropped.pos)))
    fig.text(0.06, 0.02, note, fontsize=6, color="0.35")
    from matplotlib.lines import Line2D                     # how to read it
    key = [Line2D([], [], marker=m, ls="", color="0.15", ms=5, label=t) for m, t in KIND.values()]
    key += [Line2D([], [], marker="s", ls="", mfc="white", mec="black", ms=6, label="box = one allele at an SV site; REF = as in Col-0"),
            Line2D([], [], color="0.6", lw=4, label="tube = founders with the same alleles at every site; width = founders")]
    fig.legend(handles=key, loc="lower left", bbox_to_anchor=(0.06, 0.035), ncol=3, frameon=False, fontsize=7)
    for ext in ("png", "pdf"):
        fig.savefig(f"{CR.FOLDER}/aop_tubemap{SUF}_{COLOR}.{ext}", dpi=200)
    plt.close(fig)
    out = T.copy()
    out.columns = [f"site_{int(I[I.site == S[c]].pos.min())}" if isinstance(c, int) else c for c in out.columns]
    for j, s in enumerate(S):
        c = f"site_{int(I[I.site == s].pos.min())}"
        out[c] = [branches[j][int(b)][0] for b in out[c]]
    out.sort_values("n", ascending=False).to_csv(f"{CR.FOLDER}/aop_tubemap{SUF}_{COLOR}_haplotypes.csv", index=False)
    print(f"wrote {CR.FOLDER}/aop_tubemap{SUF}_{COLOR}.{{png,pdf}} and aop_tubemap{SUF}_{COLOR}_haplotypes.csv")


def draw_flow(S, I, R, branches, state, C, NF, dropped, by_axis=False):
    """alluvial view: per site one box per event (REF / event / rarer / no call), filled with its founders' mean home
    bio1; between consecutive sites one ribbon per (box, box) pair with founders, width = founders, colour = their mean
    home bio1. Each box is tagged with what the event carries / removes and each site with where it lies."""
    import crk_cluster_content as CC
    bio1 = C.bio1.to_numpy()
    G = lib.load_genes(); G = G[(G.chrom == CR.CHROM) & (G.end > CR.LO) & (G.start < CR.HI)].sort_values("start").reset_index(drop=True)
    E = pd.read_csv(f"{CR.FOLDER}/expr_by_sv.csv"); sym = {**CC.symbols(), **dict(zip(E.gene, E.symbol)), **CR.LEADS}
    G["label"] = [sym.get(g, g) for g in G.gene]
    genes_te, te = CC.tair_features()
    W, GX, GY = 2.3, 2.0, 9
    X = np.arange(len(S)) * (W + GX)
    box, rows = {}, []
    for j, s in enumerate(S):
        y = 0.0
        d = I[I.site == s]
        for b, (lab, kind, ix) in enumerate(branches[j]):
            sel = state[:, j] == b
            n = int(sel.sum())
            if n == 0: continue
            tag = ""
            if kind == "alt":
                rec = R.loc[ix].sort_values("carriers").iloc[-1]
                tag = CC.event_content(CR.CHROM, rec, genes_te, te, sym, CR.LO, CR.HI)
            box[j, b] = (y, y + n, np.nanmean(bio1[sel]), tag)
            rows.append(dict(site=int(d.pos.min()), box=lab, kind=kind, founders=n, mean_bio1=round(float(np.nanmean(bio1[sel])), 2), content=tag))
            y += n + GY
    Hmax = max(v[1] for v in box.values())
    norm, cmap = TH.founder_norm("bio1"), TH.climate_cmap("bio1")   # founders: the gardens' bio1 map, founders' range
    # by_axis: each significant site coloured on the axis that found it (the axis all its significant events share, else
    # the strongest); ribbons on the axis of the significant site they enter, else the one they leave; the rest grey
    # a site's colour axis: among its significant axes, the one shared by the most significant events of the cluster
    # (bio11: events 2-5; bio15: event 1), so one haplotype is not drawn on alternating axes
    share = pd.Series([a for x in I[I.event_n.notna()].sig_axes for a in x.split(",")]).value_counts()
    def site_axis(s):
        sig = I[(I.site == s) & I.event_n.notna()]
        if not len(sig): return None
        ax_ = {a for x in sig.sig_axes for a in x.split(",")}
        return sorted(ax_, key=lambda a: (-share.get(a, 0), CR.AXES.index(a)))[0]
    SAX = [site_axis(s) for s in S] if by_axis else [None] * len(S)
    AXC = {a: (TH.climate_cmap(a), TH.founder_norm(a)) for a in set(SAX) - {None}}   # one map per variable, founders' range
    def colour(sel, ax_):
        if not by_axis:
            v = np.nanmean(bio1[sel]); return cmap(norm(v)) if np.isfinite(v) else (0.6, 0.6, 0.6, 1)
        if ax_ is None: return (0.82, 0.82, 0.82, 1)
        v = np.nanmean(C[ax_].to_numpy()[sel]); cm, nm = AXC[ax_]
        return cm(nm(v)) if np.isfinite(v) else (0.6, 0.6, 0.6, 1)
    figw = max(14, 0.6 * len(S) * (W + GX)); figh = 12
    fig = plt.figure(figsize=(figw, figh))
    ag = fig.add_axes([0.05, 0.875, 0.9, 0.085]); ah = fig.add_axes([0.05, 0.75, 0.9, 0.11])
    at = fig.add_axes([0.05, 0.06, 0.9, 0.69], sharex=ah)
    CR.gene_track(ag, G); ag.set_xlim(CR.LO / 1e3, CR.HI / 1e3); ag.axis("on")
    for s_ in ("left", "right", "top"): ag.spines[s_].set_visible(False)
    ag.set_yticks([]); ag.tick_params(axis="x", labelsize=7); ag.set_xlabel(f"{CR.CHROM} (kb)", fontsize=7, labelpad=1)
    # ribbons
    for j in range(len(S) - 1):
        out_off = {k: v[0] for k, v in box.items() if k[0] == j}
        in_off = {k: v[0] for k, v in box.items() if k[0] == j + 1}
        pairs = sorted({(int(a), int(b)) for a, b in zip(state[:, j], state[:, j + 1])})
        for a, b in pairs:                                 # sorted by source, then target: outgoing stacked by target
            sel = (state[:, j] == a) & (state[:, j + 1] == b); n = int(sel.sum())
            y0 = out_off[j, a]; out_off[j, a] += n
            # incoming at the target are stacked by source order
            y1 = in_off[j + 1, b] + sum(int(((state[:, j] == a2) & (state[:, j + 1] == b)).sum()) for a2 in sorted(set(state[:, j])) if a2 < a)
            xs = np.linspace(X[j] + W, X[j + 1], 40); u = (xs - xs[0]) / (xs[-1] - xs[0]); sm = 3 * u ** 2 - 2 * u ** 3
            top = y0 + (y1 - y0) * sm; bot = top + n
            col = colour(sel, SAX[j + 1] or SAX[j])
            at.add_patch(Polygon(np.r_[np.c_[xs, top], np.c_[xs[::-1], bot[::-1]]], closed=True, facecolor=col, alpha=0.8,
                                 edgecolor="white", lw=0.3))
    # boxes
    for (j, b), (y0, y1, mb, tag) in box.items():
        lab, kind, ixb = branches[j][b]; n = int(y1 - y0)
        selb = state[:, j] == b
        ev_, pure_ = box_event(ixb, R, I) if kind in ("alt", "rare") else (None, False)
        if ev_: outline(at, X[j], y0, y1, W, ev_, pure_, 0.3)
        fc = colour(selb, SAX[j]) if by_axis else (cmap(norm(mb)) if np.isfinite(mb) else (0.85, 0.85, 0.85, 1))
        if by_axis and SAX[j]:
            u_ = "°C" if SAX[j] in {f"bio{i}" for i in (1, 5, 6, 8, 9, 10, 11)} else ""
            mb_txt = f"{SAX[j]} {np.nanmean(C[SAX[j]].to_numpy()[selb]):.1f}{(' ' + u_) if u_ else ''}"
        else:
            mb_txt = f"{mb:.1f} °C"
        at.add_patch(FancyBboxPatch((X[j], y0), W, y1 - y0, boxstyle="round,pad=0,rounding_size=0.3", fc=fc,
                                    ec="black" if kind != "nocall" else "0.55", lw=0.9 if kind != "nocall" else 0.6,
                                    ls="-" if kind != "nocall" else (0, (2, 1.5)), zorder=3))
        head = f"{lab}\nn={n} · {mb_txt}"
        if n >= 14:
            at.text(X[j] + W / 2, y0 + 1.5, head, ha="center", va="top", fontsize=5.6, zorder=6,
                    bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.8))
            if tag:
                at.text(X[j] + W / 2, y0 + 8.5, tag.replace("; ", "\n").replace(" | ", "\n"), ha="center", va="top", fontsize=4.6,
                        style="italic", color="0.15", zorder=6, bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.7))
        else:
            at.text(X[j] + W + 0.05, (y0 + y1) / 2, f"{lab} · n={n} · {mb_txt}" + (f"\n{tag}" if tag else ""), ha="left", va="center",
                    fontsize=4.4, color="0.2", zorder=6)
    at.set_xlim(X[0] - 0.4, X[-1] + W + 1.6); at.set_ylim(Hmax + 3, -3); at.axis("off")
    # headers: position, location, GEA
    ah.set_ylim(0, 1); ah.axis("off")
    for j, s in enumerate(S):
        d = I[I.site == s]; p0 = int(d.pos.min()); p1 = int((d.pos + d.ref_len - 1).max()); xm = X[j] + W / 2
        lines = [f"{p0 / 1e3:,.2f} kb", CC.site_location(d, sym)]
        sig = d[d.event_n.notna()]
        if len(sig):
            lines += [f"event {int(r.event_n)}: {r.sig_axes}" for r in sig.itertuples()]; col, fw = EVC[int(sig.event_n.iloc[0])], "bold"
        elif d.tested.any():
            lines.append(f"n.s. (best {d.best_axis[d.tested].iloc[0]} {d.best_nlp[d.tested].max():.1f})"); col, fw = "0.3", "normal"
        else:
            lines.append("not tested"); col, fw = "0.55", "normal"
        ah.text(xm, 0.7, "\n".join(lines), ha="center", va="top", fontsize=5.8, color=col, linespacing=1.15)
        fig.add_artist(ConnectionPatch(xyA=(p0 / 1e3, ag.get_ylim()[0]), coordsA=ag.transData, xyB=(xm, 0.74), coordsB=ah.transData,
                                       color=EV_COL if len(sig) else "0.6", lw=0.8 if len(sig) else 0.5, ls=(0, (3, 2))))
    if by_axis:
        for k, a in enumerate(sorted(AXC)):
            cax = fig.add_axes([0.958, 0.45 - 0.25 * k, 0.008, 0.2]); cm, nm = AXC[a]
            cb = fig.colorbar(plt.cm.ScalarMappable(norm=nm, cmap=cm), cax=cax)
            cb.set_label(f"mean home {a} ({CR_AXLAB.get(a, a)})", fontsize=6.5); cb.ax.tick_params(labelsize=6)
    else:
        cax = fig.add_axes([0.958, 0.25, 0.008, 0.3])
        cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax)
        cb.set_label("mean home bio1 of the founders (°C): boxes and ribbons", fontsize=7); cb.ax.tick_params(labelsize=6)
    note = ("Colour: each significant site on the axis that found it (bio15 for event 1; bio11, shared by events 2-5); ribbons on the "
            "axis of the significant site they enter, else the one they leave; non-significant sites grey. " if by_axis else "")
    note += (f"{NF} founders. Box = founders with that SV event at the site (member alleles merged; events with >= {MIN_BRANCH} "
            f"carriers separately); ribbon = founders moving from one box to the next, so paths that differ upstream merge where "
            f"they agree. Box text: event net size, founders, mean home bio1; italic: what the commonest allele carries "
            f"(blastn vs TAIR10, >= 80% id, >= {CC.MIN_BP} bp; 'local' = copy inside this region) / removes (TAIR10 overlap). "
            f"No-calls not imputed.")
    if len(dropped):
        note += f" Not drawn: {len(dropped)} untested event(s) with < {MIN_SITE} carriers."
    fig.text(0.05, 0.02, note, fontsize=6, color="0.35", wrap=True)
    for ext in ("png", "pdf"):
        fig.savefig(f"{CR.FOLDER}/sv_flow{'_by_axis' if by_axis else ''}.{ext}", dpi=200)
    plt.close(fig)
    pd.DataFrame(rows).to_csv(f"{CR.FOLDER}/sv_flow_events.csv", index=False)
    print(f"wrote {CR.FOLDER}/sv_flow{'_by_axis' if by_axis else ''}.{{png,pdf}} and sv_flow_events.csv")


if __name__ == "__main__":
    a = sys.argv[1:]
    main(events="--events" in a, flow="--flow" in a or "--by-axis" in a, by_axis="--by-axis" in a)
