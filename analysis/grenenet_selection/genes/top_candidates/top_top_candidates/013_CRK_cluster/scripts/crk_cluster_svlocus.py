#!/usr/bin/env python
"""The CRK cluster locus, SVs only (no SNPs, no short indels): the SV counterpart of locus_sigsv.png.

  A  genes in the region (TAIR10); the three candidate genes highlighted
  B  every SV event of the region (Truvari events, member alleles merged) at its best -log10 p over the 22 axes (SV-only
     LFMM run, raw p), coloured by kind (insertion / deletion / replacement); events Bonferroni-significant on any axis
     numbered (as everywhere in this folder) with the axes that call them; events not tested (MAF < 5% or founder call
     rate < 50%) as ticks on the x axis
  C  founders x SV events: each event a column at its position (events sharing a site side by side), carrier coloured by
     kind, called without it light grey, no call white; founders sorted by home bio11 (coldest at the top); left bars:
     home bio11 and bio15 (the axes that found the significant events) and bio1
  D  what each insertion / replacement carries (>= MIN_CAR carriers): the inserted sequence of its commonest allele to
     scale, segments coloured by what they match in TAIR10 (blastn, >= 80% identity: CRK genes, other genes, TE genes /
     TEs by family; grey = no match), deleted / replaced Col-0 span written beside it
Two diagrams, one per haplotype and the axis that found it (user, 2026-10-13): CRK10 (event 1, window 12,133-12,147 kb, p and
founder order on bio15) and CRK14 + CRK15 (events 2-5, window 12,147-12,166.5 kb, on bio11); "all" = the whole cluster at
each event's best axis, founders by bio11.
Usage: PY scripts/crk_cluster_svlocus.py [CRK10 CRK14_CRK15 all] -> 013_CRK_cluster/sv_locus_{CRK10,CRK14_CRK15}.{png,pdf},
       sv_locus.{png,pdf} (all), each with a _cargo.csv
env: kmate (+ novelseq blastn). Compute node, ~3 min.
"""
import os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcol
from matplotlib.patches import Rectangle, ConnectionPatch

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path: sys.path.insert(0, HERE)
import crk_cluster_region as CR                                   # noqa: E402
import crk_cluster_tubemap as TM                                  # noqa: E402
import crk_cluster_content as CC                                  # noqa: E402
import lib                                                        # noqa: E402
import plot_theme as TH                                           # noqa: E402

KIND_COL = {"insertion": "#2CA02C", "deletion": "#1F77B4", "replacement": "#9467BD"}
CARGO_COL = {"crk": "#B2182B", "gene": "#E08214", "te": "#4D4D4D", "te_gene": "#7F7F7F"}
COLW, MIN_CAR = 0.22, 5                                           # column width (kb); cargo panel threshold


def kind(r):
    if r.ref_len <= 2: return "insertion"
    if r.alt_len <= 2: return "deletion"
    return "replacement"


# one diagram per haplotype / climate axis: CRK10 (event 1, found on bio15) and CRK14 + CRK15 (events 2-5, all on bio11);
# "all" = the whole cluster at each event's best axis (the first version)
VIEWS = {"CRK10": dict(lo=12_133_000, hi=12_147_000, axis="bio15"),
         "CRK14_CRK15": dict(lo=12_147_000, hi=12_166_500, axis="bio11"),
         "all": dict(lo=CR.LO, hi=CR.HI, axis=None)}


def main(view):
    V = VIEWS[view]; AX = V["axis"]; LO, HI = V["lo"], V["hi"]
    I = TM.sites()
    fid, car, cal, R = CR.record_matrix(I.unit.tolist())
    R = CR.describe(R)
    C = CR.founder_climate(fid)
    I["kind"] = [kind(r) for r in I.itertuples()]
    I["cols"] = [list(R.index[R.unit == u]) for u in I.unit]
    I["ncar"] = [int(car[:, c].any(1).sum()) for c in I.cols]
    I = I[(I.pos >= LO) & (I.pos <= HI)].copy()
    if AX:                                                       # p on the view's own axis (SV-only LFMM run)
        d = pd.read_csv(f"{CR.TILE}/lfmm_sv_gen9_{AX}.csv", usecols=["unit", "pval"]).groupby("unit").pval.min()
        I["y"] = -np.log10(I.unit.map(d).clip(lower=1e-300))
    else:
        I["y"] = I.best_nlp
    # column x per event: its position; events of one site side by side (most carriers first)
    I = I.sort_values(["site", "ncar"], ascending=[True, False]).reset_index(drop=True)
    I["x"] = I.pos / 1e3 + I.groupby("site").cumcount() * COLW
    G = lib.load_genes(); G = G[(G.chrom == CR.CHROM) & (G.end > LO) & (G.start < HI)].sort_values("start").reset_index(drop=True)
    E = pd.read_csv(f"{CR.FOLDER}/expr_by_sv.csv"); sym = {**CC.symbols(), **dict(zip(E.gene, E.symbol)), **CR.LEADS}
    G["label"] = [sym.get(g, g) for g in G.gene]
    SORT = AX or "bio11"
    order = np.argsort(C[SORT].to_numpy(), kind="stable")           # lowest home value of the view's axis at the top
    NF = len(fid)

    # cargo of insertions / replacements
    genes_te, te = CC.tair_features()
    cg = I[(I.alt_len > 50) & (I.ncar >= MIN_CAR)].sort_values("pos")
    cargo = []
    for r in cg.itertuples():
        rec = R.loc[r.cols].sort_values("carriers").iloc[-1]
        seg = CC.blast_segments(str(rec.alt)[1:], genes_te, te, sym)
        removes = CC.summarise(CC.overlap_content(CR.CHROM, int(r.pos) + 1, int(r.pos + r.ref_len - 1), genes_te, te, sym), 0, "replaces") \
            if r.ref_len > 2 else ""
        cargo.append((r, int(rec.alt_len) - 1, seg, removes))

    fig = plt.figure(figsize=(14, 16.5))
    hc = 0.32 * len(cargo) + 0.6
    gs = fig.add_gridspec(4, 1, height_ratios=[0.55, 2.0, 7.0, hc], hspace=0.2)
    xl = (LO / 1e3 - 0.2, HI / 1e3 + 0.4)
    a = fig.add_subplot(gs[0]); CR.gene_track(a, G); a.set_xlim(*xl); TH.panel(a, "A", "genes", y=1.25)

    b = fig.add_subplot(gs[1], sharex=a)
    t = I[I.tested]
    for k, col in KIND_COL.items():
        d = t[(t.kind == k) & t.event_n.isna()]
        b.scatter(d.x, d.y, s=26, marker="D", color=col, alpha=0.8, lw=0, label=k, zorder=2)
    sig = I[I.event_n.notna()]
    b.scatter(sig.x, sig.y, s=120, marker="D", c=[KIND_COL[k] for k in sig.kind], edgecolor=CR.EV_COL, lw=2.2, zorder=4,
              label="significant (Bonferroni)")
    for k_, r in enumerate(sig.sort_values("x").itertuples()):          # alternate heights: events 3 and 4 are 190 bp apart
        b.annotate(f"{int(r.event_n)}: {r.sig_axes}", (r.x, r.y), xytext=(0, 9 + 13 * (k_ % 2)), textcoords="offset points",
                   ha="center", fontsize=7.5, color=CR.EV_COL)
    nt = I[~I.tested]
    b.scatter(nt.x, np.full(len(nt), 0.25), s=30, marker="|", color="0.55", label="not tested", zorder=2)
    b.axhline(CR.BON.sv.iloc[0], color=TH.MUTED, lw=0.8, ls="--"); b.text(xl[1], CR.BON.sv.iloc[0], " SV Bonferroni", fontsize=7,
                                                                        color=TH.MUTED, va="center")
    for g in G.itertuples():
        if g.gene in CR.LEADS: b.axvspan(g.start / 1e3, g.end / 1e3, color=TH.ACCENT, alpha=0.06, lw=0)
    b.set_ylim(0, max(8.0, I.y.max() * 1.25))
    b.set_ylabel(f"−log10 p on {AX}\n(SV LFMM)" if AX else "best −log10 p\n(22 axes, SV LFMM)")
    b.legend(loc="center left", bbox_to_anchor=(1.005, 0.5), fontsize=7, frameon=False, ncol=1); TH.grid_only(b, "y")
    plt.setp(b.get_xticklabels(), visible=False)
    TH.panel(b, "B", f"every SV event of the window, p on {AX} (the axis that found {'event 1' if AX == 'bio15' else 'events 2-5'})"
             if AX else "every SV event of the region, at its best axis", y=1.02)

    c = fig.add_subplot(gs[2], sharex=a)
    for r in I.itertuples():
        img = np.ones((NF, 1, 3))
        anyc = car[:, r.cols].any(1); anyl = cal[:, r.cols].any(1)
        img[anyl & ~anyc, 0] = mcol.to_rgb("#E6E6E6")
        img[anyc, 0] = mcol.to_rgb(KIND_COL[r.kind])
        c.imshow(img[order], extent=[r.x - COLW * 0.45, r.x + COLW * 0.45, NF, 0], aspect="auto", interpolation="nearest", zorder=2)
        if pd.notna(r.event_n):
            c.add_patch(Rectangle((r.x - COLW * 0.55, 0), COLW * 1.1, NF, fill=False, ec=CR.EV_COL, lw=1.2, zorder=3))
    c.set_ylim(NF, 0); c.set_yticks([]); c.set_ylabel(f"founders (n={NF}), lowest home {SORT} at the top")
    c.set_xlabel(f"{CR.CHROM} position (kb)")
    for i, ax_ in enumerate([SORT] + [a for a in ("bio11", "bio15", "bio1") if a != SORT]):
        ia = c.inset_axes([-0.075 + 0.024 * i, 0, 0.02, 1])
        ia.imshow(C[ax_].to_numpy()[order][:, None], aspect="auto", cmap=TH.climate_cmap(ax_), norm=TH.founder_norm(ax_), interpolation="nearest")   # one map per variable, founders' range
        ia.set_xticks([0]); ia.set_xticklabels([ax_], rotation=90, fontsize=6.5); ia.set_yticks([])
    for g in G.itertuples():
        if g.gene in CR.LEADS: c.axvspan(g.start / 1e3, g.end / 1e3, color=TH.ACCENT, alpha=0.05, lw=0, zorder=1)
    TH.panel(c, "C", "carriers by founder: green insertion, blue deletion, purple replacement; grey called without it; "
                     "white no call; orange frame = significant", y=1.01)

    d = fig.add_subplot(gs[3])
    Lmax = max(L for _, L, _, _ in cargo) / 1e3
    for i, (r, L, seg, removes) in enumerate(cargo):
        y = i
        d.add_patch(Rectangle((0, y - 0.32), L / 1e3, 0.64, fc="#EFEFEF", ec="0.4", lw=0.6))
        for sg in seg.sort_values("kind", ascending=False).itertuples():
            k = "crk" if (sg.kind == "gene" and str(sg.label).startswith("CRK")) else sg.kind
            d.add_patch(Rectangle((sg.qs / 1e3, y - 0.32), (sg.qe - sg.qs) / 1e3, 0.64, fc=CARGO_COL[k], ec="none", alpha=0.85))
        labs = []
        if len(seg):
            S_ = seg.assign(bp=seg.qe - seg.qs).groupby("label").agg(bp=("bp", "sum"), pid=("pid", "max"), kind=("kind", "first"))
            S_ = S_.sort_values("bp", ascending=False)
            labs = [f"{lab} {v.pid:.0f}%" for lab, v in S_.head(3).iterrows()]
        ev = f"event {int(r.event_n)} · " if pd.notna(r.event_n) else ""
        d.text(-0.08, y, f"{ev}{r.pos / 1e3:,.2f} kb · {r.kind} {int(r.alt_len - r.ref_len):+,} bp · n={r.ncar}", ha="right", va="center",
               fontsize=6.8, color=CR.EV_COL if ev else "0.2")
        d.text(L / 1e3 + 0.08, y, ("; ".join(labs) if labs else "no TAIR10 gene / TE match") + (f"   [{removes}]" if removes else ""),
               ha="left", va="center", fontsize=6.3, color="0.25")
    d.set_xlim(0, Lmax * 1.75); d.set_ylim(len(cargo) - 0.4, -0.6); d.set_yticks([])
    d.set_xlabel("position in the inserted sequence of the commonest allele (kb)")
    for s_ in ("left", "right", "top"): d.spines[s_].set_visible(False)
    hands = [Rectangle((0, 0), 1, 1, fc=v) for v in CARGO_COL.values()] + [Rectangle((0, 0), 1, 1, fc="#EFEFEF", ec="0.4")]
    d.legend(hands, ["CRK gene", "other gene", "TE", "TE gene", "no match"], loc="lower right", fontsize=6.5, frameon=False, ncol=5)
    TH.panel(d, "D", "what the insertions / replacements carry (blastn vs TAIR10, ≥ 80% identity)", y=1.0 + 0.25 / hc)
    for ext in ("png", "pdf"):
        lib.save_unlinked(fig, f"{CR.FOLDER}/sv_locus{'' if view == 'all' else '_' + view}.{ext}", dpi=200, bbox_inches="tight")
    plt.close(fig)
    rows = []
    for r, L, seg, removes in cargo:
        for sg in seg.itertuples():
            rows.append(dict(site_pos=int(r.pos), event=r.event_n, unit=int(r.unit), ins_len=L, qs=sg.qs, qe=sg.qe, kind=sg.kind,
                             label=sg.label, pid=sg.pid, replaces=removes))
    pd.DataFrame(rows).to_csv(f"{CR.FOLDER}/sv_locus{'' if view == 'all' else '_' + view}_cargo.csv", index=False)
    print(f"{len(I)} SV events ({I.tested.sum()} tested, {I.event_n.notna().sum()} significant); {len(cargo)} insertions / replacements "
          f"with >= {MIN_CAR} carriers drawn in D")
    print(f"[{view}] wrote sv_locus{'' if view == 'all' else '_' + view}.{{png,pdf}} and its _cargo.csv")


if __name__ == "__main__":
    for v in (sys.argv[1:] or ["CRK10", "CRK14_CRK15", "all"]):
        main(v)
