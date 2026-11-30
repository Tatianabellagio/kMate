#!/usr/bin/env python
"""CRK cluster evidence sheet (CRK10, CRK14, CRK15 on one page), draft 1 (2026-10-13). Significant SV events only.

Layout (user, 2026-10-13):
  top     two columns, one per haploblock (2026-10-13; three per-gene columns before, .bak_three_columns): CRK10 (event 1,
          bio15) and CRK14 + CRK15 (events 2-5 in full LD, r2 >= 0.98, shown by event 5, bio11; C has both genes' expression
          against event 5's carriers). Earlier text, per gene: each on the axis that found its SV (CRK10: event 1, bio15; CRK14: lead event 4,
          bio11 -- the axis events 2-5 share; CRK15: event 5, bio11):
            A  frequency change of every pool against its garden's value on that axis (as the per-gene sheets)
            B  garden trajectories, low vs high third of gardens
            C  1001T rosette expression of the gene, carriers vs non-carriers of its lead event
  middle  D  the whole cluster as one locus stack (as panel D of the per-gene sheets): genes; GEA in two tracks, bio15
             (SNPs coloured by r2 with event 1) and bio11 (SNPs coloured by r2 with event 4, the haplotype of events
             2-5), each with its significant SV events as diamonds; the five events drawn against Col-0 with what they
             carry; motif turnover of the three lead events; the two haploblocks (GEA LD-block partition) shaded and named
             with start / end, and an LD triangle (binned r2, all variants MAF >= 5%) with the blocks outlined; ATAC per tissue; DAP-seq TFs binding over each event's
             footprint by abiotic-stress GO term
  bottom  E  the founders' SV haplotypes as a tube map (crk_cluster_tubemap, every allele record of every SV site), linked to
             D's kb axis; significant events' boxes outlined in their colour
          F  what the significant insertions / replacements carry (events 1, 4, 5), drawn as the per-gene sheets: Col-0 above,
             carriers below, the inserted / replacing sequence in a box with its TE fragments (RepeatMasker) and gene copies
Colour = event throughout (1 teal, 2 indigo, 3 pink, 4 green, 5 orange); C names the event whose carriers are compared.
GEA: production tile_cr50 LFMM, raw p, each class from its own run (SV-only for the events). Reuses this cluster's fork
of the evidence-sheet code (crk_cluster_evidence.py) for A-C, ATAC and DAP-seq peaks.
Usage: PY scripts/crk_cluster_sheet.py -> 013_CRK_cluster/cluster_evidence_1.{pdf,png} (A-C) and cluster_evidence_2.{pdf,png}
       (D-F) -- split in two 2026-10-13 (one page before: .bak_one_figure)
env: kmate (+ novelseq blastn). Compute node, ~5 min.
"""
import os, sys, json
import numpy as np, pandas as pd, pysam
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcol
from matplotlib.patches import Rectangle, Polygon

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path: sys.path.insert(0, HERE)
import crk_cluster_evidence as CE                                 # noqa: E402  (this cluster's fork; sets up paths)
import crk_cluster_region as CR                                   # noqa: E402
import crk_cluster_tubemap as TM                                  # noqa: E402
import crk_cluster_content as CC                                  # noqa: E402

PS, TH, lib = CE.PS, CE.TH, CE.lib
FOLDER = os.path.dirname(HERE)
CH = "Chr4"
GENES = [("CRK10", "bio15", 1), ("CRK14", "bio11", 4), ("CRK15", "bio11", 5)]   # gene, axis, lead event
WIN = (12_136_300, 12_164_600)                                   # CRK10 .. CRK16, room right of event 5 for TF names
KIND_COL = {"insertion": "#2CA02C", "deletion": "#1F77B4", "replacement": "#9467BD"}
EVC = {1: "#1B9E77", 2: "#7570B3", 3: "#E7298A", 4: "#66A61E", 5: "#D95F02"}       # one colour per significant event, everywhere
LW, TN = CE.LW, CE.TN


def kind(rl, al):
    return "insertion" if rl <= 2 else ("deletion" if al <= 2 else "replacement")


def ld_snps(car, ref, lo, hi):
    """r2 of every biallelic panel SNP in [lo, hi] with a carrier split (founders called at both)."""
    vf = pysam.VariantFile(lib.panel_vcf(CH))
    smp = list(vf.header.samples); fid = np.array([int(x) for x in smp])
    y = np.array([1.0 if f in car else (0.0 if f in ref else np.nan) for f in fid])
    rows = []
    for r in vf.fetch(CH, lo, hi):
        if len(r.ref) != 1 or not r.alts: continue
        gt = np.array([(r.samples[x]["GT"] or (None,))[0] for x in smp], dtype=object)
        called = np.array([g is not None for g in gt])
        for ai, alt in enumerate(r.alts, 1):
            if len(alt) != 1: continue
            g = np.where(called, (gt == ai).astype(float), np.nan)
            ok = np.isfinite(g) & np.isfinite(y)
            if ok.sum() < 20 or g[ok].std() == 0 or y[ok].std() == 0: continue
            rows.append(dict(pos=r.pos, r2=np.corrcoef(g[ok], y[ok])[0, 1] ** 2))
    return pd.DataFrame(rows).sort_values("r2").drop_duplicates("pos", keep="last")


def sv_p(axis, units):
    d = pd.read_csv(f"{CR.TILE}/lfmm_sv_gen9_{axis}.csv", usecols=["unit", "pval"]).groupby("unit").pval.min()
    return -np.log10(pd.Series(units).map(d).clip(lower=1e-300)).to_numpy()


def short_tag(tag):
    """'carries: A 1.2 kb 90%; B | removes: C' -> 'A-like; B / removes C' (first two items each)"""
    out = []
    for part in tag.split(" | "):
        verb, _, rest = part.partition(": ")
        if rest.startswith("no TAIR10"): continue
        items = [i for i in rest.split("; ") if not i.startswith("TE gene")]          # a TE family says more than a TE-gene id
        items = [i.split(" ")[0] + ("-like" if i.split(" ")[0].startswith("CRK") and verb == "carries" else "") for i in items][:2]
        if not items: continue
        out.append(("" if verb == "carries" else verb + " ") + ", ".join(items))
    return "; ".join(out)


def haploblocks(lo, hi, units):
    """the GEA's LD-block partition (tile_cr50 `block`) in [lo, hi]: start / end of every block over all tested variants,
    and the block of each given unit"""
    rows = []
    for cls in ("snp", "smallindel", "sv"):
        d = pd.read_csv(f"{CR.TILE}/lfmm_{cls}_gen9_bio11.csv", usecols=lambda c: c in ("chrom", "pos", "block", "unit"))
        rows.append(d[(d.chrom == CH) & d.pos.between(lo, hi)])
    D = pd.concat(rows)
    B = D.groupby("block").agg(start=("pos", "min"), end=("pos", "max"), n=("pos", "size")).sort_values("start")
    return B, D[D.unit.isin(units)].set_index("unit").block


def ld_triangle(lo, hi, maf=0.05, nbin=230):
    """binned r2 among every panel record (each ALT allele; SNPs, short indels, SVs) in [lo, hi] with MAF >= maf:
    missing genotypes mean-imputed per variant (so r2 is slightly low for poorly called ones); mean r2 per (bin, bin)."""
    vf = pysam.VariantFile(lib.panel_vcf(CH))
    smp = list(vf.header.samples)
    pos, G = [], []
    for r in vf.fetch(CH, lo, hi):
        gt = np.array([(r.samples[x]["GT"] or (None,))[0] for x in smp], dtype=object)
        called = np.array([g is not None for g in gt])
        for ai, _ in enumerate(r.alts or (), 1):
            g = np.where(called, (gt == ai).astype(float), np.nan)
            f = np.nanmean(g) if called.sum() >= 50 else np.nan
            if not np.isfinite(f) or f < maf or f > 1 - maf: continue
            pos.append(r.pos); G.append(np.where(np.isnan(g), f, g))
    pos = np.array(pos); G = np.array(G)
    R2 = np.corrcoef(G) ** 2
    e = np.linspace(lo, hi, nbin + 1)
    bi = np.clip(np.searchsorted(e, pos, side="right") - 1, 0, nbin - 1)
    S = np.zeros((nbin, nbin)); Cn = np.zeros((nbin, nbin))
    np.add.at(S, (bi[:, None], bi[None, :]), R2); np.add.at(Cn, (bi[:, None], bi[None, :]), 1)
    M = np.where(Cn > 0, S / np.maximum(Cn, 1), np.nan)
    M[np.tril_indices(nbin, -1)] = np.nan
    return e, M, len(pos)


def pan_carry(a, c, car, ref, ev, seq, seg):
    """one event as the per-gene sheets draw it: Col-0 line above, carriers below. Insertion: the inverted triangle from the
    insertion point to a box holding the inserted sequence; replacement: the Col-0 segment and the carriers' segment over
    the same span. In the box, to scale: TE fragments (production RepeatMasker / GraffiTE classification of the record)
    and gene copies (blastn vs TAIR10 >= 80%; CRK genes red). The label names the TE families and the gene copies."""
    from matplotlib.patches import Polygon, Rectangle
    pos, rl, al = int(c["pos"]), int(c["ref_len"]), int(c["alt_len"])
    kind = "ins" if rl <= 2 else "rep"
    span = max(rl, 400) * 2.2
    lo, hi = pos - span, pos + max(rl, 1) + span
    rec = CE.te_record(c)
    TEH = CE.te_hits([rec["id"]]) if rec is not None else pd.DataFrame(columns=["begin", "end", "family", "cls", "div"])
    L_te = int(rec["seq_len"]) if rec is not None else len(seq)
    fams = []
    if len(TEH):
        fm = TEH.assign(bp=TEH.end - TEH.begin + 1).groupby(["family", "cls"]).bp.sum().sort_values(ascending=False)
        fams = [f for (f, c_) in fm.index if str(c_).split("/")[0] not in ("Simple_repeat", "Low_complexity", "Satellite")][:2]
        if not fams: fams = ["simple repeat"]
    gs = seg[seg.kind == "gene"] if len(seg) else seg
    gl = (gs.assign(bp=gs.qe - gs.qs).groupby("label").bp.sum().sort_values(ascending=False).index[:2].tolist() if len(gs) else [])
    crk = [g for g in gl if g.startswith("CRK")]; oth = [g + " copy" for g in gl if not g.startswith("CRK")]
    what = "\n".join(x for x in (", ".join((["/".join(crk) + "-like"] if crk else []) + oth), ", ".join(fams)) if x)
    yr, yc = 0.75, -0.75
    a.plot([lo / 1e3, hi / 1e3], [yr, yr], color="0.35", lw=LW)
    def fill_box(x0, w, y, L_seq):
        for h in TEH.itertuples():
            a.add_patch(Rectangle((x0 + w * (h.begin - 1) / L_te, y - 0.18), w * (h.end - h.begin + 1) / L_te, 0.36,
                                  facecolor=CE.te_color(h.cls), edgecolor="none"))
        for g in gs.itertuples():
            a.add_patch(Rectangle((x0 + w * g.qs / L_seq, y - 0.18), w * (g.qe - g.qs) / L_seq, 0.36,
                                  facecolor="#B2182B" if str(g.label).startswith("CRK") else "#E08214", edgecolor="none"))
    if kind == "ins":
        a.plot([lo / 1e3, hi / 1e3], [yc, yc], color="0.35", lw=LW)
        wv = (hi - lo) * 0.12
        a.add_patch(Polygon([(pos / 1e3, yr), ((pos - wv) / 1e3, yc + 0.18), ((pos + wv) / 1e3, yc + 0.18)], closed=True,
                            facecolor=EVC[ev], alpha=0.2, edgecolor="none"))
        a.add_patch(Rectangle(((pos - wv) / 1e3, yc - 0.18), 2 * wv / 1e3, 0.36, facecolor="white", edgecolor=EVC[ev], lw=TN * 2))
        fill_box((pos - wv) / 1e3, 2 * wv / 1e3, yc, len(seq))
        a.text(hi / 1e3 + (hi - lo) / 1e3 * 0.05, yc, f"+{al - rl:,} bp" + (f"\n{what}" if what else "\nno TE / gene match"),
               ha="left", va="center", color=EVC[ev], fontsize=PS.SIZE - 1, linespacing=1.1)
    else:
        f0, f1 = pos + 1, pos + rl - 1; x0, w = f0 / 1e3, (f1 - f0 + 1) / 1e3
        a.plot([lo / 1e3, f0 / 1e3], [yc, yc], color="0.35", lw=LW); a.plot([f1 / 1e3, hi / 1e3], [yc, yc], color="0.35", lw=LW)
        a.add_patch(Rectangle((x0, yr - 0.18), w, 0.36, facecolor="white", edgecolor="0.3", lw=TN * 2))
        a.add_patch(Polygon([(x0, yr - 0.18), (x0 + w, yr - 0.18), (x0 + w, yc + 0.18), (x0, yc + 0.18)], closed=True,
                            facecolor=EVC[ev], alpha=0.15, edgecolor="none"))
        a.add_patch(Rectangle((x0, yc - 0.18), w, 0.36, facecolor="white", edgecolor=EVC[ev], lw=TN * 2))
        fill_box(x0, w, yc, len(seq))
        a.text(hi / 1e3 + (hi - lo) / 1e3 * 0.05, yr, f"{rl - 1:,} bp of Col-0", ha="left", va="center", color="0.3", fontsize=PS.SIZE - 1)
        a.text(hi / 1e3 + (hi - lo) / 1e3 * 0.05, yc, f"{al - 1:,} bp" + (f"\n{what}" if what else ""), ha="left", va="center",
               color=EVC[ev], fontsize=PS.SIZE - 1, linespacing=1.1)
    a.set_xlim(lo / 1e3, hi / 1e3 + (hi - lo) / 1e3 * 1.25); a.set_ylim(-1.2, 1.2)   # right part: the tags
    a.set_yticks([yr, yc]); a.set_yticklabels([CE.top_label(c, ref), f"carriers ({len(car)})"]); a.set_xticks([]); a.grid(False)
    for s_ in a.spines.values(): s_.set_visible(False)


def pan_expr_pair(a, cs, car, ref, ev):
    """1001T expression of several genes side by side, each non-carriers vs carriers of the SAME event (one haploblock's
    representative): per gene a pair of boxes, its fold change and p (Mann-Whitney) / lineage-control p above it."""
    CTL = CE.CT.control_matrix(); rng = np.random.default_rng(0)
    ticks, labs = [], []
    ymax = 0
    for k, c in enumerate(cs):
        o = 2.6 * k
        v = CE.CT.detected(CE.cpm_rows([c["gene"]])[c["gene"]])
        cc = [x for x in v.index if x in car and np.isfinite(v[x])]; rr = [x for x in v.index if x in ref and np.isfinite(v[x])]
        yc, yr = np.log2(v.reindex(cc).values + 1), np.log2(v.reindex(rr).values + 1)
        for xo, y_, col in ((o, yr, "0.6"), (o + 1, yc, EVC[ev])):
            a.boxplot([y_], positions=[xo], widths=0.5, showfliers=False, medianprops=dict(color="0.15", lw=LW),
                      boxprops=dict(color="0.5", lw=TN), whiskerprops=dict(color="0.5", lw=TN), capprops=dict(color="0.5", lw=TN))
            a.scatter(xo + rng.uniform(-0.15, 0.15, len(y_)), y_, s=5, color=col, lw=0, alpha=0.75, zorder=3)
        ymax = max(ymax, np.nanmax(np.r_[yc, yr]))
        p = CE.CT.mw(v.reindex(cc).values, v.reindex(rr).values)
        pc = np.array([CE.CT.mw(CTL[g].reindex(cc).values, CTL[g].reindex(rr).values) for g in CTL.columns]); pc = pc[np.isfinite(pc)]
        fold = 2 ** (np.nanmedian(yc) - np.nanmedian(yr))
        a.text(o + 0.5, 1.02, f"{c['sym']}\n×{fold:.2f}, p = {CE.p_fmt(p)}\nlineage p = {CE.p_fmt((np.sum(pc <= p) + 1) / (len(pc) + 1))}",
               transform=a.get_xaxis_transform(), ha="center", va="bottom", color="0.25", fontsize=PS.SIZE - 1)
        ticks += [o, o + 1]; labs += [f"non-carriers\n{len(rr)}", f"carriers\n{len(cc)}"]
    a.set_xticks(ticks); a.set_xticklabels(labs)
    for tl in a.get_xticklabels()[1::2]: tl.set_color(EVC[ev])
    a.set_xlim(-0.6, 2.6 * (len(cs) - 1) + 1.6); a.set_ylabel("expression\nlog2(CPM + 1)"); a.grid(axis="x", visible=False)
    a.text(0.5, -0.36, f"carriers of event {ev} (representative of events 2–5, r² of 0.98 or more)", transform=a.transAxes, ha="center",
           va="top", color=EVC[ev], fontsize=PS.SIZE - 1)


def pan_expr_ev(a, c, car, ref, ev, note=""):
    """1001T expression of the gene, non-carriers vs carriers of ONE event (the fork's pan_expr, carriers in the event's
    colour and named on the axis)."""
    v = CE.cpm_rows([c["gene"]])[c["gene"]]
    zero = [int(((v == 0) & v.index.isin(s_)).sum()) for s_ in (ref, car)]
    v = CE.CT.detected(v)
    cc = [x for x in v.index if x in car and np.isfinite(v[x])]; rr = [x for x in v.index if x in ref and np.isfinite(v[x])]
    yc, yr = np.log2(v.reindex(cc).values + 1), np.log2(v.reindex(rr).values + 1)
    CE.strip(a, [yr, yc], ["0.6", EVC[ev]], f"{c['sym']} expression\nlog2(CPM + 1)")
    z = lambda n: f" ({n} at 0)" if n else ""
    a.set_xticks([0, 1]); a.set_xticklabels([f"non-carriers\n{len(rr)}{z(zero[0])}", f"carriers of\nevent {ev}: {len(cc)}{z(zero[1])}"])
    a.get_xticklabels()[1].set_color(EVC[ev])
    p = CE.CT.mw(v.reindex(cc).values, v.reindex(rr).values)
    CTL = CE.CT.control_matrix()
    pc = np.array([CE.CT.mw(CTL[g].reindex(cc).values, CTL[g].reindex(rr).values) for g in CTL.columns]); pc = pc[np.isfinite(pc)]
    fold = 2 ** (np.nanmedian(yc) - np.nanmedian(yr))
    CE.corner(a, f"carriers ×{fold:.2f}, p = {CE.p_fmt(p)}\nlineage p = {CE.p_fmt((np.sum(pc <= p) + 1) / (len(pc) + 1))}" + (f"\n{note}" if note else ""), "ur")
    a.set_xlim(-0.6, 1.6)


def main():
    I = TM.sites()
    sig = I[I.event_n.notna()].sort_values("event_n").copy()
    sig["event_n"] = sig.event_n.astype(int)
    fid, car_m, cal_m, R = CR.record_matrix(sig.unit.tolist())
    R = CR.describe(R)
    C = CR.founder_climate(fid)
    sig["cols"] = [list(R.index[R.unit == u]) for u in sig.unit]
    sig["kind"] = [kind(r.ref_len, r.alt_len) for r in sig.itertuples()]
    car_ev = {r.event_n: car_m[:, r.cols].any(1) for r in sig.itertuples()}
    cal_ev = {r.event_n: cal_m[:, r.cols].any(1) for r in sig.itertuples()}
    genes_te, te = CC.tair_features()
    Esym = pd.read_csv(f"{FOLDER}/expr_by_sv.csv"); sym = {**CC.symbols(), **dict(zip(Esym.gene, Esym.symbol)), **CR.LEADS}
    sig["tag"] = [short_tag(CC.event_content(CH, R.loc[r.cols].sort_values("carriers").iloc[-1], genes_te, te, sym, *WIN))
                  for r in sig.itertuples()]
    cands = {}
    for g, ax, ev in GENES:
        c = json.load(open(f"{FOLDER}/{g}/candidate.json")); c["sym"] = g
        car, ref = CE.carriers(c)
        cands[g] = (c, ax, ev, car, ref)
    print("events:", "; ".join(f"{r.event_n} {r.kind} {r.alt_len - r.ref_len:+d} [{r.tag}]" for r in sig.itertuples()), flush=True)

    W = PS.FULL_W; H = 5.75                            # figure 1 (A-C); figure 2 (D-F) is sized from its content
    with PS.style():
        fig = plt.figure(figsize=(W, H))
        def ax_in(x, y, w, h): return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])
        X0, XR = 1.0, 0.45
        Wu = W - X0 - XR
        # ---------------- top: one column per haploblock (user, 2026-10-13): CRK10 (event 1, bio15) and the CRK14 + CRK15
        # haploblock, events 2-5 in full LD, shown by event 5 (bio11) with both genes' expression in one panel
        cw, cg = (Wu - 0.8) / 2, 0.8
        rows_y = (0.62, 2.12, 3.75); rh = 1.0
        cols = [("CRK10", "bio15", 1, ["CRK10"], "CRK10"),
                ("CRK15", "bio11", 5, ["CRK14", "CRK15"], "CRK14 + CRK15")]
        for k, (g, ax, ev, egenes, title) in enumerate(cols):
            c, _, _, car, ref = cands[g]
            x = X0 + k * (cw + cg)
            r = sig[sig.event_n == ev].iloc[0]
            fig.text((x + cw / 2) / W, 1 - 0.14 / H, title, ha="center", va="top", color=TH.ACCENT, style="italic")
            sub = (f"event {ev}: {r.kind} {int(r.alt_len - r.ref_len):+,} bp · {ax}" if ev == 1 else
                   f"events 2–5 (one haploblock), shown by event {ev}: {int(r.alt_len - r.ref_len):+,} bp · {ax}")
            fig.text((x + cw / 2) / W, 1 - 0.32 / H, sub, ha="center", va="top", color=EVC[ev])
            D, p0, cl = CE.garden(c, ax)
            pw = min(cw, 1.3); px = x + (cw - pw) / 2          # gradient / trajectory panels at the per-gene sheets' width
            CE.pan_change(ax_in(px, rows_y[0], pw, rh), CE.gea_layer(c, cl), p0, cl, ax)
            CE.pan_traj(ax_in(px, rows_y[1], pw, rh), D, p0, cl, ax)
            if len(egenes) == 1:
                pan_expr_ev(ax_in(x + cw * 0.15, rows_y[2] + 0.2, cw * 0.7, rh), c, car, ref, ev)
            else:
                pan_expr_pair(ax_in(x, rows_y[2] + 0.2, cw, rh), [cands[e][0] for e in egenes], car, ref, ev)
        for L, y in zip("ABC", rows_y): PS.letter(fig, 0.05, y - 0.12, L)

        for ext in ("pdf", "png"):                      # figure 1: A-C
            lib.save_unlinked(fig, f"{FOLDER}/cluster_evidence_1.{ext}", dpi=300)
        plt.close(fig)

        # ---------------- middle: the cluster as one locus stack (figure 2: D-F)
        lo, hi = WIN
        y = 0.3
        hE, hG, hM, hA, hL = 0.5, 0.65, 0.34, 0.4, 0.95             # sized so figure 2 fits one page (<= 261 mm)
        DSs = {r.event_n: pd.read_csv(f) for r in sig.itertuples()
               for f in [f"{FOLDER}/dapseq_sv{r.event_n}_{int(r.pos)}.csv"] if os.path.exists(f)}
        GOC = [("cold", "go_cold"), ("ABA", "go_ABA"), ("water deficit", "go_water_deprivation"), ("salt", "go_salt"),
               ("osmotic", "go_osmotic"), ("heat", "go_heat"), ("hypoxia", "go_hypoxia")]
        go_rows = [(lab, col) for lab, col in GOC if any(col in d and d[col].astype(bool).any() for d in DSs.values())]
        hD = 0.15 * (len(go_rows) + 1) + 0.1
        ys = np.cumsum([y, hE + 0.04, hG + 0.08, hG + 0.04, hL + 0.1, hM + 0.06, hA + 0.08])
        H = ys[6] + hD + 0.55 + 0.3 + 2.5 + 0.15 + 0.25 + 0.6 + 0.35
        fig = plt.figure(figsize=(W, H))
        aE = ax_in(X0, ys[0], Wu, hE); a15 = ax_in(X0, ys[1], Wu, hG); a11 = ax_in(X0, ys[2], Wu, hG)
        aL = ax_in(X0, ys[3], Wu, hL)
        aM = ax_in(X0, ys[4], Wu, hM); aA = ax_in(X0, ys[5], Wu, hA); aD = ax_in(X0, ys[6], Wu, hD)
        PS.letter(fig, 0.05, ys[0] - 0.12, "D")
        for a in (aE, a15, a11, aL, aM, aA, aD):
            a.set_xlim(lo / 1e3, hi / 1e3)
            if a is not aD: a.tick_params(axis="x", labelbottom=False, length=0)
        def fp(r):                                       # footprint drawn for an event (an insertion gets a visible width)
            if r.ref_len > 2: return r.pos + 1, r.pos + r.ref_len - 1
            v = (hi - lo) / 400; return r.pos - v, r.pos + v
        for a in (a15, a11, aM, aA, aD):
            for r in sig.itertuples():
                f0, f1 = fp(r); a.axvspan(f0 / 1e3, f1 / 1e3, color=TH.ACCENT, alpha=0.07, lw=0, zorder=0)
        # haploblocks: the GEA's LD-block partition; the blocks of the significant events shaded across the stack and
        # named above the genes with their start and end, and outlined on the LD triangle
        BL, ub = haploblocks(lo, hi, sig.unit.tolist())
        hb = []                                          # (label, start, end, colour)
        for k, (blk, evs) in enumerate(sig.assign(block=sig.unit.map(ub)).groupby("block", sort=False).event_n):
            b0, b1 = int(BL.loc[blk, "start"]), int(BL.loc[blk, "end"]); col = EVC[int(evs.max())]
            hb.append((f"haploblock {k + 1}" + f" (event{'s' if len(evs) > 1 else ''} {', '.join(map(str, evs))})", b0, b1, col))
        for lab_, b0, b1, col in hb:
            for a in (aE, a15, a11, aM, aA, aD):
                a.axvspan(b0 / 1e3, b1 / 1e3, color=col, alpha=0.06, lw=0, zorder=0)
            aE.annotate("", xy=(b0 / 1e3, 2.15), xytext=(b1 / 1e3, 2.15), arrowprops=dict(arrowstyle="|-|", color=col, lw=0.9,
                        shrinkA=0, shrinkB=0, mutation_scale=2.5))
            aE.text((b0 + b1) / 2e3, 2.35, f"{lab_}: {b0 / 1e3:,.1f}–{b1 / 1e3:,.1f} kb ({(b1 - b0) / 1e3:.1f} kb)", ha="center",
                    va="bottom", color=col, fontsize=PS.SIZE - 1)
        for k, (blk, rb) in enumerate(BL.iterrows()):      # all partition blocks: the two haploblocks do not touch
            aE.add_patch(Rectangle((rb.start / 1e3, 1.62), max(rb.end - rb.start, 60) / 1e3, 0.22,
                                   fc="0.45" if k % 2 else "0.75", ec="none"))
        aE.text(lo / 1e3 - (hi - lo) / 1e3 * 0.008, 1.73, f"LD blocks ({len(BL)})", ha="right", va="center", color="0.45",
                fontsize=PS.SIZE - 1.5)
        # LD triangle of all variants under the GEA tracks, blocks outlined
        e_, M_, nv = ld_triangle(lo, hi)
        Xm = (e_[:, None] + e_[None, :]) / 2e3; Ym = (e_[None, :] - e_[:, None]) / 2e3
        aL.pcolormesh(Xm, Ym, np.ma.masked_invalid(M_), cmap=CE.LDCMAP, vmin=0, vmax=1, shading="flat", rasterized=True)
        for lab_, b0, b1, col in hb:
            aL.plot([b0 / 1e3, (b0 + b1) / 2e3, b1 / 1e3], [0, (b1 - b0) / 2e3, 0], color=col, lw=1.2)
        for r in sig.itertuples():
            aL.plot([r.pos / 1e3], [0], marker="v", ms=4, color=EVC[r.event_n], clip_on=False, zorder=5)
        aL.set_ylim((hi - lo) / 2e3, 0); aL.axis("off")
        aL.text(0.0, 0.25, f"LD (r²)\n{nv:,} variants,\nMAF 5% or more", transform=aL.transAxes, ha="right", va="top", color="0.3",
                fontsize=PS.SIZE - 1)
        # genes
        GN = lib.load_genes(); gn = GN[(GN.chrom == CH) & (GN.end > lo) & (GN.start < hi)]
        for q in gn.itertuples():
            lead = q.gene in CR.LEADS
            col = TH.ACCENT if lead else "0.55"; xa, xb = max(q.start, lo), min(q.end, hi)
            aE.plot([xa / 1e3, xb / 1e3], [0, 0], color=col, lw=3.0, solid_capstyle="butt")
            xs = np.linspace(xa, xb, max(2, int((xb - xa) / 300)) + 2)[1:-1]
            aE.plot(xs / 1e3, [0] * len(xs), ls="", marker=">" if q.strand == "+" else "<", ms=2.8, color="white", mew=0)
            aE.text((xa + xb) / 2e3, 0.6, sym.get(q.gene, q.gene), ha="center", va="bottom", fontstyle="italic", color=col,
                    fontsize=PS.SIZE if lead else PS.SIZE - 1)
        aE.set_ylim(-0.8, 3.3); aE.set_yticks([]); aE.grid(False)
        for s_ in aE.spines.values(): s_.set_visible(False)
        # GEA: one track per axis, SNPs coloured by r2 with that axis's haplotype
        norm = mcol.Normalize(0, 1)
        for a, ax, g in ((a15, "bio15", "CRK10"), (a11, "bio11", "CRK15")):
            _, _, ev0, car, ref = cands[g]
            T = ld_snps(car, ref, lo, hi)
            sp = CE.snp_p(ax, CH, lo, hi)
            S = T.assign(nlp=T.pos.map(sp)).dropna(subset=["nlp"]).sort_values("r2")
            a.scatter(S.pos / 1e3, S.nlp, s=6, c=[CE.LDCMAP(norm(v)) for v in S.r2], edgecolors="0.55", lw=0.15, zorder=2)
            on = sig[sig.sig_axes.str.split(",").apply(lambda l: ax in l)]
            yv = sv_p(ax, on.unit)
            a.scatter(on.pos / 1e3, yv, s=48, marker="D", c=[EVC[n] for n in on.event_n], edgecolors="black", lw=TN, zorder=6)
            for (r, v), j in zip(zip(on.itertuples(), yv), range(len(on))):
                a.annotate(f"{r.event_n}", (r.pos / 1e3, v), xytext=(0, 4 + 7 * (j % 2)), textcoords="offset points",
                           ha="center", va="bottom", color=EVC[r.event_n])
            a.axhline(CE.SNP_BONF, color="0.35", lw=TN, ls=(0, (3, 2))); a.axhline(CR.BON.loc[ax, "sv"], color=CE.C_SV, lw=TN, ls=(0, (3, 2)))
            a.text(0.5, CE.SNP_BONF, "Bonferroni, SNPs", transform=a.get_yaxis_transform(), color="0.35", va="bottom", fontsize=PS.LEGEND, bbox=dict(boxstyle="square,pad=0.1", facecolor="white", edgecolor="none", alpha=0.85), zorder=7)
            a.text(0.5, CR.BON.loc[ax, "sv"], "Bonferroni, SVs", transform=a.get_yaxis_transform(), color=CE.C_SV, va="top", fontsize=PS.LEGEND, bbox=dict(boxstyle="square,pad=0.1", facecolor="white", edgecolor="none", alpha=0.85), zorder=7)
            a.set_ylim(0, max(S.nlp.max(), CE.SNP_BONF, np.nanmax(yv)) * 1.22)
            a.set_ylabel(f"–log10 p\n({ax})")
            a.text(0.005, 0.97, f"r² with event {ev0} ({'CRK10 haploblock' if g == 'CRK10' else 'CRK14 + CRK15 haploblock'})", transform=a.transAxes, ha="left", va="top", color="0.3",
                   bbox=dict(boxstyle="square,pad=0.1", fc="white", ec="none", alpha=0.8))
        cax = fig.add_axes([(X0 + Wu + 0.06) / W, 1 - (ys[2] + hG) / H, 0.06 / W, (2 * hG) / H])
        cb = fig.colorbar(plt.cm.ScalarMappable(cmap=CE.LDCMAP, norm=norm), cax=cax); cb.set_label("r²"); cb.outline.set_linewidth(TN)
        # motif turnover of the lead events (tables exist for the three candidates' lead SVs)
        ng = nl = 0
        for g, (c, _, ev0, _, _) in cands.items():
            TT, HH = CE.tfbs_tables(c)
            if len(HH):
                u = HH[~HH.span_variant] if "span_variant" in HH else HH
                aM.scatter(u.gstart / 1e3, np.zeros(len(u)), marker="|", s=20, color="0.65", lw=TN * 1.5)
            for eff, yv, mk, col in (("LOST", -1, "v", TH.ACCENT), ("GAINED", 1, "^", CE.C_SV)):
                t = TT[TT.effect == eff] if len(TT) else pd.DataFrame()
                if len(t): aM.scatter(t.gstart / 1e3, np.full(len(t), yv), marker=mk, s=12, color=col, lw=0)
            nl += int((TT.effect == "LOST").sum()) if len(TT) else 0; ng += int((TT.effect == "GAINED").sum()) if len(TT) else 0
        aM.set_ylim(-1.7, 1.7); aM.set_yticks([1, 0, -1]); aM.set_yticklabels([f"gained ({ng})", "motifs", f"lost ({nl})"]); aM.grid(False)
        for s_ in aM.spines.values(): s_.set_visible(False)
        # ATAC
        import atac_overlap as AO
        ps_, pe_, _, tm = AO.load_peaks()[CH]; k = (pe_ >= lo) & (ps_ <= hi)
        for j, t in enumerate(AO.TISSUES):
            for s0, e0, on_ in zip(ps_[k], pe_[k], tm[k][:, j]):
                if on_: aA.add_patch(Rectangle((s0 / 1e3, j - 0.3), (e0 - s0) / 1e3, 0.6, facecolor=TH.TISSUE[t], edgecolor="none"))
        aA.set_yticks(range(4)); aA.set_yticklabels(AO.TISSUES); aA.set_ylim(3.6, -0.6); aA.grid(axis="y", visible=False)
        aA.set_ylabel("ATAC", rotation=90, ha="center", va="center")
        aA.yaxis.set_label_coords(-(aA.get_position().x0 * W - 0.12) / (aA.get_position().width * W), 0.5)   # upright at the page edge
        # DAP-seq: TFs with a peak over each event's footprint, by abiotic-stress GO term
        rows_d = go_rows + [("other TFs", None)]
        names = {lab: set() for lab, _ in rows_d}; xend = {lab: lo for lab, _ in rows_d}
        for r in sig.itertuples():
            d = DSs.get(r.event_n)
            if d is None or not len(d): continue
            f0, f1 = fp(r)
            stress = set()
            for j, (lab, col) in enumerate(rows_d):
                if col is None:
                    tfs = set(d.tf_agi) - stress
                else:
                    tfs = set(d.loc[d[col].astype(bool), "tf_agi"]) if col in d else set(); stress |= tfs
                if tfs:
                    aD.plot([f0 / 1e3, f1 / 1e3], [j, j], color=TH.ACCENT if col else "0.6", lw=2.6, solid_capstyle="butt")
                    names[lab] |= {str(n_) for n_ in d.loc[d.tf_agi.isin(tfs), "tf_name"]}; xend[lab] = max(xend[lab], f1)
        for j, (lab, col) in enumerate(rows_d):
            nm = sorted(names[lab])
            if nm and col:
                aD.text((xend[lab] + (hi - lo) * 0.006) / 1e3, j, ", ".join(nm[:2]) + (f" +{len(nm) - 2}" if len(nm) > 2 else ""),
                        ha="left", va="center", color=TH.ACCENT, fontsize=PS.SIZE - 1)
        aD.set_yticks(range(len(rows_d))); aD.set_yticklabels([lab if col else f"other TFs ({len(names[lab])})" for lab, col in rows_d])
        for tl, (lab, col) in zip(aD.get_yticklabels(), rows_d): tl.set_color(TH.ACCENT if col else "0.45")
        aD.set_ylim(len(rows_d) - 0.4, -0.6); aD.grid(False)
        aD.set_ylabel("DAP-seq", rotation=90, ha="center", va="center")
        aD.yaxis.set_label_coords(-(aD.get_position().x0 * W - 0.12) / (aD.get_position().width * W), 0.5)   # upright at the page edge
        for s_ in aD.spines.values(): s_.set_visible(False)
        aD.set_xlabel(f"Chromosome {CH[3:]} (kb)"); aD.tick_params(axis="x", labelbottom=True, length=2.5)
        from matplotlib.ticker import FuncFormatter
        aD.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}"))
        # ---------------- E: the founders' SV haplotypes as a tube map (all SV sites of the window, every allele record;
        # replaces the event schematic), linked to D's kb axis; significant events' boxes outlined in their colour
        P = TM.prepare(False, sig_only=True)                # the sites of the significant events only
        yt = ys[6] + hD + 0.55; hh, ht = 0.3, 2.5
        ah = ax_in(X0, yt, Wu, hh); at = ax_in(X0, yt + hh, Wu, ht)
        Xn, tnorm, tcmap = TM.draw_tubes(at, P, fs_in=4.0, min_in=12, small_labels=False, ev_lw=1.3, ev_fs=4.0, tube_lw=0.08)
        ah.set_xlim(at.get_xlim())
        from matplotlib.patches import ConnectionPatch
        for p0, xm, ev in TM.draw_headers(ah, P, Xn, fs=4.6, y=0.92, compact=True):
            fig.add_artist(ConnectionPatch(xyA=(p0 / 1e3, -0.30), coordsA=aD.get_xaxis_transform(), xyB=(xm, 1.0),
                                           coordsB=ah.get_xaxis_transform(), color=EVC[ev] if ev else "0.65", lw=0.7 if ev else 0.4,
                                           ls=(0, (3, 2))))
        PS.letter(fig, 0.05, yt - 0.12, "E")
        cax = fig.add_axes([(X0 + Wu - 0.2) / W, 1 - (yt + hh + ht * 0.62) / H, 0.06 / W, ht * 0.4 / H])   # in the map's right margin
        cb = fig.colorbar(plt.cm.ScalarMappable(norm=tnorm, cmap=tcmap), cax=cax); cb.set_label("median home bio1 (°C)")
        cb.outline.set_linewidth(TN)
        # ---------------- F: what the significant insertions / replacements carry, as the per-gene sheets draw it: Col-0
        # above, carriers below, the inserted (or replacing) sequence in a box to scale with its TE fragments and gene copies
        yF = yt + hh + ht + 0.15
        ins = sig[sig.alt_len > 2]
        lead = {1: "CRK10", 4: "CRK14", 5: "CRK15"}
        fg_ = 0.95; fw_ = (Wu - fg_ * (len(ins) - 1)) / len(ins)       # room for each panel's Col-0 / carriers labels
        for k, r in enumerate(ins.itertuples()):
            c, _, _, car, ref = cands[lead[r.event_n]]
            seq = str(R.loc[r.cols].sort_values("carriers").iloc[-1].alt)[1:]
            aF = ax_in(X0 + k * (fw_ + fg_), yF + 0.25, fw_, 0.6)
            pan_carry(aF, c, car, ref, r.event_n, seq, CC.blast_segments(seq, genes_te, te, sym))
            aF.text(0, 1.04, f"event {r.event_n}", transform=aF.transAxes, ha="left", va="bottom", color=EVC[r.event_n])   # identity, not a title
        PS.letter(fig, 0.05, yF + 0.13, "F")
        from matplotlib.patches import Patch
        hands = [Patch(fc="#B2182B"), Patch(fc="#E08214")] + [Patch(fc=CE.TECOL[k_]) for k_ in ("DNA", "LTR", "LINE", "RC")]
        fig.legend(hands, ["CRK gene copy", "other gene copy", "DNA TE", "LTR TE", "LINE", "Helitron"], loc="upper center",
                   bbox_to_anchor=((X0 + Wu / 2) / W, 1 - (yF + 0.9) / H), ncol=6, frameon=False, fontsize=PS.SIZE - 1,
                   handlelength=1.0, columnspacing=1.0)
        for ext in ("pdf", "png"):
            lib.save_unlinked(fig, f"{FOLDER}/cluster_evidence_2.{ext}", dpi=300)
        plt.close(fig)
    print(f"wrote {FOLDER}/cluster_evidence_1.{{pdf,png}} (A-C) and cluster_evidence_2.{{pdf,png}} (D-F)")


if __name__ == "__main__":
    main()
