#!/usr/bin/env python
"""The CRK tandem cluster (Chr4 ~12.13-12.17 Mb) as ONE region: CRK10, CRK14 and CRK15 are candidates from the same
block, so they are drawn together here instead of one dossier each. Two figures.

region_overview
  A  genes in the region (TAIR10), the three candidate genes highlighted
  B  GEA, every variant at its BEST -log10 p over the 22 axes, production tile_cr50 LFMM, raw p, each class from ITS OWN
     run (lfmm_snp / lfmm_smallindel / lfmm_sv -- the per-class runs the Bonferroni lines and the candidate list use;
     the pooled lfmm_nonsnp run gives SVs different p). SV events Bonferroni-significant on any axis are numbered
  C  anatomy of each significant SV event: the REF span it deletes / replaces, or its insertion point; member allele
     records with size and carriers
  D  significant events x 22 axes, -log10 p; outlined where Bonferroni-significant
  E  1001T rosette expression, carriers vs non-carriers of each event, every CRK gene of the cluster: log2 difference,
     * lineage-control p_emp < 0.05 (expr_by_sv.csv: on arch3v2 recomputed here, carrier_expression_test)

region_sv_alleles -- where each ALLELE of each significant SV event comes from
  A  founders (rows, coldest home bio1 at the top) x every member allele record of every significant event (columns,
     grouped by event; colour = that allele, grey = called without it, white = no call); left bars: home bio1, and the
     home value on each event's best axis
  B  per event: home climate, on the event's best axis, of the carriers of each allele (>= 3 carriers; rarer alleles
     pooled) and of the event's non-carriers
  C  per event: where each allele's carriers were collected (plain lon / lat), non-carriers grey
A member record is one ALT sequence: same-length alleles that differ in sequence are separate records, and carriers are
read per record from the panel (var_pa), not merged by size. Founder home climate: the GrENE-net key-file bioclim
(1001g_regmap_grenet_ecotype_info_corrected_bioclim_2024May16.csv) and its coordinates file.

Usage: PY scripts/crk_cluster_region.py -> 013_CRK_cluster/region_overview.{png,pdf},
       region_sv_alleles.{png,pdf}, region_svs.csv (one row per member allele record of each significant event)
env: kmate. Compute node, ~3 min (22 SNP axis files are read once).
"""
import os, sys, textwrap
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcol
from matplotlib.patches import Rectangle, FancyArrow

HERE = os.path.dirname(os.path.abspath(__file__))                # 013_CRK_cluster/scripts: this cluster's own scripts
GS = "/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection"
CONV = f"{GS}/genes/convergence"                                  # shared, read-only helpers (lib, units, theme)
for p in (HERE, CONV, GS, f"{CONV}/v2"):
    if p not in sys.path: sys.path.insert(0, p)
import lib                                                        # noqa: E402
import plot_theme as TH                                           # noqa: E402
import units as UN                                                # noqa: E402

TH.apply()
CHROM, LO, HI = "Chr4", 12_133_000, 12_166_500
LEADS = {"AT4G23180": "CRK10", "AT4G23220": "CRK14", "AT4G23230": "CRK15"}
TILE = lib.GEA_TILE                                         # tile_cr50{lib.VSUF} (KMATE_PANEL)
FOLDER = os.path.dirname(HERE)                                    # 013_CRK_cluster
KEY = "/global/scratch/users/tbellg/gea_grene-net/key_files"
AXES = [f"bio{i}" for i in range(1, 20)] + ["pc1", "pc2", "pc3"]
BON = pd.read_csv(f"{lib.CONV_RESULTS}/candidate_axis_bonf.csv").set_index("axis")   # the panel version's (evidence forks build it)
SNP_BONF = -np.log10(0.05 / (sum(1 for _ in open(f"{TILE}/lfmm_snp_gen9_bio1.csv")) - 1))   # 1,790,024 rows in arch3
C_SV, C_IND, C_SNP = TH.CLASS["sv"], TH.CLASS["smallindel"], "#BDBDBD"
EV_COL = "#E3A21A"
ALLELE_COLS = ["#1F77B4", "#D62728", "#2CA02C", "#9467BD", "#8C564B", "#E377C2", "#17BECF", "#BCBD22", "#FF7F0E", "#7F7F7F"]
MIN_CAR = 3


# ---------------------------------------------------------------- data
def gea():
    """per-class LFMM rows in the region (one row per unit x axis); SNP best -log10 p per position."""
    N, S = [], []
    for ax in AXES:
        for cls in ("sv", "smallindel"):
            d = pd.read_csv(f"{TILE}/lfmm_{cls}_gen9_{ax}.csv", usecols=["chrom", "pos", "ref_len", "alt_len", "pval", "unit"])
            N.append(d[(d.chrom == CHROM) & d.pos.between(LO, HI)].assign(axis=ax, cls=cls))
        s = pd.read_csv(f"{TILE}/lfmm_snp_gen9_{ax}.csv", usecols=["chrom", "pos", "pval"])
        S.append(s[(s.chrom == CHROM) & s.pos.between(LO, HI)].assign(axis=ax))
        print(f"  read {ax}", flush=True)
    N = pd.concat(N); S = pd.concat(S)
    N["nlp"] = -np.log10(N.pval.clip(lower=1e-300)); S["nlp"] = -np.log10(S.pval.clip(lower=1e-300))
    N["bonf"] = [BON.loc[a, c] for a, c in zip(N.axis, N.cls)]
    N["sig"] = N.nlp > N.bonf
    best = N.sort_values("nlp").groupby("unit").tail(1).set_index("unit")
    best["sig_axes"] = N[N.sig].groupby("unit").axis.apply(lambda a: ",".join(sorted(set(a), key=AXES.index))) \
        .reindex(best.index).fillna("")
    return N, best, S.groupby("pos").nlp.max()


def record_matrix(units):
    """member allele records of each unit, and founders x records carrier / called, read per record from the panel."""
    idx, _, _, _, meta = UN._store_index()
    m = meta[CHROM]
    founders = np.array([int(x) for x in m["founders"]]); NF = len(founders)
    R = []
    for u in units:
        for r in UN.member_rows(int(u)):
            R.append(dict(unit=int(u), row=int(r), pos=int(idx["pos"][r]), ref_len=int(idx["ref_len"][r]),
                          alt_len=int(idx["alt_len"][r])))
    R = pd.DataFrame(R)
    chs, ks = UN.panel_cols(R.row.to_numpy())
    assert (np.asarray(chs).astype(str) == CHROM).all()
    R["col"] = ks
    alts = m["alt"]
    R["alt"] = [str(alts[k]) for k in R.col]
    j = {k: i for i, k in enumerate(R.col)}
    base = lib.var_pa_prefix(CHROM)                                # the panel version's founder matrices
    out = []
    for kind in ("var_pa", "var_called"):
        z = np.load(f"{base}.{kind}.npz", allow_pickle=False); ip, ix = z["indptr"], z["indices"]
        M = np.zeros((NF, len(R)), bool)
        for f in range(NF):
            for c in ix[ip[f]:ip[f + 1]]:
                if c in j: M[f, j[c]] = True
        out.append(M)
    car, cal = out
    R["carriers"] = car.sum(0); R["called"] = (cal | car).sum(0)
    R["size"] = R.alt_len - R.ref_len
    return founders, car, cal | car, R


def describe(R):
    """per unit: alleles ordered by carriers; same-length alleles get their mismatch count to the commonest one."""
    out = []
    for u, d in R.groupby("unit", sort=False):
        d = d.sort_values("carriers", ascending=False).copy()
        major = d.alt.iloc[0]
        d["vs_major"] = [("major" if i == 0 else (f"{sum(a != b for a, b in zip(s, major))} mism." if len(s) == len(major)
                          else f"{len(s) - len(major):+d} bp")) for i, s in enumerate(d.alt)]
        d["allele_rank"] = np.arange(len(d))
        out.append(d)
    return pd.concat(out)


def founder_climate(fid):
    B = pd.read_csv(f"{KEY}/1001g_regmap_grenet_ecotype_info_corrected_bioclim_2024May16.csv").set_index("ecotypeid")
    G = pd.read_csv(f"{KEY}/1001g_regmap_grenet_ecotype_info_corrected_2024May16.csv", encoding="utf-8-sig").set_index("ecotype_id")
    C = B.reindex(fid)[[f"bio{i}" for i in range(1, 20)]]
    C["lat"] = G.reindex(fid).Latitude_corrected.to_numpy(); C["lon"] = G.reindex(fid).Longitude_corrected.to_numpy()
    return C


# ---------------------------------------------------------------- figure 1
def gene_track(a, G):
    a.set_ylim(-1, 1); a.axis("off")
    for i, g in enumerate(G.itertuples()):
        lead = g.gene in LEADS
        col = TH.ACCENT if lead else "#9E9E9E"
        y = 0.25 if i % 2 == 0 else -0.35
        L = (g.end - g.start) / 1e3
        x0, dx = (g.start / 1e3, L) if g.strand == "+" else (g.end / 1e3, -L)
        a.add_patch(FancyArrow(x0, y, dx, 0, width=0.28, head_width=0.42, head_length=min(0.35, L / 3),
                               length_includes_head=True, color=col, lw=0))
        a.text((g.start + g.end) / 2e3, y + 0.3, g.label, ha="center", va="bottom", fontsize=8.5 if lead else 7.5,
               color=col)


def overview(N, best, snp, sig, R, G, E):
    fig = plt.figure(figsize=(14, 14))
    gs = fig.add_gridspec(5, 2, height_ratios=[0.55, 2.4, 0.3 + 0.5 * len(sig), 0.4, 2.6], width_ratios=[1.25, 1.1],
                          hspace=0.08, wspace=0.3)
    xl = (LO / 1e3, HI / 1e3)
    a = fig.add_subplot(gs[0, :]); gene_track(a, G); a.set_xlim(*xl)
    TH.panel(a, "A", "genes", y=1.25)

    b = fig.add_subplot(gs[1, :], sharex=a)
    b.scatter(snp.index / 1e3, snp.values, s=7, color=C_SNP, alpha=0.7, lw=0, label="SNP", zorder=1)
    nb = best[~best.index.isin(sig.index)]
    for cls, col, mk, lab in (("smallindel", C_IND, "s", "short indel"), ("sv", C_SV, "D", "SV event")):
        d = nb[nb.cls == cls]
        b.scatter(d.pos / 1e3, d.nlp, s=16, color=col, marker=mk, alpha=0.75, lw=0, label=lab, zorder=2)
    b.scatter(sig.pos / 1e3, sig.nlp, s=120, color=EV_COL, marker="D", edgecolor="black", lw=0.9, zorder=4,
              label="SV event, Bonferroni on ≥ 1 axis")
    for u, r in sig.iterrows():
        b.annotate(f"{r.n}", (r.pos / 1e3, r.nlp), xytext=(0, 9), textcoords="offset points", ha="center",
                   fontsize=9)
    for v, lab in ((BON.sv.iloc[0], "SV Bonferroni"), (BON.smallindel.iloc[0], "indel Bonferroni"), (SNP_BONF, "SNP Bonferroni")):
        b.axhline(v, color=TH.MUTED, lw=0.8, ls="--")
        b.text(xl[1], v, f" {lab}", fontsize=7, color=TH.MUTED, va="center", ha="left")
    for g in G.itertuples():
        if g.gene in LEADS: b.axvspan(g.start / 1e3, g.end / 1e3, color=TH.ACCENT, alpha=0.06, lw=0)
    b.set_ylabel("best −log10 p over 22 axes")
    b.legend(loc="upper left", fontsize=7.5, frameon=False, ncol=4)
    TH.grid_only(b, "y")
    TH.panel(b, "B", "GEA, every variant at its best axis (per-class LFMM runs)", y=1.02)
    plt.setp(b.get_xticklabels(), visible=False)

    c = fig.add_subplot(gs[2, :], sharex=a)
    c.set_ylim(len(sig) - 0.3, -0.7)
    for i, (u, r) in enumerate(sig.iterrows()):
        m = R[R.unit == u]
        rl = int(m.ref_len.max())
        if rl > 1:
            c.add_patch(Rectangle((r.pos / 1e3, i - 0.15), rl / 1e3, 0.3, color=C_SV, alpha=0.4, lw=0))
        c.plot([r.pos / 1e3], [i], marker="v", ms=8, color="black")
        sz = m.groupby("size").agg(n_rec=("carriers", "size"), car=("carriers", "sum")).sort_values("car", ascending=False)
        txt = ", ".join(f"{s:+,d} bp ×{k} rec. ({c_} car.)" for s, (k, c_) in sz.iterrows())
        kind = "deletion" if (m["size"] < 0).all() else ("replacement of REF " + f"{rl:,} bp" if rl > 1 else "insertion")
        c.text(LO / 1e3, i - 0.22, textwrap.fill(f"{r.n}  {kind}, {len(m)} allele record(s), {int(r.carriers)} carriers of "
               f"any: {txt}", 190), fontsize=7, va="bottom", ha="left", color=TH.LABEL)
    c.set_yticks([]); c.set_xlabel(f"{CHROM} position (kb)")
    for s in ("left", "right", "top"): c.spines[s].set_visible(False)
    TH.panel(c, "C", "significant SV events: span and member allele records", y=1.02)

    e = fig.add_subplot(gs[4, 0])
    P = N[N.unit.isin(sig.index)].pivot_table(index="unit", columns="axis", values="nlp").reindex(index=sig.index, columns=AXES)
    S = N[N.unit.isin(sig.index)].pivot_table(index="unit", columns="axis", values="sig").reindex(index=sig.index, columns=AXES)
    im = e.imshow(P.to_numpy(), aspect="auto", cmap="Purples", vmin=0, vmax=max(7, np.nanmax(P.to_numpy())))
    for i in range(P.shape[0]):
        for j in range(P.shape[1]):
            if S.iat[i, j] == 1: e.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, ec="black", lw=1.3))
    e.set_xticks(range(len(AXES))); e.set_xticklabels(AXES, rotation=90, fontsize=7)
    e.set_yticks(range(len(sig))); e.set_yticklabels([str(n) for n in sig.n]); e.set_ylabel("SV event")
    cb = fig.colorbar(im, ax=e, fraction=0.04, pad=0.02); cb.set_label("−log10 p", fontsize=8)
    TH.panel(e, "D", "climate axes (outlined = Bonferroni)", y=1.03)

    f = fig.add_subplot(gs[4, 1])
    E = E[E.unit.isin(sig.index)].assign(n=lambda x: x.unit.map(sig.n))
    assert len(E), "no expression rows for the significant events (unit ids of expr_by_sv / sig_svs are another panel's?)"
    gorder = [s for s in G.label if s in set(E.symbol)]
    X = E.pivot_table(index="n", columns="symbol", values="log2_diff").reindex(columns=gorder)
    Pe = E.pivot_table(index="n", columns="symbol", values="p_emp").reindex(index=X.index, columns=gorder)
    lim = np.nanmax(np.abs(X.to_numpy()))
    im = f.imshow(X.to_numpy(), aspect="auto", cmap="RdBu_r", vmin=-lim, vmax=lim)
    for i in range(X.shape[0]):
        for j in range(X.shape[1]):
            if Pe.iat[i, j] < 0.05:
                f.text(j, i, "*", ha="center", va="center", fontsize=13,
                       color="white" if abs(X.iat[i, j]) > 0.55 * lim else "black")
    f.set_xticks(range(len(gorder))); f.set_xticklabels(gorder, rotation=90, fontsize=8)
    for t in f.get_xticklabels():
        if t.get_text() in LEADS.values(): t.set_color(TH.ACCENT)
    f.set_yticks(range(len(X.index))); f.set_yticklabels([str(n) for n in X.index]); f.set_ylabel("SV event")
    cb = fig.colorbar(im, ax=f, fraction=0.04, pad=0.02); cb.set_label("log2 expr., carriers − non-carriers", fontsize=8)
    TH.panel(f, "E", "1001T rosette expression (* p_emp < 0.05)", y=1.03)
    for ext in ("png", "pdf"):
        lib.save_unlinked(fig, f"{FOLDER}/region_overview.{ext}", dpi=160, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------- figure 2
def alleles_figure(sig, R, fid, car, cal, C):
    R = R.sort_values(["unit", "allele_rank"])
    R["n"] = R.unit.map(sig.n)
    order = np.argsort(C.bio1.to_numpy(), kind="stable")                     # coldest home at the top
    ncol = len(R) + len(sig) - 1
    img = np.ones((len(fid), ncol, 3))
    xpos, x, labels, groups = [], 0, [], []
    for n, (u, d) in enumerate(R.groupby("n", sort=True)):
        if n: x += 1
        start = x
        for _, r in d.iterrows():
            k = r.name                                           # column in car / cal
            col = mcol.to_rgb(ALLELE_COLS[min(int(r.allele_rank), len(ALLELE_COLS) - 1)])
            img[cal[:, k], x] = mcol.to_rgb("#E4E4E4")
            img[car[:, k], x] = col
            xpos.append(x); labels.append(f"{r['size']:+d} {r.vs_major} ({int(r.carriers)})"); x += 1
        groups.append((start, x - 1, n + 1, d.unit.iloc[0]))
    img = img[order]

    ne = len(sig)
    fig = plt.figure(figsize=(max(14, 0.32 * ncol + 4), 17))
    gs = fig.add_gridspec(3, ne, height_ratios=[3.2, 1.25, 1.35], hspace=0.55, wspace=0.35)
    a = fig.add_subplot(gs[0, :])
    a.imshow(img, aspect="auto", interpolation="nearest")
    a.set_xticks(xpos); a.set_xticklabels(labels, rotation=90, fontsize=6.5)
    a.set_yticks([]); a.set_ylabel(f"founders (n={len(fid)}), coldest home bio1 at the top")
    for s, e_, n, u in groups:
        r = sig.loc[u]
        a.annotate(f"{n}: {int(r.pos):,}\n{r.axis} {r.nlp:.1f}", ((s + e_) / 2, 1.0), xycoords=("data", "axes fraction"),
                   xytext=(0, 3), textcoords="offset points", ha="center", va="bottom", fontsize=7.5)
        a.axvline(s - 0.5, color="white", lw=2); a.axvline(e_ + 0.5, color="white", lw=2)
    bars = ["bio1"] + [ax for ax in dict.fromkeys(sig.axis) if ax != "bio1"]
    for i, bx in enumerate(bars):
        ia = a.inset_axes([-0.035 * (len(bars) - i), 0, 0.028, 1])
        v = C[bx].to_numpy()[order]
        ia.imshow(v[:, None], aspect="auto", cmap=TH.climate_cmap(bx), norm=TH.founder_norm(bx),   # one map per variable
                  interpolation="nearest")
        ia.set_xticks([0]); ia.set_xticklabels([bx], rotation=90, fontsize=7); ia.set_yticks([])
    TH.panel(a, "A", "every allele record of every significant SV event; colour = allele, grey = called without it, "
                     "white = no call; x labels: size, difference to the commonest allele, carriers", y=1.09)

    for i, (u, r) in enumerate(sig.iterrows()):
        d = R[R.unit == u].sort_values("allele_rank")
        k = list(d.index)                                       # columns in car / cal
        ax_ = r.axis
        v = C[ax_].to_numpy()
        anyc = car[:, k].any(1)
        non = cal[:, k].any(1) & ~anyc
        groups_ = [("non-carriers", v[non], "#BDBDBD")]
        rare = np.zeros(len(fid), bool)
        for j, (ix, rr) in zip(k, d.iterrows()):
            if rr.carriers >= MIN_CAR:
                groups_.append((f"{rr['size']:+d} {rr.vs_major}", v[car[:, j]], ALLELE_COLS[min(int(rr.allele_rank), 9)]))
            else:
                rare |= car[:, j]
        if rare.any(): groups_.append((f"rarer alleles", v[rare], "#7F7F7F"))
        b = fig.add_subplot(gs[1, i])
        rng = np.random.default_rng(0)
        for x_, (lab, vals, col) in enumerate(groups_):
            vals = vals[np.isfinite(vals)]
            if len(vals) >= 3:
                b.boxplot([vals], positions=[x_], widths=0.5, showfliers=False, medianprops=dict(color="black", lw=1.2),
                          boxprops=dict(color=TH.MUTED), whiskerprops=dict(color=TH.MUTED), capprops=dict(color=TH.MUTED))
            b.scatter(x_ + rng.uniform(-0.15, 0.15, len(vals)), vals, s=9, color=col, alpha=0.8, lw=0, zorder=3)
        b.set_xticks(range(len(groups_)))
        b.set_xticklabels([f"{g[0]}\n(n={int(np.isfinite(g[1]).sum())})" for g in groups_], rotation=90, fontsize=6.5)
        b.set_ylabel(f"home {ax_}", fontsize=8)
        TH.grid_only(b, "y")
        TH.panel(b, "B" if i == 0 else "", f"event {r.n}", y=1.08)

        m = fig.add_subplot(gs[2, i])
        m.scatter(C.lon[non], C.lat[non], s=6, color="#C8C8C8", lw=0)
        for j, (ix, rr) in reversed(list(zip(k, d.iterrows()))):
            sel = car[:, j]
            m.scatter(C.lon[sel], C.lat[sel], s=14, color=ALLELE_COLS[min(int(rr.allele_rank), 9)], lw=0.3, edgecolor="white")
        m.set_xlim(-12, 45); m.set_ylim(34, 66); m.set_aspect(1.4)
        m.set_xlabel("longitude", fontsize=7); m.set_ylabel("latitude", fontsize=7)
        m.tick_params(labelsize=6.5)
        TH.panel(m, "C" if i == 0 else "", f"event {r.n}", y=1.06)
    for ext in ("png", "pdf"):
        lib.save_unlinked(fig, f"{FOLDER}/region_sv_alleles.{ext}", dpi=160, bbox_inches="tight")
    plt.close(fig)


def expr_by_event(sig, R, fid, car, cal, G):
    """1001T expression (CPM) of every gene in the region, carriers vs called non-carriers of each significant SV event
    (carrier = any member record), as panel F reads it: n, gene, symbol, n_car, n_ref, log2_diff (difference of the
    medians of log2(CPM + 1)), p (Mann-Whitney), p_emp (lineage control, carrier_expression_test.control_matrix)."""
    sys.path.insert(0, CONV)
    import carrier_expression_test as CT
    X = CT.expression(G.gene.tolist()); ctl = CT.control_matrix(); rows = []
    for u, r in sig.iterrows():
        cols = R.index[R.unit == u]
        isc, isk = car[:, cols].any(1), cal[:, cols].any(1)
        cset = {int(f) for f, c in zip(fid, isc) if c}; rset = {int(f) for f, c, k in zip(fid, isc, isk) if k and not c}
        for g, lab in zip(G.gene, G.label):
            if g not in X.columns: continue
            v = X[g]; a = [f for f in v.index if f in cset and np.isfinite(v[f])]; b = [f for f in v.index if f in rset and np.isfinite(v[f])]
            p = CT.mw(v.reindex(a).values, v.reindex(b).values); pe = np.nan
            if np.isfinite(p):
                pc = np.array([CT.mw(ctl[c].reindex(a).values, ctl[c].reindex(b).values) for c in ctl.columns]); pc = pc[np.isfinite(pc)]
                pe = (np.sum(pc <= p) + 1) / (len(pc) + 1)
            rows.append(dict(n=int(r.n), unit=int(u), gene=g, symbol=lab, n_car=len(a), n_ref=len(b),
                             log2_diff=float(np.median(np.log2(v.reindex(a).values + 1)) - np.median(np.log2(v.reindex(b).values + 1)))
                             if len(a) and len(b) else np.nan, p=p, p_emp=pe))
    return pd.DataFrame(rows)


def main():
    N, best, snp = gea()
    G = lib.load_genes()
    G = G[(G.chrom == CHROM) & (G.end > LO) & (G.start < HI)].sort_values("start").reset_index(drop=True)
    E = pd.read_csv(f"{FOLDER}/expr_by_sv.csv")
    sym = dict(zip(E.gene, E.symbol)); sym.update(LEADS)
    G["label"] = [sym.get(g, g) for g in G.gene]
    E = E.merge(pd.read_csv(f"{FOLDER}/sig_svs.csv")[["unit"]].assign(sv=lambda x: np.arange(1, len(x) + 1)), on="sv")

    sig = best[(best.cls == "sv") & (best.sig_axes != "")].sort_values("pos").copy()
    sig["n"] = np.arange(1, len(sig) + 1)
    fid, car, cal, R = record_matrix(sig.index)
    R = describe(R)
    sig["carriers"] = [int(car[:, R.index[R.unit == u]].any(1).sum()) for u in sig.index]
    R.assign(n=R.unit.map(sig.n)).drop(columns=["alt", "row", "col"]).to_csv(f"{FOLDER}/region_svs.csv", index=False)
    print(f"{best.cls.eq('sv').sum()} SV events and {best.cls.eq('smallindel').sum()} short indels tested in the region; "
          f"{len(sig)} SV events significant on >= 1 axis:")
    for u, r in sig.iterrows():
        d = R[R.unit == u].sort_values("allele_rank")
        print(f"  {r.n}: unit {u} {CHROM}:{int(r.pos):,}  best {r.axis} {r.nlp:.2f}  sig on {r.sig_axes}  carriers {r.carriers}; "
              f"{len(d)} records: " + "; ".join(f"{s:+d} {vm} (n={c})" for s, vm, c in zip(d['size'], d.vs_major, d.carriers)))
    C = founder_climate(fid)
    print(f"founders with home climate: {C.bio1.notna().sum()}/{len(fid)}")
    if lib.PANEL != "arch3":
        # expr_by_sv.csv holds the arch3 carrier split (its producer is gone): panel F is recomputed on this panel's
        # carriers, same test (carrier_expression_test: Mann-Whitney, 300-gene lineage control p_emp), per event x gene
        E = expr_by_event(sig, R, fid, car, cal, G)
        os.makedirs(f"{HERE}/cache{lib.VSUF}", exist_ok=True); E.to_csv(f"{HERE}/cache{lib.VSUF}/expr_by_event.csv", index=False)
        # the cluster's event tables in the folder, on this panel (the arch3 ones are in the dossier backup):
        # sig_svs.csv (label, lead gene, unit) and expr_by_sv.csv (event x gene expression), read by the other scripts;
        # the gene of each event is the arch3 table's for the same site (the five events sit at the same positions)
        old = pd.read_csv(f"{FOLDER}/sig_svs.csv").set_index("pos").gene
        info = UN.info(sig.index.tolist()).set_index("unit")
        SG = pd.DataFrame(dict(label=[f"sv{int(r.n)}_{int(r.pos)}" for _, r in sig.iterrows()], chrom=CHROM,
                               pos=[int(r.pos) for _, r in sig.iterrows()], ref_len=info.ref_len.reindex(sig.index).values,
                               alt_len=info.alt_len.reindex(sig.index).values, unit=sig.index.astype(int)))
        SG["gene"] = SG.pos.map(old); assert SG.gene.notna().all(), "an event site is not in the arch3 sig_svs.csv"
        SG = SG[["label", "chrom", "pos", "ref_len", "alt_len", "gene", "unit"]]
        for f, T_ in ((f"{FOLDER}/sig_svs.csv", SG),
                      (f"{FOLDER}/expr_by_sv.csv", E.merge(sig[["n", "pos", "sig_axes"]].rename(columns={"pos": "sv_pos", "sig_axes": "sv_axes"}),
                                                           left_on="n", right_on="n").rename(columns={"n": "sv"}))):
            if os.path.lexists(f): os.remove(f)                    # never in place
            T_.to_csv(f, index=False)
        SG.to_csv(f"{HERE}/cache{lib.VSUF}/dapseq_variants_input.csv", index=False)
    overview(N, best, snp, sig, R, G, E)
    alleles_figure(sig, R, fid, car, cal, C)
    print(f"wrote {FOLDER}/region_overview.*, region_sv_alleles.*, region_svs.csv")


if __name__ == "__main__":
    main()
