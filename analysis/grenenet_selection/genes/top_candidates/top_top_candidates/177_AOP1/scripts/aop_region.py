#!/usr/bin/env python
"""GS-AOP locus (Chr4 1.328-1.376 Mb) helpers for the 177_AOP1 tube maps: a fork of
013_CRK_cluster/scripts/crk_cluster_region.py taken 2026-10-14 (region, lead genes; founder_climate() adds home pc3,
projected on the gardens' pc3 as axis_clusters.site_climate builds it, and the Katz et al. 2021 GS-AOP chemotype).
Only the data helpers are used (record_matrix, describe, founder_climate, gene_track); the CRK figures in main() are not.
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
CHROM, LO, HI = "Chr4", 1_328_000, 1_376_000
LEADS = {"AT4G03050": "AOP3", "AT4G03060": "AOP2", "AT4G03070": "AOP1"}
SYM = {"AT4G03040": "AT4G03040", "AT4G03063": "AT4G03063", "AT4G03080": "BSL1", "AT4G03010": "AT4G03010", "AT4G03020": "AT4G03020", "AT4G03030": "AT4G03030", "AT4G03090": "AT4G03090", "AT4G03100": "AT4G03100", "AT4G03110": "AT4G03110"}
TILE = f"{GS}/r2_gea_nonsnp/phase1_replication/results/multiaxis/tile_cr50"
FOLDER = os.path.dirname(HERE)                                    # 013_CRK_cluster
KEY = "/global/scratch/users/tbellg/gea_grene-net/key_files"
AXES = [f"bio{i}" for i in range(1, 20)] + ["pc1", "pc2", "pc3"]
BON = pd.read_csv(f"{CONV}/results/candidate_axis_bonf.csv").set_index("axis")
SNP_BONF = -np.log10(0.05 / 1_790_024)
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
    base = f"{lib.PROJ}/panel/arch3/{CHROM.lower()}/var_pa_231_arch3_{CHROM.lower()}"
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
    C["pc3"] = home_pc(C, 3)
    K = pd.read_csv(f"{HERE}/out/aop_chemotype.csv").set_index("founder")
    C["chemotype"] = K.chemotype.reindex(fid).fillna("not measured").to_numpy()
    return C


def home_pc(C, k):
    """founders' home climate on the gardens' pc k: z-scored with the gardens' mean / sd, projected on the gardens' k-th
    principal axis, sign flipped and scaled exactly as axis_clusters.site_climate (founders outside the gardens' climate
    range are extrapolated)"""
    import axis_clusters as ac
    d = pd.read_csv(ac.POOLMETA); m = d.groupby("site")[ac.BIOS].first().to_numpy(float)
    mu, sd = m.mean(0), m.std(0, ddof=0); Z = (m - mu) / sd; zc = Z.mean(0)
    U, Sv, Vt = np.linalg.svd(Z - zc, full_matrices=False); i = k - 1
    sc = U[:, i] * Sv[i]
    flip = (np.corrcoef(sc, m[:, 0])[0, 1] < 0) if i == 0 else (Vt[i][np.argmax(np.abs(Vt[i]))] < 0)
    sg = -1.0 if flip else 1.0; sc = sg * sc
    f = (C[ac.BIOS].to_numpy(float) - mu) / sd - zc
    return (sg * (f @ Vt[i]) - sc.mean()) / sc.std(ddof=0)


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
        fig.savefig(f"{FOLDER}/region_overview.{ext}", dpi=160, bbox_inches="tight")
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
        fig.savefig(f"{FOLDER}/region_sv_alleles.{ext}", dpi=160, bbox_inches="tight")
    plt.close(fig)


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
    overview(N, best, snp, sig, R, G, E)
    alleles_figure(sig, R, fid, car, cal, C)
    print(f"wrote {FOLDER}/region_overview.*, region_sv_alleles.*, region_svs.csv")


if __name__ == "__main__":
    main()
