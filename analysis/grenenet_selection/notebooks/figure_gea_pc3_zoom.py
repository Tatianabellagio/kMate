"""SV-event Manhattan on climate PC3 with one zoomed locus per chromosome above it, each joined to its peak by a grey wedge.
Zoom points are coloured by r2 with the zoomed SV event's carrier split (event = union of its member records). SVs, short variants and
SNPs each come from their own LFMM scan (tile_cr50_arch3v2, raw p); Bonferroni per class on this axis.
-> paper_figures/panel_figure_gea/manhattan_zoom_pc3.{pdf,png}. Numbers behind it are printed to stdout.
Run: KMATE_PANEL=arch3v2 python figure_gea_pc3_zoom.py   (compute node, env kmate)"""
import os, sys, importlib.util
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.colors as mcol
from matplotlib.patches import Polygon
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

G = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
FOLDER = f"{G}/genes/top_candidates/top_top_candidates/048_PKP3"
spec = importlib.util.spec_from_file_location("evidence_PKP3", f"{FOLDER}/evidence_PKP3.py")
E = importlib.util.module_from_spec(spec); spec.loader.exec_module(E)
PS, TH, lib = E.PS, E.TH, E.lib
assert lib.PANEL == "arch3v2", "run with KMATE_PANEL=arch3v2"
sys.path.insert(0, f"{lib.GEA}/genes/convergence/v2")
import units as UN  # noqa: E402

AXIS = "pc3"
CHROM_LEN = {"Chr1": 30427671, "Chr2": 19698289, "Chr3": 23459830, "Chr4": 18585056, "Chr5": 26975502}
OFF, _a = {}, 0
for _c, _l in CHROM_LEN.items(): OFF[_c] = _a; _a += _l
GENOME = _a
# (unit, half window in bp) per chromosome: the tallest SV event of the chromosome, except Chr2 (the SDC locus) and Chr4 (AOP, the paper's SV)
ZOOM = {"Chr1": (551046, 15000), "Chr2": (909052, 15000), "Chr3": (1295096, 15000), "Chr4": (1636923, 35000), "Chr5": (2116106, 15000)}
# the names the paper uses, and the only peaks named on the Manhattan besides the zoomed events
NAMES = {"AT4G03050": "AOP3", "AT4G03060": "AOP2", "AT4G03070": "AOP1", "AT2G17690": "SDC"}
HEAD = {1636923: ("AOP locus", {"AT4G03050", "AT4G03060", "AT4G03070"}, "AOP"), 909052: ("SDC locus", {"AT2G17680", "AT2G17690"}, "SDC locus")}
PEAKS = {"ARGAH1", "VTI13", "AT4G07390", "ERF094"}
C_HIT, C_LEAD, C_SHORT = "#C0272D", "#8E1B1F", E.C_SHORT
GREY = ("0.55", "0.75")
LD = mcol.LinearSegmentedColormap.from_list("ld_warm", ["#6F8197", "#A9A68A", "#E8B04A", "#D9622B", "#A50F15"])
NORM = mcol.Normalize(0, 1)
SMALL = 6        # exceptionally smaller than 7 pt: gene names in the tracks and the note under the figure


def load_symbols():
    """AGI -> symbol, from the candidate list and the audited folders; anything else keeps its AGI."""
    M = pd.read_csv(f"{lib.V2_LIST}/v2_candidate_list.csv", usecols=["gene", "symbol"], low_memory=False).dropna()
    M = M[M.symbol.astype(str).str.strip() != ""]
    out = dict(zip(M.gene, M.symbol))
    R = pd.read_csv(f"{lib.GEA}/genes/convergence/review_sheets/audit/gene_ranking.csv", usecols=["gene", "symbol"], low_memory=False).dropna()
    out.update(dict(zip(R.gene, R.symbol))); out.update(NAMES)
    return out


def gene_models():
    """TAIR10 genes and pseudogenes, without TE genes. lib.load_genes has protein-coding models only, so it lacks AOP2 (AT4G03060, a pseudogene in Col-0)."""
    g = pd.read_csv(lib.TAIR10_GENES_TE, sep="\t", header=None, comment="#", usecols=[0, 2, 3, 4, 6, 8], names=["chrom", "feat", "start", "end", "strand", "attr"])
    g = g[g.feat.isin(["gene", "pseudogene"]) & g.chrom.isin(list(CHROM_LEN))].copy()
    g["gene"] = g.attr.str.extract(r"ID=([^;]+)")
    return g[["chrom", "start", "end", "strand", "gene"]].drop_duplicates("gene").reset_index(drop=True)


def where(row, GN, SYM):
    """Variant location against gene models, strand aware, from the REF span of the event's representative record."""
    ch, a, b = row.chrom, int(row.pos), int(row.pos) + int(row.ref_len) - 1
    g = GN[GN.chrom == ch]
    ins = g[(g.start <= b) & (g.end >= a)]
    if len(ins):
        return f"in {', '.join(SYM.get(x, x) for x in ins.gene)}", list(ins.gene)
    d = np.minimum((g.start - b).abs(), (g.end - a).abs()); q = g.loc[d.idxmin()]
    up = (q.strand == "+" and q.start > b) or (q.strand == "-" and q.end < a)
    return f"{int(d.min()):,} bp {'upstream of' if up else 'past'} {SYM.get(q.gene, q.gene)}", [q.gene]


def split(unit):
    fo, cr, cl = UN.carrier_matrix([unit])
    fid = np.array([int(x) for x in fo])
    return set(fid[cr[:, 0]].tolist()), set(fid[cl[:, 0] & ~cr[:, 0]].tolist())


def zoom_data(row, half, sv, si):
    """Every tested variant in the window with r2 to this event. SNPs need a single SNP ALT allele for a defined r2 (else hollow)."""
    car, ref = split(row.unit); ch, pos = row.chrom, int(row.pos); lo, hi = pos - half, pos + half
    E.LDWIN = half + 2000
    T = E.ld_table(dict(chrom=ch, pos=pos), car, ref)
    sp = E.snp_p(AXIS, ch, lo, hi); U = E.uniq_snps(T)
    one = sp.index.isin(U.pos) & ~sp.index.duplicated(keep=False)
    S = U.set_index("pos").loc[sp.index[one], ["r2"]].assign(nlp=sp.values[one]).reset_index()
    H = pd.DataFrame(dict(pos=sp.index[~one], nlp=sp.values[~one]))
    a, b = sv[(sv.chrom == ch) & sv.pos.between(lo, hi)], si[(si.chrom == ch) & si.pos.between(lo, hi)]
    r2 = E.unit_r2(pd.concat([a.unit, b.unit]).unique(), car, ref)
    a, b = a.assign(r2=a.unit.map(r2).astype(float)), b.assign(r2=b.unit.map(r2).astype(float))
    return dict(S=S, hollow=H, sv=a[a.unit != row.unit], si=b, lo=lo, hi=hi, n_car=len(car), n_called=len(car) + len(ref))


def track(a, lo, hi, GN, ch, SYM, hit_genes):
    """Genes in the window, staggered on up to three rows so the names do not collide."""
    g = GN[(GN.chrom == ch) & (GN.end > lo) & (GN.start < hi)].sort_values("start")
    span = hi - lo; rows = [[], [], []]
    g = g.assign(rank=[0 if x in hit_genes else (1 if x in SYM and SYM[x] != x and not str(SYM[x]).startswith("AT") else 2) for x in g.gene]).sort_values(["rank", "start"])
    for q in g.itertuples():
        xa, xb = max(q.start, lo), min(q.end, hi); name = SYM.get(q.gene, q.gene)
        w = span * 0.055 * len(name); l, r = (xa + xb) / 2 - w / 2, (xa + xb) / 2 + w / 2
        k = next((i for i in range(3) if all(r < u or l > v for u, v in rows[i])), None) if l > lo - span * 0.03 and r < hi + span * 0.03 else None
        col = C_LEAD if q.gene in hit_genes else "0.5"
        y = 2 - (k if k is not None else 2)
        a.plot([xa, xb], [y, y], color=col, lw=2.2, solid_capstyle="butt")
        if k is not None and (q.rank < 2 or span < 40000):
            rows[k].append((l, r))
            a.text((xa + xb) / 2, y + 0.22, name, ha="center", va="bottom", fontsize=SMALL, color=col, fontstyle="italic", clip_on=False)
    a.set_xlim(lo, hi); a.set_ylim(-0.4, 2.9); a.axis("off")


def pan_zoom(a, row, d, bs, bn, bi):
    for nm, x, ms in (("S", d["S"], 5), ("si", d["si"], 5)):
        x = x.sort_values("r2", na_position="first")
        a.scatter(x.pos, x.nlp, s=3.5, c=[LD(NORM(v)) if np.isfinite(v) else "white" for v in x.r2], edgecolors="0.45", lw=0.15, zorder=2)
    a.scatter(d["hollow"].pos, d["hollow"].nlp, s=4, facecolors="white", edgecolors="0.6", lw=0.3, zorder=1)
    a.scatter(d["sv"].pos, d["sv"].nlp, s=17, marker="D", c=[LD(NORM(v)) if np.isfinite(v) else "white" for v in d["sv"].r2],
              edgecolors="0.25", lw=0.3, zorder=3)
    a.scatter([row.pos], [row.nlp], s=48, marker="D", color=C_LEAD, edgecolors="black", lw=0.5, zorder=5)
    a.axhline(bs, color=C_HIT, lw=PS.REF_LW, ls=(0, (3, 2)), zorder=0)
    a.axhline(bn, color="0.35", lw=PS.REF_LW, ls=(0, (1, 2)), zorder=0)
    a.axhline(bi, color=C_SHORT, lw=PS.REF_LW, ls=(0, (5, 2, 1, 2)), zorder=0)
    top = np.nanmax(np.r_[d["S"].nlp.to_numpy(), d["hollow"].nlp.to_numpy(), d["si"].nlp.to_numpy(), d["sv"].nlp.to_numpy(), [row.nlp], [bn]])
    a.set_xlim(d["lo"], d["hi"]); a.set_ylim(0, top * 1.1); a.yaxis.set_major_locator(MaxNLocator(nbins=4, integer=True))
    a.set_xticks([]); a.grid(axis="x", visible=False)
    bar = 10000 if d["hi"] - d["lo"] < 50000 else 20000
    x1 = d["hi"] - (d["hi"] - d["lo"]) * 0.03; yb = -0.07
    a.plot([x1 - bar, x1], [yb, yb], color="black", lw=PS.LW, transform=a.get_xaxis_transform(), clip_on=False)
    a.text(x1 - bar / 2, yb - 0.03, f"{bar // 1000} kb", transform=a.get_xaxis_transform(), ha="center", va="top")


def main():
    sv = pd.read_csv(f"{E.TILE}/lfmm_sv_gen9_{AXIS}.csv", usecols=["chrom", "pos", "ref_len", "alt_len", "pval", "unit"])
    si = pd.read_csv(f"{E.TILE}/lfmm_smallindel_gen9_{AXIS}.csv", usecols=["chrom", "pos", "ref_len", "alt_len", "pval", "unit"])
    snp_n = sum(1 for _ in open(f"{E.TILE}/lfmm_snp_gen9_{AXIS}.csv")) - 1
    for d in (sv, si): d["nlp"] = -np.log10(d.pval.clip(lower=1e-300))
    assert sv.unit.is_unique and si.unit.is_unique
    bs, bn, bi = -np.log10(0.05 / len(sv)), -np.log10(0.05 / snp_n), -np.log10(0.05 / len(si))
    sv["x"] = sv.chrom.map(OFF) + sv.pos
    hits = sv[sv.nlp >= bs]
    print(f"{AXIS}: {len(sv)} SV events tested, Bonferroni {bs:.2f}, {len(hits)} significant; {snp_n} SNPs, Bonferroni {bn:.2f}; {len(si)} short variants, Bonferroni {bi:.2f}")
    GN = gene_models(); SYM = load_symbols()
    assert (GN.gene == "AT4G03060").any()

    # peak names: the zoomed events plus every audited candidate whose own SV event is significant on this axis
    R = pd.read_csv(f"{lib.GEA}/genes/convergence/review_sheets/audit/gene_ranking.csv", usecols=["name", "symbol", "unit", "section"], low_memory=False).dropna(subset=["unit"])
    R["symbol"] = R.symbol.fillna(R.name.str.split("_", n=1).str[1]); R = R[R.section == "1_SV"]
    cand = dict(zip(R.unit.astype(int), R.symbol))
    rows = {ch: sv[sv.unit == u].iloc[0] for ch, (u, _) in ZOOM.items()}
    for ch, r in rows.items(): assert r.chrom == ch and r.nlp >= bs, (ch, r.unit)
    subt, label, hit_genes = {}, {}, {}
    for ch, r in rows.items():
        txt, g = where(r, GN, SYM); hit_genes[ch] = set(g)
        label[int(r.unit)] = cand.get(int(r.unit), SYM.get(g[0], g[0]))
        if int(r.unit) in HEAD:
            print(f"{ch}: nearest model by the coordinate rule: {txt}")
            txt, hit_genes[ch], label[int(r.unit)] = HEAD[int(r.unit)]
        kind = "insertion" if r.alt_len > r.ref_len else "deletion"
        subt[ch] = (f"{abs(int(r.alt_len) - int(r.ref_len)):,} bp {kind}", txt)
    for r in hits.itertuples():
        if cand.get(int(r.unit)) in PEAKS: label.setdefault(int(r.unit), cand[int(r.unit)])
    print("dossier SV candidates significant here:", sorted(cand[int(u)] for u in hits.unit if int(u) in cand))

    W, H = PS.FULL_W, 4.9
    with PS.style():
        fig = plt.figure(figsize=(W, H))
        ax_in = lambda x, y, w, h: fig.add_axes([x / W, y / H, w / W, h / H])
        XL, XR, GAP = 0.55, 0.03, 0.17
        PW = (W - XL - XR - 4 * GAP) / 5
        Ym, Hm = 0.56, 1.72
        Yz, Hz, Ht = 2.86, 0.98, 0.42      # zoom scatter bottom, its height, gene track height

        # wedges first, under everything
        m = ax_in(XL, Ym, W - XL - XR, Hm); m.patch.set_alpha(0)
        ymax = max(sv.nlp.max() * 1.25, bs)
        m.set_xlim(0, GENOME / 1e6); m.set_ylim(0, ymax)
        for i, ch in enumerate(CHROM_LEN):
            v = sv[(sv.chrom == ch) & (sv.nlp < bs)]
            m.scatter(v.x / 1e6, v.nlp, s=1.6, c=GREY[i % 2], lw=0, rasterized=True, zorder=2)
        m.scatter(hits.x / 1e6, hits.nlp, s=6, c=C_HIT, lw=0, zorder=3)
        m.axhline(bs, color=C_HIT, lw=PS.REF_LW, ls=(0, (3, 2)), zorder=1)
        m.set_xticks([(OFF[c] + CHROM_LEN[c] / 2) / 1e6 for c in CHROM_LEN]); m.set_xticklabels([f"Chr {c[3:]}" for c in CHROM_LEN])
        m.tick_params(axis="x", length=0); m.grid(False)
        for c in list(CHROM_LEN)[1:]: m.axvline(OFF[c] / 1e6, color="0.9", lw=PS.THIN, zorder=0)
        m.set_ylabel("–log10 $p$ (LFMM, SV events)")
        m.text(0.005, 0.97, "climate PC3", transform=m.transAxes, va="top", ha="left")

        # peak names: start above the red points under the name, then rise until clear of the names already placed
        lab = sv[sv.unit.isin(label)].sort_values("nlp", ascending=False)
        placed, CHAR, LINE = [], 0.95, 0.82         # one 6 pt character in Mb on this axis; one text line in -log10 p
        for r in lab.itertuples():
            xm_, half_ = r.x / 1e6, CHAR * len(label[int(r.unit)]) / 2
            lead = int(r.unit) in {int(rows[c].unit) for c in rows}
            near = hits[((hits.x / 1e6 - xm_).abs() < half_ + 0.5)].nlp.max()
            yl = max(r.nlp, near) + 0.3
            while any(abs(xm_ - x_) < half_ + h_ + 0.6 and abs(yl - y_) < LINE for x_, h_, y_ in placed): yl += 0.2
            placed.append((xm_, half_, yl))
            m.plot([r.x / 1e6] * 2, [r.nlp + 0.1, yl], color="0.6", lw=PS.THIN, zorder=2)
            m.text(r.x / 1e6, yl, label[int(r.unit)], ha="center", va="bottom", fontsize=SMALL, fontstyle="italic",
                   color=C_LEAD if lead else "0.3", fontweight="bold" if lead else "normal", zorder=6)

        data = {}
        for j, (ch, (u, half)) in enumerate(ZOOM.items()):
            r = rows[ch]; x0 = XL + j * (PW + GAP)
            data[ch] = d = zoom_data(r, half, sv, si)
            # the wedge joins this panel's foot to its peak on the Manhattan
            px, py = m.transData.transform(((OFF[ch] + r.pos) / 1e6, r.nlp))
            p = fig.transFigure.inverted().transform((px, py))
            base = (x0 / W, (Yz - 0.2) / H), ((x0 + PW) / W, (Yz - 0.2) / H)
            fig.add_artist(Polygon([base[0], base[1], p], closed=True, facecolor="0.92", edgecolor="none", transform=fig.transFigure, zorder=-5))

            a = ax_in(x0, Yz, PW, Hz); pan_zoom(a, r, d, bs, bn, bi)
            if j == 0: a.set_ylabel("GrENE-net GEA\n–log10 $p$ (LFMM)")
            track(ax_in(x0, Yz + Hz + 0.02, PW, Ht), d["lo"], d["hi"], GN, ch, SYM, hit_genes[ch])
            ytop = Yz + Hz + Ht + 0.06
            fig.text(x0 / W, (ytop + 0.27) / H, f"Chr{ch[3:]}:{r.pos / 1e6:.2f} Mb", ha="left", va="bottom", fontweight="bold")
            fig.text(x0 / W, (ytop + 0.135) / H, subt[ch][0], ha="left", va="bottom", fontsize=SMALL, color="0.25")
            fig.text(x0 / W, ytop / H, f"{subt[ch][1]}", ha="left", va="bottom", fontsize=SMALL, color="0.25")
            print(f"{ch} unit {int(r.unit)} pos {int(r.pos)} nlp {r.nlp:.2f} {subt[ch][0]}, {subt[ch][1]} | carriers {d['n_car']}/{d['n_called']} | "
                  f"window SNPs {len(d['S'])} (hollow {len(d['hollow'])}), short {len(d['si'])}, other SV {len(d['sv'])} | max other nlp SNP "
                  f"{d['S'].nlp.max() if len(d['S']) else float('nan'):.2f} short {d['si'].nlp.max() if len(d['si']) else float('nan'):.2f}")

        # r2 scale and the symbols, in the left margin beside the first zoom headers
        cax = ax_in(0.08, Yz + Hz + 0.12, 0.08, 0.46)
        cb = fig.colorbar(plt.cm.ScalarMappable(cmap=LD, norm=NORM), cax=cax, ticks=[0, 0.5, 1]); cb.outline.set_linewidth(PS.THIN)
        cb.ax.tick_params(length=1.5, pad=1.5); fig.text(0.08 / W, (Yz + Hz + 0.61) / H, "r²", ha="left", va="bottom")
        hdl = [Line2D([], [], ls="", marker="D", ms=4.2, mfc=C_LEAD, mec="black", mew=0.4, label="SV event zoomed"),
               Line2D([], [], ls="", marker="D", ms=3, mfc="0.75", mec="0.25", mew=0.3, label="other SV event"),
               Line2D([], [], ls="", marker="o", ms=2.3, mfc="0.75", mec="0.45", mew=0.2, label="SNP or short variant"),
               Line2D([], [], ls="", marker="o", ms=2.3, mfc="white", mec="0.6", mew=0.3, label="SNP, r² undefined"),
               Line2D([], [], color=C_HIT, lw=PS.REF_LW, ls=(0, (3, 2)), label="Bonferroni, SV events"),
               Line2D([], [], color=C_SHORT, lw=PS.REF_LW, ls=(0, (5, 2, 1, 2)), label="Bonferroni, short variants"),
               Line2D([], [], color="0.35", lw=PS.REF_LW, ls=(0, (1, 2)), label="Bonferroni, SNPs")]
        fig.legend(handles=hdl, loc="lower center", bbox_to_anchor=(0.5, -0.004), ncol=4, frameon=False, handletextpad=0.3, columnspacing=1.1)
        PS.save(fig, "panel_figure_gea", "manhattan_zoom_pc3", tight=False)
        plt.close(fig)
    print("labels:", sorted(label.values()))


if __name__ == "__main__":
    main()
