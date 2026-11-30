"""SV-event Manhattan on climate PC1 (fork of figure_gea_pc3_zoom.py) with one zoomed locus per chromosome above it, each joined to its peak by a grey wedge.
Zoom points are coloured by r2 with the zoomed SV event's carrier split (event = union of its member records). SVs, short variants and
SNPs each come from their own LFMM scan (tile_cr50_arch3v2, raw p); Bonferroni per class on this axis.
-> paper_figures/panel_figure_gea/manhattan_zoom_pc1.{pdf,png}. Numbers behind it are printed to stdout.
Run: KMATE_PANEL=arch3v2 python figure_gea_pc1_zoom.py   (compute node, env kmate)"""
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

AXIS = "pc1"
CHROM_LEN = {"Chr1": 30427671, "Chr2": 19698289, "Chr3": 23459830, "Chr4": 18585056, "Chr5": 26975502}
OFF, _a = {}, 0
for _c, _l in CHROM_LEN.items(): OFF[_c] = _a; _a += _l
GENOME = _a
# (unit, half window in bp), in genome order: SV events significant on PC1 that sit upstream of or inside a named gene, recognisable names first.
# Chr2 and Chr4 have none that qualify (NAI1, ADM: past the gene; AT4G13445: a tRNA), so this is not one zoom per chromosome.
ZOOM = {"AGL100": (559877, 15000), "PKP3": (556065, 15000), "AT1G52180": (552990, 15000), "PLDZETA1": (1285861, 15000), "PGIP1": (2108000, 15000)}
# the names the paper uses, and the only peaks named on the Manhattan besides the zoomed events
NAMES = {"AT4G03050": "AOP3", "AT4G03060": "AOP2", "AT4G03070": "AOP1", "AT2G17690": "SDC"}
HEAD = {2108000: ("258 bp upstream of PGIP1", {"AT5G06860"}, "PGIP1"),   # the nearest model by coordinates is the antisense RNA AT5G06865, which overlaps PGIP1
        559877: ("605 bp upstream of AGL100", {"AT1G17310"}, "AGL100")}   # divergent pair: also 264 bp upstream of AT1G17330
PEAKS = {}   # named below by unit
EXTRA_PEAKS = {909864: "CIPK3"}   # CIPK3 sits just under the line on this axis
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
    out.update(dict(zip(R.gene, R.symbol)))
    import gzip, re
    with gzip.open(f"{lib.GEA}/r2_gea_nonsnp/phase1_replication/results/cache/tair.gaf.gz", "rt") as f:      # names a reader may recognise; never a locus or BAC-clone id
        for line in f:
            if line.startswith("!"): continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 11 or not re.fullmatch(r"AT[1-5]G\d{5}", c[1].upper()) and not re.search(r"AT[1-5]G\d{5}", c[10].upper()): continue
            m_ = re.search(r"AT[1-5]G\d{5}", (c[1] + "|" + c[10]).upper())
            if m_ and re.fullmatch(r"[A-Z][A-Za-z]{1,7}\d{0,3}[A-Z]?(-\d+)?", c[2]) and not c[2].upper().startswith("AT") and m_.group(0) not in out: out[m_.group(0)] = c[2]
    out.update(NAMES)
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
    x0_, x1_ = int(row.pos), int(row.pos) + int(row.ref_len) - 1; pad = max(0, (d["hi"] - d["lo"]) * 0.018 - (x1_ - x0_)) / 2
    a.axvspan(x0_ - pad, x1_ + pad, color=C_HIT, alpha=0.12, lw=0, zorder=0)
    a.text(x0_ - pad, -0.07, f"Chr{row.chrom[3:]}:{row.pos / 1e6:.2f} Mb", transform=a.get_xaxis_transform(), ha="right", va="center", fontsize=SMALL, color="0.25")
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

    # peak names: the zoomed events plus every audited candidate whose own SV event is significant on this axis
    R = pd.read_csv(f"{lib.GEA}/genes/convergence/review_sheets/audit/gene_ranking.csv", usecols=["name", "symbol", "unit", "section"], low_memory=False).dropna(subset=["unit"])
    R["symbol"] = R.symbol.fillna(R.name.str.split("_", n=1).str[1]); R = R[R.section == "1_SV"]
    cand = dict(zip(R.unit.astype(int), R.symbol))
    rows = {ch: sv[sv.unit == u].iloc[0] for ch, (u, _) in ZOOM.items()}
    for ch, r in rows.items(): assert r.nlp >= bs, (ch, r.unit)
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
    label.update(EXTRA_PEAKS)
    print("dossier SV candidates significant here:", sorted(cand[int(u)] for u in hits.unit if int(u) in cand))

    W, H = PS.FULL_W, 4.80                 # 0.16 in above the r2 scale for the panel letter A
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
        m.text(0.005, 0.97, "climate PC1", transform=m.transAxes, va="top", ha="left")

        # peak names: start above the red points under the name, then rise until clear of the names already placed
        lab = sv[sv.unit.isin(label)].sort_values("nlp", ascending=False)
        placed, CHAR, LINE = [], 0.95, 0.82         # one 6 pt character in Mb on this axis; one text line in -log10 p
        for r in lab.itertuples():
            xm_, half_ = r.x / 1e6, CHAR * len(label[int(r.unit)]) / 2
            lead = int(r.unit) in {int(rows[c].unit) for c in rows}
            near = hits[((hits.x / 1e6 - xm_).abs() < half_ + 0.5)].nlp.max()
            yl = np.nanmax([r.nlp, near]) + 0.3
            while any(abs(xm_ - x_) < half_ + h_ + 0.6 and abs(yl - y_) < LINE for x_, h_, y_ in placed): yl += 0.2
            placed.append((xm_, half_, yl))
            m.plot([r.x / 1e6] * 2, [r.nlp + 0.1, yl], color="0.6", lw=PS.THIN, zorder=2)
            m.text(r.x / 1e6, yl, label[int(r.unit)], ha="center", va="bottom", fontsize=SMALL, fontstyle="italic",
                   color=C_LEAD if lead else "0.3", zorder=6)   # zoomed events by colour only (no bold, project rule)

        data = {}
        for j, (ch, (u, half)) in enumerate(ZOOM.items()):
            r = rows[ch]; x0 = XL + j * (PW + GAP)
            data[ch] = d = zoom_data(r, half, sv, si)
            # the wedge joins this panel's foot to its peak on the Manhattan
            px, py = m.transData.transform(((OFF[r.chrom] + r.pos) / 1e6, r.nlp))
            p = fig.transFigure.inverted().transform((px, py))
            base = (x0 / W, (Yz - 0.2) / H), ((x0 + PW) / W, (Yz - 0.2) / H)
            fig.add_artist(Polygon([base[0], base[1], p], closed=True, facecolor="0.92", edgecolor="none", transform=fig.transFigure, zorder=-5))

            a = ax_in(x0, Yz, PW, Hz); pan_zoom(a, r, d, bs, bn, bi)
            if j == 0: a.set_ylabel("GrENE-net GEA\n–log10 $p$ (LFMM)")
            track(ax_in(x0, Yz + Hz + 0.02, PW, Ht), d["lo"], d["hi"], GN, r.chrom, SYM, hit_genes[ch])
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
        PS.letter(fig, 0.0, 0.02, "A")                                       # zooms; letters in inches from the top-left
        PS.letter(fig, 0.0, H - (Ym + Hm) - 0.02, "B")                      # the Manhattan
        PS.save(fig, "panel_figure_gea", "manhattan_zoom_pc1", tight=False)
        plt.close(fig)
    print("labels:", sorted(label.values()))



def options(out):
    """Every PC1 SV hit (one per 30 kb locus) plus CIPK3: a table and one contact sheet, to choose the zooms from. Draft, not a paper figure."""
    sv = pd.read_csv(f"{E.TILE}/lfmm_sv_gen9_{AXIS}.csv", usecols=["chrom", "pos", "ref_len", "alt_len", "pval", "unit"])
    si = pd.read_csv(f"{E.TILE}/lfmm_smallindel_gen9_{AXIS}.csv", usecols=["chrom", "pos", "ref_len", "alt_len", "pval", "unit"])
    snp_n = sum(1 for _ in open(f"{E.TILE}/lfmm_snp_gen9_{AXIS}.csv")) - 1
    for d in (sv, si): d["nlp"] = -np.log10(d.pval.clip(lower=1e-300))
    bs, bn, bi = -np.log10(0.05 / len(sv)), -np.log10(0.05 / snp_n), -np.log10(0.05 / len(si))
    GN = gene_models(); SYM = load_symbols()
    U = np.load(f"{lib.EVENT_GEA}/nonsnp_gen9_dp.npy", mmap_mode="r"); Un = pd.read_csv(f"{lib.EVENT_GEA}/nonsnp_gen9_units.csv"); col = pd.Series(Un.index, index=Un.unit)
    Pm = pd.read_csv(f"{lib.GEA_CLASS_MATRICES}/gen9.pools.csv")
    assert not Pm.site.isin(lib.EXCLUDED_SITES).any()
    hits = sv[sv.nlp >= bs].sort_values("nlp", ascending=False)
    keep = []
    for r in hits.itertuples():
        same = [k for k in keep if k.chrom == r.chrom and abs(k.pos - r.pos) < 30000]
        if not same: keep.append(r)
    extra = sv[sv.unit == 909864].iloc[0]
    rows = [sv[sv.unit == k.unit].iloc[0] for k in keep] + [extra]
    rows.sort(key=lambda q: (q.chrom, q.pos))
    ov = {2108000: ("258 bp upstream of PGIP1", "AT5G06860"), 559877: ("605 bp upstream of AGL100", "AT1G17310")}
    T = []
    n = len(rows); ncol = 4; nrow = int(np.ceil(n / ncol)); W, PH = PS.FULL_W, 1.72; H = nrow * PH + 0.35
    with PS.style():
        fig = plt.figure(figsize=(W, H))
        ax_in = lambda x, y, w, h: fig.add_axes([x / W, y / H, w / W, h / H])
        PW = (W - 0.45 - 3 * 0.2) / ncol
        for i, r in enumerate(rows):
            d = zoom_data(r, 15000, sv, si); txt, g = where(r, GN, SYM); g0 = g[0]
            if int(r.unit) in ov: txt, g0 = ov[int(r.unit)]; g = [g0]
            x = pd.DataFrame(dict(x=np.asarray(U[:, col[r.unit]], float), a=Pm[AXIS].to_numpy(), site=Pm.site.to_numpy())).groupby("site").agg(x=("x", "mean"), a=("a", "first"))
            rg = abs(np.corrcoef(x.x, x.a)[0, 1]); loo = min(abs(np.corrcoef(x.x.drop(s), x.a.drop(s))[0, 1]) for s in x.index)
            S = d["S"]; b = float(S.r2.max()) if len(S) else np.nan
            lk = "linked" if b >= 0.8 else ("partly" if b >= 0.5 else "not linked")
            kind = "insertion" if r.alt_len > r.ref_len else "deletion"
            T.append(dict(gene=SYM.get(g0, g0), agi=g0, chrom=r.chrom, pos=int(r.pos), variant=f"{abs(int(r.alt_len) - int(r.ref_len)):,} bp {kind}", where=txt, nlp=round(r.nlp, 2), r_pc1=round(rg, 2), r_loo=round(loo, 2),
                          carriers=d["n_car"], called=d["n_called"], best_snp_r2=round(b, 2), snps_r2_08=int((S.r2 >= 0.8).sum()), snp_link=lk, max_snp_nlp=round(float(S.nlp.max()), 2) if len(S) else np.nan,
                          snps_above_snp_bonf=int((S.nlp >= bn).sum()), unit=int(r.unit)))
            c, rw = i % ncol, nrow - 1 - i // ncol
            x0, y0 = 0.45 + c * (PW + 0.2), 0.42 + rw * PH
            a = ax_in(x0, y0, PW, 0.72); pan_zoom(a, r, d, bs, bn, bi)
            track(ax_in(x0, y0 + 0.74, PW, 0.34), d["lo"], d["hi"], GN, r.chrom, SYM, set(g))
            fig.text(x0 / W, (y0 + 1.1) / H, f"{i + 1}. {SYM.get(g0, g0)}, {txt}; SNP r2 {b:.2f}", ha="left", va="bottom", fontsize=SMALL, color="0.15")
        fig.savefig(f"{out}/pc1_zoom_options.png", dpi=250); fig.savefig(f"{out}/pc1_zoom_options.pdf"); plt.close(fig)
    R = pd.DataFrame(T); R.to_csv(f"{out}/pc1_zoom_options.csv", index=False)
    pd.set_option("display.width", 220); pd.set_option("display.max_colwidth", 40); pd.set_option("display.max_rows", 40)
    print(R.drop(columns=["unit", "agi"]).to_string())


if __name__ == "__main__":
    options(sys.argv[2]) if len(sys.argv) > 2 and sys.argv[1] == "options" else main()
