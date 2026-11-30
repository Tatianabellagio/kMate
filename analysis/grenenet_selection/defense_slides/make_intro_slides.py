"""Chapter 3 defense slides, introduction: how much standing variation SNP scans miss (intro_missing_{1,2,3}: sequence
changed, SVs without a SNP proxy among the Chapter 2 SNPs, genes with an SV in or next to them) and variant_numbers.
With --cmt1 it also draws the single-locus build below (kept, not used in the talk):
The locus is CMT1 (AT1G80740), where 16 of the 231 founders (9 of the 78 long-read) carry a 4.7 kb Copia retrotransposon inside the coding sequence (SV event
Chr1|2161421, a TE-content coding SV of the burden model). Everything is drawn from the founder panel VCF (lib.panel_vcf),
long-read founders only, so the slides show exactly the variation kMate tracks.
Run on a compute node, env basic (bcftools from env kmate):
    python defense_slides/make_intro_slides.py
Frames (defense_slides/intro/):
  intro_snp_table      the SNP view: Col-0 + 8 founders x 24 SNPs of the window, letters (grey = as Col-0)
  intro_haplotypes     the same founders and window as haplotypes: bars in pangenome coordinates (Col-0 + every insertion
                       carried by a shown founder); insertions as blocks (TE content coloured), absent sequence as a thin
                       line, SNPs / short indels as ticks; CMT1 model on top
  intro_graph_{1,2}    the same window as a pangenome graph: 1 the graph (Col-0 backbone, insertion nodes, SNP bubbles);
                       2 + each founder's path through it
  variant_numbers      genome-wide: number of variants vs sequence changed, SNPs / short variants (records) / SV events
                       (classes by lib.is_sv: SV = length change > 50 bp; SV sequence without double counting)
"""
import os
import subprocess
import sys

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle, PathPatch
from matplotlib.path import Path

__file__ = os.path.abspath(__file__)
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.dirname(os.path.dirname(__file__)))
import lib  # noqa: E402
import slide_style as S  # noqa: E402

TOPIC = "intro"
BCF = "/global/home/users/tbellg/miniforge3/envs/kmate/bin/bcftools"
CHROM, W0, W1 = "Chr1", 30341000, 30350500                 # CMT1 (30,342,394-30,347,048, + strand) and flanks
GENE, SYMBOL = "AT1G80740", "CMT1"
EVENT_POS = 30345513                                       # the 4.7 kb Copia insertion (event Chr1|2161421)
N_SHOW = 4                                                 # carriers and non-carriers shown
LONGREAD = f"{S.G}/r3_persite_gwas/results/sv_snp_ld_v2/longread_founders_78.txt"
NAMES = "/global/scratch/users/tbellg/gea_grene-net/key_files/atlas_phenotype_matrix_withid.csv"
TE_COL, SV_COL, SNP_COL, BAR = "#A0582A", "#6f8fb0", "#333333", "#d9d9d9"
BASE = {"A": "#2E8B57", "C": "#2F6DB5", "G": "#D08C1F", "T": "#C0392B"}


# ---------------------------------------------------------------- data
def read_window():
    vcf = lib.panel_vcf(CHROM)
    samples = subprocess.run([BCF, "query", "-l", vcf], capture_output=True, text=True, check=True).stdout.split()
    out = subprocess.run([BCF, "query", "-r", f"{CHROM}:{W0}-{W1}", "-f", "%POS\t%REF\t%ALT[\t%GT]\n", vcf],
                         capture_output=True, text=True, check=True).stdout
    rows = [l.split("\t") for l in out.strip().split("\n")]
    meta = pd.DataFrame([r[:3] for r in rows], columns=["pos", "ref", "alt"]); meta["pos"] = meta.pos.astype(int)
    gt = pd.DataFrame([r[3:] for r in rows], columns=samples)
    lr, la = meta.ref.str.len(), meta.alt.str.len()
    meta["ins"] = la - lr                                  # > 0 insertion, < 0 deletion (bp)
    meta["cls"] = np.where((lr == 1) & (la == 1), "snp",   # the project's rule (lib.is_sv): SV = length change > 50 bp
                           np.where(meta.ins.abs() > lib.SV_MIN_BP, "sv", "short"))
    return meta, gt


def pick_founders(meta, gt):
    lr = set(open(LONGREAD).read().split())
    nm = pd.read_csv(NAMES, usecols=["id", "name"]).astype({"id": str}).set_index("id").name
    cols = [c for c in gt.columns if c in lr]
    ev = meta.index[(meta.pos == EVENT_POS) & (meta.cls == "sv") & (meta.ins > 4000)]
    carrier = (gt.loc[ev, cols] == "1").any(axis=0)
    miss = (gt[cols] == ".").sum(axis=0)
    named = pd.Series([c in nm.index for c in cols], index=cols)
    order = lambda m: miss[m & named].sort_values(kind="stable").index.tolist()   # fewest missing calls, named first
    car, non = order(carrier)[:N_SHOW], order(~carrier)[:N_SHOW]
    assert len(car) == N_SHOW and len(non) == N_SHOW, "not enough long-read carriers / non-carriers with names"
    show = car + non
    print(f"  long-read carriers of the insertion: {int(carrier.sum())} of {len(cols)}")
    for f in show:
        print(f"    {f:>6} {nm.get(f, '?'):<12} carrier={bool(carrier[f])} missing calls in window={int(miss[f])}")
    return show, {f: nm.get(f, f) for f in show}, {f: bool(carrier[f]) for f in show}


def gene_model():
    g = lib.gene_models()
    g = g[(g.chrom == CHROM) & g.attr.str.contains(f"Parent={GENE}.1") & g.feat.isin(["CDS", "five_prime_UTR",
                                                                                          "three_prime_UTR"])]
    return g[["feat", "start", "end"]].sort_values("start")


def sv_content():
    """TE content of each SV event in the window (the event tables, by event position)."""
    cat = pd.read_csv(f"{lib.SV_ADAPTIVE}/sv_event_catalog.csv", usecols=["chrom", "pos", "kind", "size_bp", "key"])
    cl = pd.read_csv(f"{lib.SV_ADAPTIVE}/sv_event_classes.csv", usecols=["key", "te", "te_superfamily", "te_family"])
    c = cat[(cat.chrom == CHROM) & cat.pos.between(W0, W1)].merge(cl, on="key", how="left")
    print("  SV events in the window:\n" + c.to_string(index=False))
    return c


# ---------------------------------------------------------------- per-founder alleles
def founder_alleles(meta, gt, f):
    """{record index: allele} for founder f: 1 alt, 0 ref, -1 missing."""
    return gt[f].map({"1": 1, "0": 0}).fillna(-1).astype(int)


def coords(meta, gt, show):
    """pangenome coordinate: Col-0 position + every insertion carried by a shown founder (largest allele per site)."""
    sv = meta[(meta.cls == "sv") & (meta.ins > 0)]
    carried = (gt.loc[sv.index, show] == "1").any(axis=1)
    sites = sv[carried].groupby("pos").ins.max()
    def g(x):
        return x - W0 + sites[sites.index < x].sum()
    return sites, g


# ---------------------------------------------------------------- frames
def snp_table(meta, gt, show, names, car):
    snp = meta[meta.cls == "snp"]
    a = gt.loc[snp.index, show]
    poly = (a == "1").any(axis=1) & (a == "0").any(axis=1) & ~(a == ".").any(axis=1)
    cand = snp[poly & snp.pos.between(W0 + 800, W1 - 800)]
    pick = cand.iloc[np.linspace(0, len(cand) - 1, 24).round().astype(int)]
    fig = S.frame()
    x0, x1, y0, dy = 0.24, 0.94, 0.78, 0.072
    dx = (x1 - x0) / len(pick)
    rows = [("Col-0 (reference)", None)] + [(names[f], f) for f in show]
    for i, (lab, f) in enumerate(rows):
        y = y0 - i * dy - (0.02 if i else 0)
        fig.text(x0 - 0.02, y, lab, ha="right", va="center", fontsize=17, color=S.TXT,
                 weight="bold" if f is None else "normal")
        for j, (k, r) in enumerate(pick.iterrows()):
            if f is None: b, col = r.ref, S.TXT
            else:
                alt = gt.at[k, f] == "1"; b = r.alt if alt else r.ref
                col = BASE[b] if alt else "#b5b5b5"
            fig.text(x0 + (j + 0.5) * dx, y, b, ha="center", va="center", fontsize=20, color=col,
                     family="DejaVu Sans Mono", weight="bold" if (f is not None and gt.at[k, f] == "1") else "normal")
    fig.add_artist(plt.Line2D([x0, x1], [y0 - 0.5 * dy - 0.01] * 2, color=S.LIGHT, lw=1, transform=fig.transFigure))
    fig.text(x0, y0 + 0.07, f"{len(pick)} of the SNPs in and around {SYMBOL} ({CHROM}: {pick.pos.min() / 1e6:.3f}–"
             f"{pick.pos.max() / 1e6:.3f} Mb)", fontsize=15, color=S.GRAY)
    S.save(fig, TOPIC, "intro_snp_table")
    return pick


def draw_gene(a, g, gm, y, sites, h=0.5):
    """gene model in pangenome coordinates: features are cut at insertion sites (Col-0 has no sequence there), and the
    insertion gap is bridged by a dashed line, so the TE does not read as part of an exon or intron"""
    lo, hi = gm.start.min(), gm.end.max()
    inside = [p for p in sites.index if lo < p < hi]
    cuts = [lo] + inside + [hi]
    for s_, e_ in zip(cuts[:-1], cuts[1:]):                # intron line, Col-0 sequence only
        a.plot([g(s_) + (sites.get(s_, 0) if s_ in inside else 0), g(e_)], [y, y], color=S.TXT, lw=1.2, zorder=2)
    for p in inside:
        a.plot([g(p), g(p) + sites[p]], [y, y], color=S.GRAY, lw=1.2, ls=(0, (2, 2)), zorder=2)
    for r in gm.itertuples():
        cds = r.feat == "CDS"; hh = h if cds else h * 0.55
        pieces = [r.start] + [p for p in inside if r.start <= p < r.end] + [r.end]
        for s_, e_ in zip(pieces[:-1], pieces[1:]):
            x0 = g(s_) + (sites.get(s_, 0) if s_ in inside and s_ != r.start else 0)
            x1 = g(e_) if e_ == r.end else g(e_) + 1
            a.add_patch(Rectangle((x0, y - hh / 2), x1 - x0, hh, color="#3F6B35" if cds else "#9bbf8f", lw=0, zorder=3))
    a.annotate("", (g(hi) + 120, y), (g(hi) - 400, y), arrowprops=dict(arrowstyle="-|>", color=S.TXT, lw=1.2))
    a.text(g(lo), y + 0.55, f"{SYMBOL}  ({GENE})", fontsize=15, ha="left", va="bottom", style="italic")


def haplotypes(meta, gt, show, names, car, sites, g, gm, cont, pick):
    fig = S.frame(); a = fig.add_axes([0.17, 0.1, 0.8, 0.72])
    rows = [("Col-0 (reference)", None)] + [(names[f], f) for f in show]
    ny = len(rows); L = g(W1)
    te_at = {int(r.pos): bool(r.te) for r in cont.itertuples()}
    for i, (lab, f) in enumerate(rows):
        y = ny - 1 - i - (0.3 if i else 0)
        a.text(-150, y, lab, ha="right", va="center", fontsize=16, weight="bold" if f is None else "normal")
        al = None if f is None else founder_alleles(meta, gt, f)
        # Col-0 sequence: bar, interrupted at each insertion site (gap = sequence this genome lacks)
        edges = [W0] + list(sites.index) + [W1]
        for s, e in zip(edges[:-1], edges[1:]):
            a.add_patch(Rectangle((g(s) + (sites.get(s, 0) if s in sites.index else 0), y - 0.18),
                                  g(e) - g(s) - (sites.get(s, 0) if s in sites.index else 0), 0.36, color=BAR, lw=0))
        for p, mx in sites.items():                        # insertion slot: carried block or thin line
            recs = meta.index[(meta.pos == p) & (meta.cls == "sv") & (meta.ins > 0)]
            ln = 0 if f is None else max([meta.at[k, "ins"] for k in recs if al[k] == 1], default=0)
            x = g(p)
            a.plot([x, x + mx], [y, y], color="#9a9a9a", lw=1, zorder=1)
            if ln:
                a.add_patch(Rectangle((x, y - 0.24), ln, 0.48, color=TE_COL if te_at.get(p, False) else SV_COL,
                                      lw=0, zorder=3))
        if f is not None:                                  # deletions: Col-0 sequence absent -> white over the bar
            dl = meta[(meta.cls != "snp") & (meta.ins < 0)]
            for k, r in dl.iterrows():
                if al[k] == 1 and -r.ins >= 10:
                    a.add_patch(Rectangle((g(r.pos + 1), y - 0.2), -r.ins, 0.4, color="white", lw=0, zorder=2))
            sm = meta[(meta.cls != "sv")]
            xs = [g(r.pos) for k, r in sm.iterrows() if al[k] == 1]
            a.vlines(xs, y - 0.18, y + 0.18, color=SNP_COL, lw=0.6, zorder=4)
    draw_gene(a, g, gm, ny + 0.35, sites)
    xi = g(EVENT_POS); mx = sites[EVENT_POS]; yc = ny - 2.3
    a.text(xi + mx / 2, yc, f"{mx / 1e3:.1f} kb Copia retrotransposon", ha="center", va="center", fontsize=14,
           color="white", zorder=5)
    a.set_xlim(-50, L + 50); a.set_ylim(-1.2, ny + 1.4); a.axis("off")
    sb = 1000; a.plot([L - sb, L], [-0.9, -0.9], color=S.TXT, lw=2); a.text(L - sb / 2, -1.05, "1 kb", ha="center",
                                                                           va="top", fontsize=13)
    fig.text(0.17, 0.05, "│ SNP or short indel (differs from Col-0)", fontsize=13, color=SNP_COL)
    fig.text(0.42, 0.05, "■ transposon insertion", fontsize=13, color=TE_COL)
    fig.text(0.58, 0.05, "■ other insertion", fontsize=13, color=SV_COL)
    fig.text(0.72, 0.05, "— sequence absent", fontsize=13, color="#9a9a9a")
    S.save(fig, TOPIC, "intro_haplotypes")


def graph(meta, gt, show, names, car, sites, g, gm, cont, paths):
    """tube map: grey nodes = Col-0 sequence between insertion sites, coloured node = inserted sequence, open circles = SNP /
    short-indel bubbles; 2 adds each founder's path (a bundle through the backbone, carriers detouring through the node)"""
    fig = S.frame(); a = fig.add_axes([0.04, 0.12, 0.93, 0.72])
    L = g(W1); te_at = {int(r.pos): bool(r.te) for r in cont.itertuples()}
    n = len(show); step = 0.16; half = (n - 1) * step / 2 + 0.25
    TOP = 2.4
    snp = meta[(meta.cls != "sv")]
    poly = snp[(gt.loc[snp.index, show] == "1").any(axis=1)]
    edges = [W0] + list(sites.index) + [W1]
    for s_, e_ in zip(edges[:-1], edges[1:]):
        xs = g(s_) + (sites.get(s_, 0) if s_ in sites.index else 0)
        a.add_patch(FancyBboxPatch((xs + 30, -half), g(e_) - xs - 60, 2 * half, boxstyle="round,pad=0,rounding_size=0.25",
                                   mutation_aspect=1 / 500, color="#d4d4d4", lw=0, zorder=1))
    for p_, mx in sites.items():
        x = g(p_); col = TE_COL if te_at.get(p_, False) else SV_COL
        ncar = sum(any(meta.at[k, "ins"] > 0 and founder_alleles(meta, gt, f)[k] == 1 for k in
                       meta.index[(meta.pos == p_) & (meta.cls == "sv")]) for f in show)
        hh = max(ncar, 1) * step / 2 + 0.25
        a.add_patch(FancyBboxPatch((x + 60, TOP - hh), mx - 120, 2 * hh, boxstyle="round,pad=0,rounding_size=0.25",
                                   mutation_aspect=1 / 500, color=col, alpha=0.35 if paths else 0.9, lw=0, zorder=1))
        if not paths:                                      # edges into and out of the node, and the reference edge
            for (x0, y0, x1, y1) in ((x - 30, 0, x + 60, TOP), (x + mx - 60, TOP, x + mx + 30, 0)):
                a.add_patch(PathPatch(Path([(x0, y0), ((x0 + x1) / 2, y0), ((x0 + x1) / 2, y1), (x1, y1)],
                                           [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4]), fc="none",
                                      ec="#7a7a7a", lw=1.5, zorder=2))
            a.plot([x - 30, x + mx + 30], [0, 0], color="#7a7a7a", lw=1.5, zorder=2)
    a.scatter([g(p_) for p_ in poly.pos], np.zeros(len(poly)), s=16, marker="o", facecolor="white",
              edgecolor="#555555", lw=0.8, zorder=3 if not paths else 5)
    if paths:
        pal = plt.cm.tab10(np.arange(n))
        for i, f in enumerate(show):
            al = founder_alleles(meta, gt, f); y0 = half - 0.25 - i * step
            xs, ys = [0], [y0]
            for p_, mx in sites.items():
                recs = meta.index[(meta.pos == p_) & (meta.cls == "sv") & (meta.ins > 0)]
                if any(al[k] == 1 for k in recs):
                    yt = TOP + y0
                    xs += [g(p_) - 30, g(p_) + 60, g(p_) + mx - 60, g(p_) + mx + 30]; ys += [y0, yt, yt, y0]
            xs.append(L); ys.append(y0)
            a.plot(xs, ys, color=pal[i], lw=2.6, zorder=4, solid_joinstyle="round", solid_capstyle="round")
            a.text(L + 80, y0, names[f], color=pal[i], fontsize=13, va="center")
    draw_gene(a, g, gm, TOP + 1.5, sites, h=0.4)
    a.set_xlim(-50, L + 900); a.set_ylim(-half - 0.4, TOP + 2.5); a.axis("off")
    fig.text(0.05, 0.05, "\u25cb SNP or short-indel bubble", fontsize=13, color=S.GRAY)
    fig.text(0.25, 0.05, "\u25a0 transposon insertion node", fontsize=13, color=TE_COL)
    fig.text(0.46, 0.05, "\u25a0 other insertion node", fontsize=13, color=SV_COL)
    fig.text(0.63, 0.05, "\u25a0 Col-0 sequence", fontsize=13, color="#b0b0b0")
    S.save(fig, TOPIC, f"intro_graph_{2 if paths else 1}")


# ---------------------------------------------------------------- genome-wide numbers
def sv_sequence(ev):
    """bp of sequence the SV events insert or delete, without double counting: deleted reference = the union of the
    deletion intervals (they overlap and nest); inserted = the largest insertion at each site (competing alleles)."""
    d = ev[ev.kind == "del"]; dele = 0
    for _, g_ in d.groupby("chrom"):
        iv = sorted(zip(g_.pos + 1, g_.pos + g_.size_bp.abs()))
        cs, ce = iv[0]
        for s_, e_ in iv[1:]:
            if s_ > ce + 1: dele += ce - cs + 1; cs, ce = s_, e_
            else: ce = max(ce, e_)
        dele += ce - cs + 1
    ins = ev[ev.kind == "ins"].groupby(["chrom", "pos"]).size_bp.max().abs().sum()
    return ins, dele


def variant_numbers():
    cache = os.path.join(S.HERE, TOPIC, "variant_bp.csv")
    if not os.path.exists(cache):
        rows = []
        for c in lib.CHROMS:                               # SNP: 1 bp > 1 bp; SV: |ALT - REF| > 50 (lib.is_sv); else short
            out = subprocess.run(f"{BCF} query -f '%REF\\t%ALT\\n' {lib.panel_vcf(c)} | awk -F'\\t' "
                                 f"'{{a=length($1);b=length($2);d=a>b?a-b:b-a; if(a==1&&b==1){{s++}} else if(d>{lib.SV_MIN_BP})"
                                 f"{{v++}} else {{n++; bp+=d}}}} END{{print s,n,bp,v}}'",
                                 shell=True, capture_output=True, text=True, check=True).stdout.split()
            rows.append(dict(chrom=c, snp=int(out[0]), short=int(out[1]), short_bp=int(out[2]), sv_records=int(out[3])))
        pd.DataFrame(rows).to_csv(cache, index=False)
    T = pd.read_csv(cache).sum(numeric_only=True)
    ev = pd.read_csv(f"{lib.SV_ADAPTIVE}/sv_event_catalog.csv", usecols=["chrom", "pos", "kind", "size_bp"])
    ins, dele = sv_sequence(ev); sv_bp = ins + dele
    cls = [("SNPs", T.snp, T.snp, "#4C72B0"), ("Short variants\n(\u2264 50 bp)", T.short, T.short_bp, "#55A868"),
           ("Structural variants\n(> 50 bp)", len(ev), sv_bp, "#C44E52")]
    print(f"  SNPs {T.snp:,.0f}; short variants {T.short:,.0f} records, {T.short_bp / 1e6:.1f} Mb inserted/deleted; "
          f"SV events {len(ev):,} ({T.sv_records:,.0f} SV records): {ins / 1e6:.1f} Mb inserted (largest per site) + "
          f"{dele / 1e6:.1f} Mb deleted (union) = {sv_bp / 1e6:.1f} Mb; ratio to SNPs {sv_bp / T.snp:.1f}x")
    fig = S.frame()
    for j, (k, unit) in enumerate([(1, 1e6), (2, 1e6)]):
        a = fig.add_axes([0.08 + j * 0.47, 0.17, 0.38, 0.62])
        v = [c[k] / unit for c in cls]
        a.bar(range(3), v, color=[c[3] for c in cls], width=0.65)
        for i, x in enumerate(v):
            a.text(i, x, (f"{cls[i][1]:,.0f}" if k == 1 else f"{x:,.1f} Mb"), ha="center", va="bottom", fontsize=15)
        a.set_xticks(range(3)); a.set_xticklabels([c[0] for c in cls], fontsize=14)
        a.set_ylabel("Variants (millions)" if k == 1 else "Sequence changed (Mb)")
    fig.text(0.08, 0.05, "SNPs and short variants counted as panel records, SVs as events. Sequence changed: one base per "
             "SNP, bp inserted or deleted otherwise\n(SVs: union of deleted Col-0 sequence + the largest insertion at each "
             "site).", fontsize=11, color=S.GRAY)
    S.save(fig, TOPIC, "variant_numbers")


# ---------------------------------------------------------------- what SNP scans miss: three tiles, built one by one
TAGGING = f"{S.G}/r3_persite_gwas/results/sv_snp_ld_v2{lib.VSUF}"   # build_tagging_events.py (paper snp_tagging figure)


def missing_numbers():
    """(1) sequence changed by SVs vs SNPs; (2) SV events (minor allele in >= 2 founders, testable) whose best r2 with any
    GrENE-net phase-1 short-read SNP within 50 kb is below 0.95 -- the SNP set the Chapter 2 scans used; (3) protein-coding
    genes with >= 1 SV event in their CDS, UTR, intron or promoter (lib.locate context of sv_event_catalog.csv)."""
    T = pd.read_csv(os.path.join(S.HERE, TOPIC, "variant_bp.csv")).sum(numeric_only=True)   # variant_numbers() cache
    ev = pd.read_csv(f"{lib.SV_ADAPTIVE}/sv_event_catalog.csv")
    ins, dele = sv_sequence(ev)
    r2 = np.concatenate([np.load(f"{TAGGING}/tagging_svevent_shortread_{c}.npz")["best_r2"] for c in lib.CHROMS])
    r2 = r2[np.isfinite(r2)]
    g = lib.gene_models(); g = g[(g.feat == "gene") & g.attr.str.contains("Note=protein_coding_gene")]
    pc = set(g.gene)
    near = ev[ev.context.isin(["CDS", "UTR", "intron", "promoter"]) & ev.gene.isin(pc)]
    N = dict(snp_mb=T.snp / 1e6, sv_mb=(ins + dele) / 1e6, fold=(ins + dele) / T.snp, n_tag=len(r2),
             untagged=(r2 < 0.95).mean(), untagged80=(r2 < 0.8).mean(), n_genes=len(pc), genes=near.gene.nunique(),
             genes_cds=near[near.context == "CDS"].gene.nunique(), n_ev=len(ev))
    print("  " + ", ".join(f"{k} {v:,.3f}" if isinstance(v, float) else f"{k} {v:,}" for k, v in N.items()))
    return N


def donut(a, frac, col, big, sub):
    a.pie([frac, 1 - frac], colors=[col, "#e3e3e3"], startangle=90, counterclock=False,
          wedgeprops=dict(width=0.28, edgecolor="white", linewidth=2))
    a.text(0, 0.1, big, ha="center", va="center", fontsize=20, color=S.TXT)
    a.text(0, -0.2, sub, ha="center", va="center", fontsize=13, color=S.GRAY)
    a.set_aspect("equal")


def missing_frames():
    N = missing_numbers()
    RED = "#C44E52"
    heads = [(f"{N['fold']:.0f}\u00d7", "more sequence is changed by\nstructural variants than by SNPs"),
             (f"{100 * N['untagged']:.0f}%", "of structural variants have no SNP\nproxy among the SNPs of Chapter 2"),
             (f"{N['genes']:,}", f"genes ({100 * N['genes'] / N['n_genes']:.0f}% of protein-coding genes)\n"
                                   "carry a structural variant in or next to them")]
    for k in range(1, 4):
        fig = S.frame()
        for j in range(3):
            x0 = 0.05 + j * 0.32
            if j >= k: continue
            if j == 0:                                     # bars: Mb changed
                a = fig.add_axes([x0 + 0.04, 0.42, 0.2, 0.36])
                v = [N["snp_mb"], N["sv_mb"]]
                a.bar([0, 1], v, color=["#4C72B0", RED], width=0.6)
                for i, x in enumerate(v): a.text(i, x, f"{x:,.1f} Mb", ha="center", va="bottom", fontsize=14)
                a.set_xticks([0, 1]); a.set_xticklabels(["SNPs", "SVs"], fontsize=15); a.set_yticks([])
                a.spines["left"].set_visible(False); a.set_ylim(0, max(v) * 1.15)
            elif j == 1:
                a = fig.add_axes([x0 + 0.03, 0.4, 0.22, 0.4])
                donut(a, N["untagged"], RED, f"{N['n_tag']:,}", "SVs")
            else:
                a = fig.add_axes([x0 + 0.03, 0.4, 0.22, 0.4])
                donut(a, N["genes"] / N["n_genes"], RED, f"{N['n_genes']:,}", "genes")
            big, sub = heads[j]
            fig.text(x0 + 0.14, 0.31, big, ha="center", va="center", fontsize=40, weight="bold", color=RED)
            fig.text(x0 + 0.14, 0.2, sub, ha="center", va="center", fontsize=15, color=S.TXT, linespacing=1.3)
        fig.text(0.05, 0.04,
                 f"{N['n_ev']:,} SV events among the 231 founders. Sequence: SNPs one base each; SVs bp inserted or deleted "
                 f"(deleted Col-0 sequence as a union, largest insertion per site).\n"
                 f"Proxy: best r\u00b2 \u2265 0.95 with a GrENE-net phase-1 short-read SNP within 50 kb, over "
                 f"{N['n_tag']:,} SV events carried by \u2265 2 founders ({100 * N['untagged80']:.0f}% have none even at "
                 f"r\u00b2 \u2265 0.8).\nGenes: protein-coding, with an SV in the coding sequence, UTR, intron or 1 kb "
                 f"promoter ({N['genes_cds']:,} with one in the coding sequence).",
                 fontsize=10.5, color=S.GRAY, linespacing=1.45)
        S.save(fig, TOPIC, f"intro_missing_{k}")


# ---------------------------------------------------------------- genome-wide distribution, counts then base pairs
BIN = 200_000
CHR_LEN = {"Chr1": 30427671, "Chr2": 19698289, "Chr3": 23459830, "Chr4": 18585056, "Chr5": 26975502}   # TAIR10
CENTRO = {"Chr1": 15086045, "Chr2": 3607929, "Chr3": 13799418, "Chr4": 3956021, "Chr5": 11725024}      # TAIR10 centromeres
sys.path.insert(0, f"{S.G}/genes/convergence")
import plot_theme as TH  # noqa: E402  the paper palette: SNP grey, short variants green, SVs dark green
CLS3 = [("SNPs", "snp", TH.CLASS["snp"]), ("Short variants (\u2264 50 bp)", "short", TH.CLASS["smallindel"]),
        ("Structural variants (> 50 bp)", "sv", TH.CLASS["sv"])]


def genome_bins():
    """per 200 kb bin: number of SNPs / short variants / SV alleles (panel records; sv_n = SV events, kept), and bp they change (SNP 1 bp, short
    |ALT - REF|, SVs as in sv_sequence: deleted Col-0 sequence as a union split over bins + largest insertion per site)"""
    cache = os.path.join(S.HERE, TOPIC, "genome_bins.csv")
    if not os.path.exists(cache):
        rows = []
        for c in lib.CHROMS:
            out = subprocess.run(f"{BCF} query -f '%POS\\t%REF\\t%ALT\\n' {lib.panel_vcf(c)} | awk -F'\\t' "
                                 f"'{{a=length($2);b=length($3);d=a>b?a-b:b-a; k=int($1/{BIN}); "
                                 f"if(a==1&&b==1){{s[k]++}} else if(d<={lib.SV_MIN_BP}){{n[k]++; bp[k]+=d}} else {{v[k]++}}; if(k>m)m=k}} "
                                 f"END{{for(i=0;i<=m;i++) print i, s[i]+0, n[i]+0, bp[i]+0, v[i]+0}}'",
                                 shell=True, capture_output=True, text=True, check=True).stdout.split("\n")
            for l in out:
                if l.strip():
                    i, a_, b_, c_, d_ = map(int, l.split())
                    rows.append(dict(chrom=c, bin=i, snp_n=a_, snp_bp=a_, short_n=b_, short_bp=c_, sv_rec=d_))
        B = pd.DataFrame(rows)
        ev = pd.read_csv(f"{lib.SV_ADAPTIVE}/sv_event_catalog.csv", usecols=["chrom", "pos", "kind", "size_bp"])
        ev["bin"] = ev.pos // BIN
        B = B.merge(ev.groupby(["chrom", "bin"]).size().rename("sv_n").reset_index(), how="outer").fillna(0)
        ins = ev[ev.kind == "ins"].groupby(["chrom", "pos"]).size_bp.max().abs().reset_index()
        ins["bin"] = ins.pos // BIN
        svbp = ins.groupby(["chrom", "bin"]).size_bp.sum()
        dl = {}
        for c, g_ in ev[ev.kind == "del"].groupby("chrom"):    # union of deleted intervals, split over bins
            iv = sorted(zip(g_.pos + 1, g_.pos + g_.size_bp.abs())); merged = [list(iv[0])]
            for s_, e_ in iv[1:]:
                if s_ > merged[-1][1] + 1: merged.append([s_, e_])
                else: merged[-1][1] = max(merged[-1][1], e_)
            for s_, e_ in merged:
                for b in range(s_ // BIN, e_ // BIN + 1):
                    lo, hi = max(s_, b * BIN), min(e_, (b + 1) * BIN - 1)
                    dl[(c, b)] = dl.get((c, b), 0) + hi - lo + 1
        svbp = svbp.add(pd.Series(dl, dtype=float).rename_axis(["chrom", "bin"]), fill_value=0).rename("sv_bp")
        B = B.merge(svbp.reset_index(), how="outer").fillna(0).sort_values(["chrom", "bin"])
        B.to_csv(cache, index=False)
    return pd.read_csv(cache)


def genome_diff():
    """bp that differ from Col-0 in the average long-read founder genome (78 founders with assemblies, so no missing
    short-read calls deflate it), per 200 kb window and class. mean over founders of the bp carried = sum over panel
    records of (share carrying the ALT among those of the 78 called there; missing calls are not Col-0) x (bp: SNP 1; same-length replacement its length; else
    max(REF, ALT) - 1, the anchor base excluded). A founder carries one allele per site, so nothing is counted twice
    within a genome. Classes as lib.is_sv (SV = length change > 50 bp). Also the per-founder genome totals."""
    cache = os.path.join(S.HERE, TOPIC, "genome_diff_bins.csv"); cache_f = os.path.join(S.HERE, TOPIC, "genome_diff_founders.csv")
    if not (os.path.exists(cache) and os.path.exists(cache_f)):
        import scipy.sparse as sp
        lr = set(open(LONGREAD).read().split()); rows, per_f = [], None
        for c in lib.CHROMS:
            base = lib.var_pa_prefix(c)
            m = np.load(f"{base}.meta.npz")                # numeric keys only (ref / alt are pickled objects)
            fo = m["founders"].astype(str); rl, al, pos = m["ref_len"], m["alt_len"], m["pos"]
            idx = np.flatnonzero([f in lr for f in fo]); assert len(idx) == 78
            M = sp.load_npz(f"{base}.var_pa.npz").tocsr()[idx]
            Kc = sp.load_npz(f"{base}.var_called.npz").tocsr()[idx]   # missing calls must not count as Col-0
            cls = np.where((rl == 1) & (al == 1), 0, np.where(np.abs(al - rl) > lib.SV_MIN_BP, 2, 1))
            bp = np.where(rl == al, rl, np.maximum(rl, al) - 1).astype(float)
            ncar = np.asarray((M > 0).sum(axis=0)).ravel(); ncal = np.asarray((Kc > 0).sum(axis=0)).ravel()
            share = np.where(ncal > 0, ncar / np.maximum(ncal, 1), 0.0)   # carriers among the founders called there
            b = pos // BIN
            for k, nm in enumerate(["snp", "short", "sv"]):
                sel = cls == k
                t = pd.Series(share[sel] * bp[sel]).groupby(b[sel]).sum()
                for i_, v_ in t.items(): rows.append(dict(chrom=c, bin=int(i_), cls=nm, bp=v_))
            W = sp.csr_matrix((bp, (np.arange(len(bp)), cls)), shape=(len(bp), 3))
            pf = pd.DataFrame((M > 0).astype(float) @ W.toarray(), index=fo[idx], columns=["snp", "short", "sv"])
            per_f = pf if per_f is None else per_f + pf
        D = pd.DataFrame(rows).pivot_table(index=["chrom", "bin"], columns="cls", values="bp", fill_value=0).reset_index()
        D.to_csv(cache, index=False); per_f.to_csv(cache_f)
    return pd.read_csv(cache), pd.read_csv(cache_f, index_col=0)


def genome_frames():
    B = genome_bins(); tot = B.sum(numeric_only=True)
    Dg, PF = genome_diff(); per = Dg[["snp", "short", "sv"]].sum()   # = mean over founders, among those called
    print(f"  counts: SNPs {tot.snp_n:,.0f}, short {tot.short_n:,.0f}, SV alleles {tot.sv_rec:,.0f} (events {tot.sv_n:,.0f}); average long-read genome "
          f"differs from Col-0 by SNP {per.snp / 1e6:.2f} Mb, short {per.short / 1e6:.2f} Mb, SV {per.sv / 1e6:.2f} Mb "
          f"(per-founder SV, missing counted as Col-0: {PF.sv.min() / 1e6:.2f}-{PF.sv.max() / 1e6:.2f} Mb); window sums "
          f"{Dg.snp.sum() / 1e6:.2f} / {Dg.short.sum() / 1e6:.2f} / {Dg.sv.sum() / 1e6:.2f} Mb")
    col = {c: k for _, c, k in CLS3}
    plt.rcParams.update({"axes.edgecolor": TH.LABEL, "xtick.color": TH.TICK, "ytick.color": TH.TICK,
                         "axes.labelcolor": TH.LABEL, "text.color": TH.LABEL})
    frames = [(1, "n", ["snp"]), (2, "n", ["snp", "short", "sv"]), (3, "bp", ["snp", "short", "sv"])]
    Lmax = max(CHR_LEN.values())
    for k, unit, shown in frames:
        fig = S.frame()
        a = fig.add_axes([0.07, 0.17, 0.25, 0.6])          # left: totals
        if unit == "n":
            v = [tot.snp_n / 1e6, tot.short_n / 1e6, tot.sv_rec / 1e6]   # all three as panel records (alleles)
            lab = [f"{x:,.0f}" for x in (tot.snp_n, tot.short_n, tot.sv_rec)]
        else:
            v = [per.snp / 1e6, per.short / 1e6, per.sv / 1e6]; lab = [f"{x:.1f} Mb" for x in v]
        for i, (_, c, cl) in enumerate(CLS3):
            if c not in shown: continue
            a.bar(i, v[i], color=cl, width=0.62)
            a.text(i, v[i], lab[i], ha="center", va="bottom", fontsize=13, color=TH.LABEL)
        a.set_xticks(range(3)); a.set_xticklabels(["SNPs", "Short\nvariants", "SVs"], fontsize=14)
        a.set_xlim(-0.6, 2.6); a.set_ylim(0, max(v) * 1.13)
        a.set_ylabel("Variants among the founders (millions)" if unit == "n" else
                     "Sequence differing from Col-0,\naverage founder genome (Mb)")
        # right: one row per chromosome, widths proportional to length; partial last windows scaled to 200 kb
        if unit == "n":
            val = {c: B.set_index(["chrom", "bin"])[col_] for c, col_ in (("snp", "snp_n"), ("short", "short_n"),
                                                                          ("sv", "sv_rec"))}
        else:
            val = {c: Dg.set_index(["chrom", "bin"])[c] / 1e3 for c in ("snp", "short", "sv")}
        ymax = max(val[c].max() for c in shown)
        for r, ch in enumerate(lib.CHROMS):
            ax = fig.add_axes([0.42, 0.67 - r * 0.13, 0.54 * CHR_LEN[ch] / Lmax, 0.1])
            nb = CHR_LEN[ch] // BIN + 1
            edges = np.r_[np.arange(nb) * BIN, CHR_LEN[ch]]
            merge = edges[-1] - edges[-2] < BIN / 2           # a short last window joins the one before
            if merge: edges = np.r_[edges[:-2], edges[-1]]
            width = np.diff(edges)
            for cc in (["snp", "short", "sv"] if unit == "n" else ["sv", "short", "snp"]):   # largest class behind
                if cc not in shown: continue
                y = val[cc].xs(ch, level=0).reindex(range(nb), fill_value=0).to_numpy()
                if merge: y = np.r_[y[:-2], y[-2:].sum()]
                ax.stairs(y * BIN / width, edges / 1e6, fill=True, color=col[cc], alpha=0.9, lw=0)
            ax.axvline(CENTRO[ch] / 1e6, color=TH.MUTED, lw=1, ls=(0, (3, 2)))
            ax.set_xlim(0, CHR_LEN[ch] / 1e6); ax.set_ylim(0, ymax * 1.05)
            fig.text(0.375, 0.67 - r * 0.13 + 0.05, ch, ha="right", va="center", fontsize=14, color=TH.LABEL)
            ax.tick_params(labelsize=10); ax.locator_params(axis="y", nbins=2)
            ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v / 1000:g}k" if v >= 1000 else f"{v:g}"))
            if r == len(lib.CHROMS) - 1: ax.set_xlabel("Position (Mb)", fontsize=13)
        fig.text(0.42, 0.875, ("Variants per 200 kb" if unit == "n" else
                               "Sequence differing from Col-0 per 200 kb, average founder genome (kb)"),
                 fontsize=14, color=TH.MUTED)
        x0 = 0.42
        for lab_, c, cl in CLS3:
            fig.text(x0, 0.835, "\u25a0", fontsize=15, color=cl if c in shown else "none", va="baseline")
            fig.text(x0 + 0.013, 0.835, lab_, fontsize=13, color=TH.LABEL if c in shown else "none")
            x0 += {"snp": 0.075, "short": 0.175, "sv": 0.2}[c]
        fig.text(0.07, 0.035, ("Every variant among the 231 founders, no frequency or call-rate filter, each allele counted "
                               "once (structural variants: alleles, not grouped into events). Dashed line: centromere."
                               if unit == "n" else
                               "Average over the 78 founders with long-read assemblies (at each variant, among those "
                               "called there) of the bases that differ from Col-0: one per SNP, the inserted or deleted "
                               "bases otherwise.\nEach SV is placed in the window where it starts. Dashed line: "
                               "centromere; the highest windows are repeat-rich pericentromeric regions."),
                 fontsize=10, color=TH.MUTED, linespacing=1.4)
        S.save(fig, TOPIC, f"genome_build_{k}")


if __name__ == "__main__":
    genome_frames()
    if "--tiles" in sys.argv:                              # the three-tile version (19x / 63% / genes), not used now
        variant_numbers(); missing_frames()
    if "--cmt1" in sys.argv:                               # the CMT1 single-locus build (not used in the talk)
        meta, gt = read_window()
        print(f"panel {lib.PANEL}: {CHROM}:{W0}-{W1}: " + ", ".join(f"{k} {v}" for k, v in meta.cls.value_counts().items()))
        show, names, car = pick_founders(meta, gt)
        cont, gm = sv_content(), gene_model()
        sites, g = coords(meta, gt, show)
        pick = snp_table(meta, gt, show, names, car)
        haplotypes(meta, gt, show, names, car, sites, g, gm, cont, pick)
        graph(meta, gt, show, names, car, sites, g, gm, cont, False)
        graph(meta, gt, show, names, car, sites, g, gm, cont, True)
