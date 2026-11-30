#!/usr/bin/env python
"""One figure per significant SV INSERTION: the locus in its genomic context, and -- the
point of this script -- the inserted sequence itself, drawn to its own scale.

`plot_atac.py` draws a candidate as a dot on a genomic axis. That is the right picture for a
deletion, whose content is reference sequence the tracks already describe. For an insertion
it throws away the subject: the inserted sequence is ABSENT from TAIR10, so no ATAC peak, no
eQTL and no gene model covers it. Everything we know about it comes from the project's content
classification (`sv_content.record_content`: the event's content class in sv_event_gcargo.csv and
the RepBase masking of the allele, graffite/), the annotation layers
(`build_sv_hit_annotation.py`) and the TF-motif payload (`tfbs_insertion_payload.py`), and none
of that can be drawn on a genomic axis at all.

So the figure carries TWO coordinate systems, which is why the lower block does not share
an x-axis with the upper one:

  genomic axis (insertion point +/- pad)
    A  climate association, per record, by variant class
    B  cis-eQTL for the gene at the site (1001T, SNP-based) -- only where it has been run;
       drawn as a stated absence otherwise, never as a blank panel
    C  open chromatin, one row per tissue
    D  TAIR10 gene models
  inserted-sequence axis (0 .. length of the inserted sequence)
    E  what the sequence IS: RepeatMasker fragments with family and divergence from the
       production masking run (RepBase, graffite/mask/chunk_*; the run the TE classification is
       built from), tandem arrays from TRF, and a GC profile
    F  the TF-binding payload: the distinct binding SITES in the inserted sequence, by TF
       family, over the observed-vs-shuffled summary for the locus

Panel F needs reading with care, for two separate reasons.

  * Every motif in an inserted sequence is a "gain" by construction, and 619 PlantTFDB
    motifs over a few hundred bp return tens of hits by chance. So the count alone means
    nothing: the caption carries the locus' own dinucleotide-shuffle expectation and the
    empirical p, and enrichment ~1 means the sequence carries exactly what its base
    composition predicts.
  * A raw FIMO hit count is NOT a count of binding sites. Every TF in a family recognises
    variants of one element, at several offsets each, so one stretch of sequence collects
    dozens of overlapping hits: at Chr5:19,636,028 a single 44 bp ABRE draws 59 bZIP hits
    from 23 different motifs, and the locus' 106 hits sit at just 6 distinct locations.
    The panel therefore draws merged SITES, with the redundant hit count above each bar.

No titles anywhere -- panels are identified by an in-panel corner annotation (house rule).

Usage:
  python plot_insertion_dossier.py --top 12            # best empirical p first
  python plot_insertion_dossier.py --loci Chr2_18114766,Chr5_19636028
  python plot_insertion_dossier.py --promoters         # the ones that landed where it counts
env: kmate. Compute node.
"""
from __future__ import annotations
import argparse
import os
import re
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
GEA_DIR = os.path.abspath(os.path.join(HERE, ".."))
# genes/convergence is another agent's tree (plot_atac, atac_overlap, the hit tables):
# imported and read, never written to. Everything this script produces stays under cargo/.
CONV = f"{GEA_DIR}/genes/convergence"
sys.path.insert(0, GEA_DIR); sys.path.insert(0, HERE); sys.path.insert(0, CONV)
sys.path.insert(0, f"{GEA_DIR}/r2_gea_nonsnp/phase1_replication")
import lib                                                        # noqa: E402
import atac_overlap as AO                                         # noqa: E402
import sv_content as SC                                           # noqa: E402
import plot_atac as PA                                            # noqa: E402

OUT = f"{CONV}/results"                     # inputs: the hit tables
FIG = f"{HERE}/results/figures"
PAY = f"{HERE}/results/tfbs_payload"
R1 = f"{GEA_DIR}/r1_sv_negative_selection/results/sv_adaptive"
TRF = "/global/home/users/tbellg/miniforge3/envs/novelseq/bin/trf"
TISSUES = AO.TISSUES
CLS_C, TIS_C, BONF = PA.CLS_C, PA.TIS_C, PA.BONF
# one colour per repeat class (RepeatMasker class/family of the RepBase library), so the same
# superfamily reads the same way across figures; matched exactly, then by prefix, then by the
# top-level class (rm_color)
RM_C = {"RC/Helitron": "#CC79A7", "LTR/Gypsy": "#882255", "LTR/Copia": "#AA4499", "LTR": "#AA4499",
        "LINE": "#D55E00", "SINE": "#E69F00", "DNA/hAT": "#56B4E9", "DNA/MULE": "#0072B2",
        "DNA/CMC": "#117733", "DNA/PIF": "#44AA99", "DNA/TcMar": "#88CCEE", "DNA": "#009E73",
        "Simple_repeat": "0.75", "Low_complexity": "0.82", "Satellite": "0.70"}


def rm_color(cls: str, default: str = "#999999") -> str:
    cls = str(cls)
    if cls in RM_C:
        return RM_C[cls]
    for k in sorted(RM_C, key=len, reverse=True):
        if cls.startswith(k):
            return RM_C[k]
    return RM_C.get(cls.split("/")[0], default)


def note(ax, txt, loc=(0.012, 0.965), fontsize=8.5, **kw):
    ax.annotate(txt, loc, xycoords="axes fraction", fontsize=fontsize, va="top", **kw)


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


# ---------------------------------------------------------------------------------------------
# the inserted sequence and its per-position tracks
# ---------------------------------------------------------------------------------------------
def load_loci() -> pd.DataFrame:
    L = pd.read_csv(f"{PAY}/payload_loci.csv", keep_default_na=False)
    D = pd.read_csv(f"{OUT}/sv_hit_dossier.csv", keep_default_na=False)
    D["locus_id"] = D.chrom + "_" + D.pos.astype(str)
    # host_gene is the gene the landing-site call is ABOUT; nearest_gene is only the nearest
    # GFF `gene` feature and names a different locus for 36 of the 110 calls that claim a host
    # (all TE-gene and pseudogene calls, plus 15 of 57 promoters). Never pair a site category
    # with nearest_gene. See genes/convergence/README.md.
    L = L.merge(D[["locus_id", "dom_key", "identity", "consequence", "caveats",
                   "host_gene", "host_gene_basis", "host_dist_bp"]],
                on="locus_id", how="left")
    for c in ("host_gene", "host_gene_basis"):
        L[c] = L[c].fillna("").astype(str)
    L["host_dist_bp"] = pd.to_numeric(L.get("host_dist_bp"), errors="coerce")
    for c in ("pos", "ref_len", "alt_len"):
        L[c] = L[c].astype(int)
    for c in ("enrich", "emp_p", "emp_q", "n_sites", "exp_sites", "gea_nlp", "ins_bp",
              "freq_sum", "rec_n_loci", "span_te", "top_div", "dist_to_gene", "gwas_n_gardens", "n_called"):
        L[c] = pd.to_numeric(L.get(c), errors="coerce")
    return L


def inserted_seqs(L: pd.DataFrame) -> tuple:
    """The net new sequence of each locus' dominant record, keyed by locus id, and where it
    starts in the whole ALT allele (the length of the prefix ALT shares with REF)."""
    ref = SC.load_ref()
    alt = SC.load_alt(f"{R1}/seq", set(L.dom_key))
    seqs, offs = {}, {}
    for lid, k, c, p, rl in zip(L.locus_id, L.dom_key, L.chrom, L.pos, L.ref_len):
        i, j = SC.inserted_span(ref[c][p - 1:p - 1 + rl], alt[k])
        seqs[lid], offs[lid] = alt[k][i:len(alt[k]) - j], i
    return seqs, offs


def rm_fragments(L: pd.DataFrame, seqs: dict, offs: dict) -> pd.DataFrame:
    """Every RepeatMasker hit of each locus' dominant record WITH its coordinates.

    Read from the production masking run (RepBase, graffite/mask/chunk_*/repeatmasker_dir/
    indels.fa.out -- the run graffite/sv_repeat_class_records.csv is built from), via
    sv_content.mask_fragments; nothing is recomputed. That run masked the WHOLE ALT allele and
    this drawing is along the inserted part (ALT minus the prefix/suffix it shares with REF), so
    hits are shifted by the shared prefix and clipped to the inserted part; a hit lying wholly in
    the shared flank is dropped.
    """
    M = SC.mask_fragments(set(L.dom_key))
    M["locus_id"] = M.key.map(dict(zip(L.dom_key, L.locus_id)))
    off = M.locus_id.map(offs)
    n = M.locus_id.map(lambda x: len(seqs.get(x, "")))
    M["qbeg"] = (M.qbeg - off).clip(lower=1)
    M["qend"] = np.minimum(M.qend - off, n)
    return M[M.qend >= M.qbeg].rename(columns={"rmclass": "cls"}).reset_index(drop=True)


def trf_arrays(seqs: dict) -> pd.DataFrame:
    """Tandem arrays with their start/end along the inserted sequence (TRF -ngs -> stdout)."""
    with tempfile.TemporaryDirectory() as wd:
        fa = f"{wd}/x.fa"
        with open(fa, "w") as f:
            for k, s in seqs.items():
                if len(s) >= 30:
                    f.write(f">{k}\n{s}\n")
        p = subprocess.run([TRF, fa, "2", "7", "7", "80", "10", "50", "500", "-h", "-ngs"],
                           cwd=wd, capture_output=True, text=True)
    rows, cur = [], None
    for line in p.stdout.splitlines():
        if line.startswith("@"):
            cur = line[1:].strip(); continue
        f = line.split()
        if cur and len(f) >= 15 and f[0].isdigit():
            rows.append(dict(locus_id=cur, start=int(f[0]), end=int(f[1]), period=int(f[2]),
                             copies=float(f[3]), pct=int(f[5]), unit=f[13][:30]))
    # most insertions have no array at all, and an empty frame must still carry the columns
    return pd.DataFrame(rows, columns=["locus_id", "start", "end", "period", "copies",
                                       "pct", "unit"])


# Canonical stress cis-elements, identified by CORE sequence inside a family-restricted
# hit -- not by "a PWM matched". Cores are tested in BOTH orientations because some
# PlantTFDB matrices are defined on the minus strand: the same 44 bp ABRE at
# Chr5:19,636,028 appears both as GATGATGACGTGGCA (ACGTG) and as TGCCACGTCATCATC (CACGT).
ELEMENT_CORES = {"ABRE/G-box": ("bZIP", "ACGTG"),
                 "W-box": ("WRKY", "TTGAC"),
                 "DRE/CRT": ("ERF", "[AG]CCGAC")}
_RC = str.maketrans("ACGT", "TGCA")


def canonical_cores(st: pd.DataFrame, seq: str) -> list:
    """(element, n_sites, widest span bp, n distinct cores in the sequence) per element.

    The core count is the functional quantity, and it is counted on the SEQUENCE, not on
    motif hits: ABA-responsive transcription needs two or more ABRE cores in proximity (or
    an ABRE plus a coupling element), so "three cores in 44 bp" is a statement about
    architecture where "59 bZIP hits" is a statement about database redundancy.
    """
    if not len(st):
        return []
    up = st.matched_sequence.astype(str).str.upper()
    rc = up.str.translate(_RC).str[::-1]
    out = []
    for name, (fam, core) in ELEMENT_CORES.items():
        h = st[(st.tf_family == fam)
               & (up.str.contains(core, regex=True) | rc.str.contains(core, regex=True))]
        if not len(h):
            continue
        m = merge_sites(h)
        span = max((z - a + 1 for a, z, _ in m), default=0)
        ncore = 0
        for a, z, _ in m:
            w = seq[max(int(a) - 1, 0):int(z)].upper()
            ncore += len(re.findall(f"(?={core})", w)) + \
                len(re.findall(f"(?={core})", w.translate(_RC)[::-1]))
        out.append((name, len(m), int(span), ncore))
    return out


def merge_sites(d: pd.DataFrame, gap: int = 5) -> list:
    """Overlapping FIMO hits -> one (start, end, n_motif_hits) per distinct sequence location.

    One binding site is matched by every motif in the family that recognises it, at several
    offsets each, so the raw hit count overstates how many sites the insertion carries by an
    order of magnitude. `gap` lets hits that are a few bp apart count as the same site.
    """
    if not len(d):
        return []
    out = []
    for a, z in sorted(zip(d.start, d.stop)):
        if out and a <= out[-1][1] + gap:
            out[-1][1] = max(out[-1][1], z); out[-1][2] += 1
        else:
            out.append([a, z, 1])
    return [tuple(x) for x in out]


def gc_profile(s: str, win: int = 50) -> tuple:
    if len(s) < win:
        win = max(10, len(s) // 3)
    a = np.frombuffer(s.upper().encode(), np.uint8)
    gc = np.isin(a, [ord("G"), ord("C")]).astype(float)
    k = np.ones(win) / win
    sm = np.convolve(gc, k, mode="same")
    return np.arange(1, len(s) + 1), sm


# ---------------------------------------------------------------------------------------------
def plot_one(r, seq: str, RMF: pd.DataFrame, TRFD: pd.DataFrame, SITES: pd.DataFrame,
             pad: int = 8000):
    ch, vpos, rl = r.chrom, int(r.pos), int(r.ref_len)
    lo, hi = vpos - pad, vpos + rl - 1 + pad
    n = len(seq)

    cfg = dict(chrom=ch, pos=vpos, ref_len=rl, alt_len=int(r.alt_len),
               axis=(r.gea_best_axis or None))
    axis = cfg["axis"] if cfg["axis"] else None
    G = PA.load_gea(cfg, lo, hi, axis) if axis else pd.DataFrame()

    genes = lib.load_genes()
    gw = genes[(genes.chrom == ch) & (genes.end >= lo) & (genes.start <= hi)]
    ps, pe, num, tm = AO.load_peaks()[ch]
    k = (pe >= lo) & (ps <= hi)
    ps, pe, num, tm = ps[k], pe[k], num[k], tm[k]

    # the eQTL panel must be for the gene the call is about, not the nearest one
    sym = str(r.site_symbol) or str(r.host_gene) or str(r.nearest_gene)
    Q, tag = PA.load_eqtl(cfg, sym)

    # the eQTL panel is a stated absence for most loci (it has only been run for the curated
    # candidate genes), so it does not get the height of a populated track
    # a panel that is a stated absence does not get the height of a populated track: the GEA
    # panel is empty for the 12 GWAS-only hits, and the eQTL panel for everything except the
    # curated candidate genes
    fig = plt.figure(figsize=(11.5, 12.8))
    gs = fig.add_gridspec(6, 1, hspace=0.30,
                          height_ratios=[3.0 if len(G) else 0.6, 1.5 if len(Q) else 0.6,
                                         1.25, 1.05, 1.5, 2.0])
    axg = [fig.add_subplot(gs[0])]                            # genomic axis
    axg += [fig.add_subplot(gs[i], sharex=axg[0]) for i in range(1, 4)]
    axs = [fig.add_subplot(gs[4])]                            # inserted-sequence axis
    axs.append(fig.add_subplot(gs[5], sharex=axs[0]))
    for a in axg + axs:
        style(a)
    # one x-axis per block: only the bottom panel of each keeps its tick labels
    for a in axg[:-1] + axs[:-1]:
        plt.setp(a.get_xticklabels(), visible=False)
    axg[-1].ticklabel_format(axis="x", style="plain", useOffset=False)

    # the insertion point, behind every genomic panel. An insertion has essentially no
    # reference footprint (ref_len is 1 bp for most), so the band marks "here" at a visible
    # width and the dashed line marks exactly where.
    band = max(rl, (hi - lo) / 400)
    for a in axg:
        a.axvspan(vpos - band / 2, vpos + band / 2, color="#c44e52", alpha=0.13, lw=0, zorder=0)
        a.axvline(vpos, color="#c44e52", ls="--", lw=0.7, alpha=0.55, zorder=1)

    # ---- A  climate association --------------------------------------------------------
    ax = axg[0]
    if len(G):
        dup = int(G.pval.round(12).value_counts().max()); thin = dup >= 20
        for cls, d in G.groupby("cls"):
            ax.scatter(d.pos, d.nlp, s=np.where(d.cls == "snp", 10, 26 if thin else 34),
                       c=CLS_C[cls], marker="o" if cls == "snp" else ("D" if cls == "sv" else "s"),
                       edgecolor="none" if cls == "snp" else "k",
                       linewidth=0.2 if thin else 0.4, label=f"{cls} (n={len(d)})",
                       zorder=3, alpha=0.55 if thin else 0.85)
            ax.axhline(BONF[cls], color=CLS_C[cls], ls=":", lw=0.9, zorder=1)
        ax.set_ylim(top=max(G.nlp.max(), max(BONF.values())) * 1.34)
        lead = G[(G.pos == vpos) & (G.ref_len == rl) & (G.alt_len == int(r.alt_len))]
        if len(lead):
            ax.scatter(lead.pos, lead.nlp, s=190, facecolor="none", edgecolor="#c44e52",
                       linewidth=1.8, zorder=5)
        ax.legend(loc="upper right", fontsize=7.5, frameon=False, ncol=3)
        ax.set_ylabel(f"$-\\log_{{10}}p$  GEA ({axis})")
    else:
        ax.set_yticks([]); ax.set_ylabel("")
        note(ax, f"GWAS-only hit ({r.gwas_n_gardens:.0f} gardens) — no GEA axis to draw",
             (0.012, 0.80), color="#c44e52", fontsize=8)
    note(ax, "A   climate association")

    # ---- B  cis-eQTL --------------------------------------------------------------------
    ax = axg[1]
    if len(Q):
        ax.scatter(Q.ps, Q.nlp, s=9, c="0.45", linewidth=0, zorder=3)
        ax.set_ylabel("$-\\log_{10}p$  cis-eQTL")
        if tag and tag.get("untestable"):
            note(ax, "variant has NO tagging SNP: this SNP-based profile cannot be read at it",
                 (0.012, 0.80), color="#c44e52", fontsize=8)
    else:
        ax.set_yticks([])
        note(ax, f"no cis-eQTL computed for {sym} — it has been run only for the curated "
                 f"candidate genes, and being SNP-based it could not test the insertion itself",
             (0.012, 0.58), color="#888888", fontsize=8)
    note(ax, "B   expression (1001T, SNPs only)")

    # ---- C  open chromatin ---------------------------------------------------------------
    ax = axg[2]
    for i, t in enumerate(TISSUES):
        sel = tm[:, i] == 1                       # tm is an (n_peaks x 4) int8 matrix
        for s, e in zip(ps[sel], pe[sel]):
            ax.add_patch(Rectangle((s, i - 0.34), e - s, 0.68, color=TIS_C[t],
                                   alpha=0.85, lw=0))
    ax.set_ylim(-0.7, len(TISSUES) - 0.3)
    ax.set_yticks(range(len(TISSUES))); ax.set_yticklabels(TISSUES, fontsize=8)
    ax.set_ylabel("ATAC")
    inpk = ((ps <= vpos) & (pe >= vpos)).any()
    note(ax, "C   open chromatin — " + ("the insertion point is INSIDE a peak"
                                        if inpk else "no peak at the insertion point"))

    # ---- D  genes -------------------------------------------------------------------------
    ax = axg[3]
    for j, g in enumerate(gw.itertuples()):
        y = -(j % 2) * 0.45
        ax.add_patch(Rectangle((g.start, y - 0.10), g.end - g.start, 0.20,
                               color="#37474f", alpha=0.85, lw=0, zorder=2))
        nm = g.name if isinstance(g.name, str) and g.name else g.gene
        focal = g.gene == (str(r.host_gene) or r.nearest_gene)
        # TSS tick. Strand decides whether the insertion can act as a promoter element at
        # all: for a minus-strand gene the TSS is the RIGHT end, so an insertion at the
        # left end sits past the 3' end -- a terminator, not a promoter. Drawing the tick
        # makes that readable instead of requiring the reader to decode the arrow.
        tss = g.start if g.strand == "+" else g.end
        if lo <= tss <= hi:
            ax.plot([tss, tss], [y - 0.20, y + 0.20], color="#c44e52" if focal else "#607d8b",
                    lw=1.6, zorder=3, solid_capstyle="butt")
        ax.annotate(f"{nm} {'▶' if g.strand == '+' else '◀'}",
                    ((max(g.start, lo) + min(g.end, hi)) / 2, y + 0.16), ha="center",
                    fontsize=7.5,
                    color="#c44e52" if focal else "#37474f")
    ax.set_ylim(-0.85, 0.62); ax.set_yticks([]); ax.set_ylabel("genes")
    ax.set_xlim(lo, hi)
    ax.set_xlabel(f"{ch} position (bp)")
    hg = str(r.host_gene)
    if hg:
        _g = genes[genes.gene == hg]
        if len(_g):
            _r = _g.iloc[0]
            _tss = _r.start if _r.strand == "+" else _r.end
            _up = (vpos < _tss) if _r.strand == "+" else (vpos > _tss)
            _d = abs(int(r.host_dist_bp)) if np.isfinite(r.host_dist_bp) else abs(vpos - _tss)
            _rel = (f"{_d} bp UPSTREAM of its TSS — a promoter element can act here"
                    if _up else f"{_d} bp on the 3' side of its TSS")
            note(ax, f"D   genes — red tick = TSS, red gene = {hg} ({_r.strand} strand), "
                     f"the insertion is {_rel}")
        else:
            note(ax, f"D   genes — red tick = TSS; host gene {hg}")
    else:
        note(ax, "D   genes — red tick = TSS; this landing site claims no host gene")

    # ---- E  what the inserted sequence IS --------------------------------------------------
    # Three lanes stacked in one panel: repeat calls, tandem arrays, GC. The lanes sit in
    # the LOWER half so the panel note and the repeat caption above them never collide.
    ax = axs[0]
    LANE_RM, LANE_TRF, GC_TOP = 0.55, 0.38, 0.33   # lanes above, GC curve confined below them
    rf = RMF[RMF.locus_id == r.locus_id]
    for f in rf.itertuples():
        ax.add_patch(Rectangle((f.qbeg, LANE_RM), f.qend - f.qbeg + 1, 0.16,
                               color=rm_color(f.cls), lw=0))
    if len(rf):
        b = rf.sort_values("sw", ascending=False).iloc[0]
        cap = (f"{b.family}  ({b.cls}, {b['div']:.1f}% diverged"   # b.div is Series.div
               + (f", {len(rf)} fragments" if len(rf) > 1 else "") + ")")
        col = rm_color(b.cls, "#666666")
        col = "0.45" if col.replace(".", "").isdigit() else col      # grey classes stay legible
    else:
        cap, col = "no RepeatMasker match anywhere in the inserted sequence", "0.55"
    ax.annotate(cap, (0.012, 0.86), xycoords="axes fraction", fontsize=8, va="top", color=col)
    td = TRFD[TRFD.locus_id == r.locus_id]
    for t in td.itertuples():
        ax.add_patch(Rectangle((t.start, LANE_TRF), t.end - t.start + 1, 0.16,
                               color="#56B4E9", lw=0))
    if len(td):
        t = td.sort_values("end").iloc[0]
        ax.annotate(f"tandem array: period {t.period} x{t.copies:.1f} ({t.pct}% match)",
                    (0.42, 0.86), xycoords="axes fraction", fontsize=7.5, va="top",
                    color="#2b7bb9")
    ax.set_ylim(0, 1)
    ax.set_yticks([LANE_RM + 0.07, LANE_TRF + 0.07])
    ax.set_yticklabels(["repeat", "tandem"], fontsize=8)
    ax.set_xlim(0, max(n, 1))
    x, gcv = gc_profile(seq)
    ax2 = ax.twinx(); style(ax2); ax2.spines["right"].set_visible(True)
    ax2.plot(x, gcv, color="0.5", lw=0.8, zorder=1)
    ax2.axhline(0.36, color="0.78", lw=0.6, ls=":")           # TAIR10 genome-wide GC
    ax2.set_ylim(0, 1 / GC_TOP)                               # GC 0-1 occupies the bottom third
    ax2.set_yticks([0, 0.25, 0.5, 0.75]); ax2.tick_params(labelsize=7)
    ax2.set_ylabel("GC (50 bp)", fontsize=8)
    note(ax, f"E   the inserted sequence itself — what it is   ({n:,} bp, absent from TAIR10; "
             f"dotted = genome GC 36%)")

    # ---- F  the TF-binding payload ----------------------------------------------------------
    # Drawn as SITES, not as motif matches. TFs of one family bind variants of one element
    # (23 bZIP motifs all match a G-box), so a single stretch of sequence collects dozens of
    # overlapping FIMO hits. Plotting one dot per hit shows motif-database redundancy as if it
    # were binding-site density -- at Chr5:19,636,028 it drew 59 bZIP "sites" for ONE 44 bp
    # ABRE. Overlapping hits are merged into one bar per location; the redundancy is kept as
    # the match count, which is what the shuffled expectation in the caption counts too.
    ax = axs[1]
    st = SITES[SITES.locus_id == r.locus_id]
    fams = st.tf_family.value_counts()
    top = list(fams.index[:8])
    pal = plt.cm.tab10(np.linspace(0, 1, 10))
    nloc_tot = len(merge_sites(st))
    for i, fam in enumerate(top):
        d = st[st.tf_family == fam]
        locs = merge_sites(d)
        for (a, z, k) in locs:
            ax.add_patch(Rectangle((a, i - 0.22), max(z - a, n * 0.004), 0.44,
                                   color=pal[i % 10], lw=0, alpha=0.9))
            if k > 1:                       # how many redundant motifs hit this one location
                ax.annotate(f"{k}", ((a + z) / 2, i + 0.30), ha="center", fontsize=6.5,
                            color=pal[i % 10])
    ax.set_ylim(-0.8, max(len(top), 1) - 0.1)
    ax.set_yticks(range(len(top)))
    ax.set_yticklabels([f"{f} ({len(merge_sites(st[st.tf_family == f]))})" for f in top],
                       fontsize=7.5)
    ax.set_xlim(0, max(n, 1))
    # the key goes in the axis label, where no locus' bars can ever collide with it
    ax.set_xlabel("position along the INSERTED sequence (bp) — not a genomic coordinate\n"
                  "one bar = one site  ·  (n) = sites for that family  ·  number above a bar"
                  " = redundant motifs of that family matching it", fontsize=9)
    # The shuffle-based enrichment that used to be quoted here is WITHDRAWN. A
    # dinucleotide shuffle preserves composition and nothing else, so its bias is per-base
    # and roughly constant while its sampling noise shrinks with length: on 1,158
    # signal-free length-matched windows the false-positive rate runs 9.5% -> 70.2% from
    # <200 bp to >2 kb (cargo_null_control.py). What replaces it is the cargo's CONTENT --
    # which canonical elements it brings, and how many cores -- because that is the part
    # that does not depend on a null at all.
    cc = canonical_cores(st, seq)
    body = "; ".join(f"{nmz} {nc} core{'s' if nc != 1 else ''} in "
                     f"{ns} site{'s' if ns != 1 else ''} ({sp} bp)"
                     for nmz, ns, sp, nc in cc) or "no canonical stress element core"
    note(ax, f"F   what the cargo BRINGS — {body}"
             f"   [{nloc_tot} distinct site{'s' if nloc_tot != 1 else ''} over all families, "
             f"from {int(r.n_sites)} motif hits]")

    # ---- header ------------------------------------------------------------------------------
    hostg = str(r.host_gene)
    if hostg:
        _hd = "" if not np.isfinite(r.host_dist_bp) else f", {int(r.host_dist_bp)} bp away"
        where = f"{r.site_cat} of {hostg}{_hd}"
    else:
        _nd = "" if not np.isfinite(r.dist_to_gene) else f" at {int(r.dist_to_gene)} bp"
        where = f"{r.site_cat} — no host gene; nearest is {r.nearest_gene}{_nd}"
    rec = "" if not np.isfinite(r.rec_n_loci) or r.rec_n_loci <= 1 else \
        f" · recurs at {int(r.rec_n_loci)} panel insertion loci"
    # two short lines rather than one long one: a single line runs off the canvas on the
    # loci that have the most to say about them
    fig.text(0.012, 0.997,
             f"{ch}:{vpos:,}   +{n:,} bp insertion   ·   {r.content_class}"
             + (f" / {r.top_family}" if isinstance(r.top_family, str) and r.top_family else "")
             + f"   ·   {where}",
             fontsize=9.5, va="top", color="0.2")
    fig.text(0.012, 0.981,
             f"frequency {r.freq_sum:.3f}".rstrip("0").rstrip(".") + f", called in {r.n_called:.0f}/231{rec}"
             f"   ·   IS: {str(r.identity)[:110]}",
             fontsize=8, va="top", color="0.45")

    fig.subplots_adjust(top=0.945, left=0.115, right=0.925, bottom=0.07)
    os.makedirs(FIG, exist_ok=True)
    stem = f"{FIG}/{r.locus_id}__{hostg or r.locus_id}"
    for ext in ("png", "pdf"):
        fig.savefig(f"{stem}.{ext}", dpi=150)
    plt.close(fig)
    return f"{stem}.png"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--loci", default="")
    ap.add_argument("--top", type=int, default=0)
    ap.add_argument("--promoters", action="store_true")
    ap.add_argument("--pad", type=int, default=8000)
    a = ap.parse_args()

    L = load_loci()
    if a.loci:
        L = L[L.locus_id.isin(a.loci.split(","))]
    elif a.promoters:
        L = L[L.site_cat.isin(["promoter (<= 1 kb)", "intron", "UTR / ncRNA exon", "CDS"])
              & (L.emp_p <= 0.05)]
    elif a.top:
        L = L.nsmallest(a.top, "emp_p")
    if not len(L):
        raise SystemExit("no loci selected")
    print(f"{len(L)} loci to draw", flush=True)

    seqs, offs = inserted_seqs(L)
    RMF = rm_fragments(L, seqs, offs)
    TRFD = trf_arrays(seqs)
    SITES = pd.read_csv(f"{PAY}/payload_sites.csv", keep_default_na=False)
    for r in L.itertuples():
        print("  " + plot_one(r, seqs[r.locus_id], RMF, TRFD, SITES, pad=a.pad), flush=True)


if __name__ == "__main__":
    main()
