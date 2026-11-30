#!/usr/bin/env python
"""What an SV insertion BRINGS: the inserted sequence laid end to end, with
  - a RepeatMasker track (TE fragments by class, simple repeats grey), from the production masking run (sv_content.mask_fragments)
  - a TAIR10-match track: blastn of the inserted sequence against the TAIR10 genome, each hit assigned to the TAIR10 gene it
    overlaps; one row per gene, labelled with the gene, % identity and whether the gene is local (<= 100 kb from the insertion
    site) or elsewhere. Overlapping hits to one gene are merged on the insertion axis.
The locus figure shows what the SV breaks in TAIR10; for an insertion the inserted sequence is not in TAIR10, so this shows
what it is made of.

For a DELETION (deletion_cargo) the figure shows what the carriers LOSE: A) the Col-0 locus with TAIR10 genes, the TAIR10 TE
fragments (with family) and the deleted span; B) the deleted Col-0 sequence with the same RepeatMasker track (LTR-LTR
identity printed when the deleted sequence starts and ends in an LTR of one family) and the other TAIR10 TE copies it matches
(blastn as above, hits assigned to the TAIR10 transposable_element they overlap, the deleted locus itself left out).

The panel carries several ALT alleles at one site (split by internal SNPs); the allele whose length equals the lead record's is
drawn, and the number of distinct alleles is stated. blastn: -task blastn, evalue 1e-10, >= 80% identity, dust off.

Usage: PY plot_sv_cargo.py SYM [SYM ...]   -> the gene's folder in genes/top_candidates/ or genes/unranked/: cargo.{png,pdf}
Panel (KMATE_PANEL): alleles from lib.panel_vcf, the RepeatMasker run from lib.SV_ADAPTIVE (sv_content.SVA), the unit ->
record key from lib.CONV_RESULTS/gea_sv_unit_cargo.csv; TAIR10 tables and name caches shared.
env: kmate (+ novelseq blastn). Compute node.
"""
import os, sys, json, subprocess, tempfile
import numpy as np, pandas as pd, pysam
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Polygon

HERE = os.path.dirname(os.path.abspath(__file__)); GENES = os.path.dirname(HERE)
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", ".."))); sys.path.insert(0, HERE)
import lib, sv_content as SC                                                  # noqa: E402

BLASTN = f"{SC.NOVEL}/blastn"
LOCAL_KB = 100_000
TE_COL = {"LTR": "#C0392B", "DNA": "#2E86C1", "LINE": "#8E44AD", "SINE": "#16A085", "RC": "#D4AC0D", "Other": "#7F8C8D"}


ROOTS = ("top_candidates/top_top_candidates", "top_candidates", "unranked", "ranked")                      # dossier folders live in either tree


def find_folder(sym):
    """full path of the gene's dossier folder <rank>_<SYM>, in top_candidates/ or unranked/"""
    for r in ROOTS:
        d = f"{GENES}/{r}"
        hit = [x for x in sorted(os.listdir(d)) if x.endswith("_" + sym)] if os.path.isdir(d) else []
        if not hit and os.path.isdir(d):                      # an AGI for a folder named by its catalog symbol
            hit = [x for x in sorted(os.listdir(d)) if os.path.exists(f"{d}/{x}/candidate.json")
                   and json.load(open(f"{d}/{x}/candidate.json")).get("gene", "").upper() == sym.upper()]
        if hit: return f"{d}/{hit[0]}"
    if os.path.isdir(sym):                                    # a folder path (a dossier nested in another: CRK cluster, SIGE)
        return os.path.abspath(sym)
    import dossier_paths as DP                                # any depth (dossier_paths), symbol or AGI
    d = DP.dossier_folders().get(sym)
    if d: return d
    raise FileNotFoundError(f"no dossier folder for {sym} in {ROOTS}")


def te_group(rmclass):
    c = str(rmclass)
    for k in ("LTR", "LINE", "SINE", "RC"):
        if c.startswith(k):
            return k
    return "DNA" if c.startswith("DNA") else "Other"


def merge(iv):
    iv = sorted(iv); out = []
    for s, e in iv:
        if out and s <= out[-1][1] + 50:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def gene_arrow(ax, x0, x1, y, strand, col, h=0.34):
    """gene block with an arrowhead at its 3' end"""
    head = min(abs(x1 - x0) * 0.25, 700)
    if strand == "+":
        pts = [(x0, y - h / 2), (x1 - head, y - h / 2), (x1, y), (x1 - head, y + h / 2), (x0, y + h / 2)]
    else:
        pts = [(x1, y - h / 2), (x0 + head, y - h / 2), (x0, y), (x0 + head, y + h / 2), (x1, y + h / 2)]
    ax.add_patch(Polygon(pts, closed=True, fc=col, ec="none"))


def diagram(sym, c, folder, G, sy, L, M, R, flank=12000):
    """Where the insertion lands and what it is: A) the Col-0 locus with the insertion point; B) the carrier allele, the
    inserted block to scale (TE fragments + the TAIR10 genes it copies) with the downstream genes shifted by its length."""
    pos = c["pos"]; name = lambda g: (sy.get(g) if isinstance(sy.get(g), str) and sy.get(g) else g)
    win = G[(G.chrom == c["chrom"]) & (G.end >= pos - flank) & (G.start <= pos + flank)].copy()
    fig, (a, b) = plt.subplots(2, 1, figsize=(11, 4.6), sharex=True, gridspec_kw=dict(height_ratios=[1, 1.7], hspace=0.18))
    xlo, xhi = -flank, L + flank
    for ax in (a, b):
        ax.set_xlim(xlo, xhi); ax.set_yticks([])
        for sp in ("top", "right", "left"): ax.spines[sp].set_visible(False)
    # A: reference
    for g in win.itertuples():
        x0, x1 = g.start - pos, g.end - pos
        if x1 < xlo or x0 > flank: continue
        col = "#B2182B" if g.gene == c["gene"] else "#8C8C8C"
        gene_arrow(a, max(x0, xlo), min(x1, flank), 0, g.strand, col)
        a.text((max(x0, xlo) + min(x1, flank)) / 2, 0.4, name(g.gene), ha="center", va="bottom", fontsize=7.5, color=col)
    a.axvline(0, color="#1F618D", lw=1.3); a.set_ylim(-0.7, 1.0)
    a.annotate(f"insertion site  {c['chrom']}:{pos:,}", (0, -0.62), ha="left", va="center", fontsize=8, color="#1F618D", xytext=(4, 0), textcoords="offset points")
    a.text(xlo, 0.95, "Col-0 reference", fontsize=8.5, color="#444", va="top")
    # B: carrier allele
    b.set_ylim(-3.4, 1.0)
    for g in win.itertuples():
        x0, x1 = g.start - pos, g.end - pos
        col = "#B2182B" if g.gene == c["gene"] else "#8C8C8C"
        if x1 <= 0:                                                  # left of the site: unchanged
            gene_arrow(b, max(x0, xlo), x1, 0, g.strand, col); b.text((max(x0, xlo) + x1) / 2, 0.4, name(g.gene), ha="center", va="bottom", fontsize=7.5, color=col)
        elif x0 >= 0 and x0 - 0 <= flank:                            # right of the site: shifted by the insertion length
            gene_arrow(b, x0 + L, min(x1, flank) + L, 0, g.strand, col)
            b.text((x0 + min(x1, flank)) / 2 + L, 0.4, name(g.gene), ha="center", va="bottom", fontsize=7.5, color=col)
            a_y = 0
    b.add_patch(Rectangle((0, -0.25), L, 0.5, fc="#EAEAEA", ec="#999", lw=0.6))
    for r in (M.itertuples() if len(M) else []):
        col = "#B5B5B5" if not r.is_te else TE_COL[te_group(r.rmclass)]
        b.add_patch(Rectangle((max(r.b, 0), -0.25), min(r.e, L) - max(r.b, 0), 0.5, fc=col, ec="none"))
    b.text(L / 2, 0.4, f"inserted sequence  {L:,} bp", ha="center", va="bottom", fontsize=8.5, color="#333")
    top = [r for r in R if r["cov"] >= 0.03 * L][:5]
    for i, r in enumerate(top):
        y = -0.95 - 0.5 * i
        for s_, e_ in r["segs"]:
            if e_ - s_ >= 150: gene_arrow(b, s_, e_, y, "+" if r["fwd"] else "-", "#1F618D" if r["local"] else "#B9770E", h=0.3)
        b.text(L + 0.005 * L, y, f"{r['label']} copy ({r['cov'] / L:.0%}, {r['pid']:.0f}% id)", va="center", fontsize=7.5, color="#444")
    b.axvline(0, color="#1F618D", lw=1.3, ymax=0.75); b.axvline(L, color="#1F618D", lw=1.3, ls=(0, (3, 3)), ymax=0.75)
    b.text(xlo, 0.95, "carrier allele", fontsize=8.5, color="#444", va="top")
    b.set_xlabel("bp from the insertion site in the Col-0 reference (carrier genes to the right of the insertion are shifted by its length)", fontsize=8.5)
    fig.subplots_adjust(left=0.03, right=0.98, top=0.97, bottom=0.12)
    base = f"{find_folder(sym)}/insertion_diagram"
    for ext in ("png", "pdf"):
        lib.save_unlinked(fig, f"{base}.{ext}", dpi=200)              # never write over a (hard-linked) file in place
    print(f"  wrote {base}.png")



GAF = f"{lib.GEA}/r2_gea_nonsnp/phase1_replication/results/cache/tair.gaf.gz"
TED = lib.TE_DERIVED_GENES                                       # panel-independent (TAIR10), shared
UNIPROT_CACHE = f"{lib.CONV_RESULTS_SHARED}/gene_protein_names_cache.json"   # panel-independent, shared


def gene_labels(genes, sy):
    """AGI -> 'AGI  SYMBOL · protein name (TE-derived)': symbol from the symbol cache, else the TAIR GAF; the name from the
    GAF, else the TE-derived-genes table, else UniProt (fetched once, cached in results/gene_protein_names_cache.json)."""
    import gzip, re, urllib.request, urllib.parse
    genes = set(genes); gsym, gname = {}, {}
    with gzip.open(GAF, "rt") as f:
        for line in f:
            if line.startswith("!"): continue
            c = line.split("\t")
            for x in [c[2]] + c[10].split("|"):
                x = x.upper()
                if x in genes: gsym.setdefault(x, c[2]); gname.setdefault(x, c[9])
    T = pd.read_csv(TED, usecols=["gene", "name", "te_derived"]).set_index("gene")
    try: up = json.load(open(UNIPROT_CACHE))
    except Exception: up = {}
    need = [g for g in genes if g not in up and not (gname.get(g) or (g in T.index and isinstance(T.name.get(g), str)))]
    if need:
        try:
            q = " OR ".join(f"gene:{g}" for g in need)
            url = "https://rest.uniprot.org/uniprotkb/search?" + urllib.parse.urlencode(
                {"query": f"({q}) AND organism_id:3702", "fields": "gene_oln,protein_name,reviewed", "format": "tsv", "size": 500})
            txt = urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "kmate-annot/1.0"}), timeout=60).read().decode()
            for l in txt.strip().split("\n")[1:]:
                f = l.split("\t"); m = re.search(r"AT[1-5CM]G\d{5}", f[0].upper())
                if m and m.group(0) in need and (m.group(0) not in up or f[2] == "reviewed"): up[m.group(0)] = f[1]
            for g in need: up.setdefault(g, "")
            json.dump(up, open(UNIPROT_CACHE, "w"), indent=0)
        except Exception as e:
            print(f"  UniProt lookup skipped ({e})")
    out = {}
    for g in genes:
        s_ = sy.get(g) if isinstance(sy.get(g), str) and sy.get(g) else gsym.get(g, "")
        s_ = "" if s_.upper() == g else s_
        nm = gname.get(g) or (T.name.get(g) if g in T.index and isinstance(T.name.get(g), str) else "") or up.get(g, "")
        nm = re.sub(r"\s*\(EC [^)]*\)", "", nm).split(" (")[0]
        if len(nm) > 48: nm = nm[:48].rsplit(" ", 1)[0] + " …"                         # cut at a word boundary
        ted = g in T.index and bool(T.te_derived.get(g))
        out[g] = "  ".join(x for x in (g, " · ".join(y for y in (s_, nm) if y)) if x) + ("  (TE-derived)" if ted else "")
    return out

FAMILY_ALIAS = {"ATCOPIA78": "ONSEN"}                       # common names of RepBase/TAIR10 families in the literature


def fam_name(f):
    """'ATCOPIA78LTR' / 'ATCOPIA78_I' / 'ATCOPIA78' -> 'ATCOPIA78 (ONSEN)'"""
    import re
    b = re.sub(r"_?(LTR|I|I-int)$", "", str(f))
    return f"{b} ({FAMILY_ALIAS[b]})" if b in FAMILY_ALIAS else b


def fam_part(f):
    import re
    return "LTR" if re.search(r"_?LTR$", str(f)) else "internal" if re.search(r"_I(-int)?$", str(f)) else ""


def tair_features():
    """TAIR10 genes + TE genes (gene rows), transposable elements (id, alias) and their fragments, Chr1-5."""
    g = pd.read_csv(lib.TAIR10_GENES_TE, sep="\t", header=None, comment="#",
                    names=["chrom", "src", "feat", "start", "end", "score", "strand", "frame", "attr"])
    g = g[g.chrom.isin(SC.CHROMS)]
    genes = g[g.feat.isin(["gene", "transposable_element_gene"])].assign(gene=lambda d: d.attr.str.extract(r"ID=([^;]+)")[0])
    te = g[g.feat == "transposable_element"].assign(te=lambda d: d.attr.str.extract(r"ID=([^;]+)")[0],
                                                     alias=lambda d: d.attr.str.extract(r"Alias=([^;]+)")[0])
    frag = g[g.feat == "transposon_fragment"].assign(te=lambda d: d.attr.str.extract(r"Parent=([^;]+)")[0])
    return genes, te, frag.merge(te[["te", "alias"]], on="te", how="left")


def deletion_cargo(sym, FD, c, flank=3000, top=6):
    """What a deletion removes: A) the Col-0 locus (genes, TAIR10 TE fragments, deleted span); B) the deleted sequence with
    its RepeatMasker track and the other TAIR10 TE copies it matches."""
    chrom, pos = c["chrom"], c["pos"]
    vf = pysam.VariantFile(lib.panel_vcf(chrom))                       # the panel version's VCF (KMATE_PANEL)
    recs = [(r.ref, a) for r in vf.fetch(chrom, pos - 1, pos) if r.pos == pos for a in (r.alts or ())]
    REF, ALT = next((r, a) for r, a in recs if len(r) == c["ref_len"] and len(a) == c["alt_len"])
    i, j = SC.inserted_span(ALT, REF)                                  # REF[i:len(REF)-j] is the deleted sequence
    dseq = REF[i:len(REF) - j]; L = len(dseq); d0 = pos + i; d1 = d0 + L - 1
    U = pd.read_csv(f"{lib.CONV_RESULTS}/gea_sv_unit_cargo.csv", usecols=["unit", "key"], low_memory=False)   # the panel version's
    u = U[U.unit == c["unit"]]
    M = SC.mask_fragments([u.key.iloc[0]]) if len(u) else pd.DataFrame()
    if len(M):                                                         # whole-allele 1-based -> 0-based on the deleted sequence
        M = M.assign(b=M.qbeg - 1 - i, e=M.qend - i).sort_values("b"); M = M[(M.e > 0) & (M.b < L)]
    genes, TE, FR = tair_features()
    # LTR-LTR identity, when the deleted sequence is bounded by two LTRs of one family
    ltr_id = None
    LT = M[M.is_te & M.family.map(fam_part).eq("LTR")] if len(M) else M
    if len(LT) >= 2 and fam_name(LT.family.iloc[0]) == fam_name(LT.family.iloc[-1]) and LT.b.iloc[0] < 0.1 * L and LT.e.iloc[-1] > 0.9 * L:
        a_, z_ = LT.iloc[0], LT.iloc[-1]
        with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR", "/tmp")) as td:
            open(f"{td}/a.fa", "w").write(f">a\n{dseq[max(a_.b, 0):a_.e]}\n"); open(f"{td}/z.fa", "w").write(f">z\n{dseq[z_.b:min(z_.e, L)]}\n")
            o = subprocess.run([BLASTN, "-task", "blastn", "-query", f"{td}/a.fa", "-subject", f"{td}/z.fa", "-dust", "no",
                                "-outfmt", "6 pident length"], capture_output=True, text=True).stdout.split("\n")[0].split()
        if o: ltr_id = (float(o[0]), int(o[1]))
    # other TAIR10 TE copies of the deleted sequence
    with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR", "/tmp")) as td:
        open(f"{td}/q.fa", "w").write(f">del\n{dseq}\n")
        out = subprocess.run([BLASTN, "-task", "blastn", "-query", f"{td}/q.fa", "-subject", SC.REF_FA, "-evalue", "1e-10",
                              "-perc_identity", "80", "-dust", "no", "-max_hsps", "500", "-outfmt", "6 qstart qend sseqid sstart send pident length"],
                             capture_output=True, text=True).stdout
    H = pd.DataFrame([l.split("\t") for l in out.strip().split("\n") if l], columns=["qs", "qe", "chr", "ss", "se", "pid", "len"])
    for k in ("qs", "qe", "ss", "se", "len"): H[k] = H[k].astype(int)
    H["pid"] = H.pid.astype(float); H["lo"] = H[["ss", "se"]].min(axis=1); H["hi"] = H[["ss", "se"]].max(axis=1)
    H = H[(H.len >= 100) & ~((H.chr == chrom) & (H.hi >= d0 - 50) & (H.lo <= d1 + 50))]
    rows = []
    for t in TE.itertuples():
        h = H[(H.chr == t.chrom) & (H.hi >= t.start) & (H.lo <= t.end)]
        if not len(h): continue
        segs = merge([[a, b] for a, b in zip(h.qs, h.qe)]); cov = sum(e - s + 1 for s, e in segs)
        rows.append(dict(te=t.te, alias=t.alias, chrom=t.chrom, start=t.start, segs=segs, cov=cov, pid=float(np.average(h.pid, weights=h.len))))
    R = sorted(rows, key=lambda r: -r["cov"])
    n_full = sum(r["cov"] >= 0.8 * L for r in R)
    R = R[:top]
    # figure
    n = max(len(R), 1)
    fig, (a, b) = plt.subplots(2, 1, figsize=(11, 3.4 + 0.3 * n), gridspec_kw=dict(height_ratios=[2.0, 1.2 + 0.3 * n], hspace=0.55))
    xlo, xhi = d0 - flank, d1 + flank
    a.set_xlim(xlo, xhi); a.set_ylim(-1.9, 1.6); a.set_yticks([])
    for g in genes[(genes.chrom == chrom) & (genes.end >= xlo) & (genes.start <= xhi)].itertuples():
        col = "#B2182B" if g.gene == c["gene"] else ("#C8C8C8" if g.feat == "transposable_element_gene" else "#8C8C8C")
        x0, x1 = max(g.start, xlo), min(g.end, xhi)
        gene_arrow(a, x0, x1, 0.55, g.strand, col, h=0.3)
        a.text((x0 + x1) / 2, 0.8, g.gene + ("  (TE gene)" if g.feat == "transposable_element_gene" else ""), ha="center", va="bottom", fontsize=7.5, color=col)
    a.text(xlo, 1.6, "Col-0 reference: TAIR10 genes", fontsize=8, color="#444", va="top")
    fw = FR[(FR.chrom == chrom) & (FR.end >= xlo) & (FR.start <= xhi)]
    for f in fw.itertuples():
        a.add_patch(Rectangle((max(f.start, xlo), -0.45), min(f.end, xhi) - max(f.start, xlo), 0.3, fc="#E6B0AA", ec="none"))
    for t, d in fw.groupby("te"):
        a.text(max(d.start.min(), xlo), -0.55, f"{t}  {fam_name(d.alias.iloc[0])}", fontsize=7.5, color="#922B21", va="top")
    a.text(xlo, -0.05, "TAIR10 TE fragments", fontsize=8, color="#444", va="bottom")
    a.plot([d0, d1], [-1.6, -1.6], color="#1F618D", lw=2.5, solid_capstyle="butt")
    a.text((d0 + d1) / 2, -1.45, f"deleted in carriers: {chrom}:{d0:,}-{d1:,} ({L:,} bp)", ha="center", va="bottom", fontsize=8, color="#1F618D")
    for x in (d0, d1): a.axvline(x, color="#1F618D", lw=0.6, ls=(0, (3, 3)))
    a.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    a.set_xlabel(f"{chrom} position (TAIR10)", fontsize=8.5)
    b.set_xlim(0, L * 1.32); b.set_ylim(-(n + 0.6), 1.3); b.set_yticks([])
    b.set_xticks([t for t in b.get_xticks() if 0 <= t <= L])
    b.add_patch(Rectangle((0, 0.15), L, 0.45, fc="#EEEEEE", ec="none"))
    for r in (M.itertuples() if len(M) else []):
        col = "#B5B5B5" if not r.is_te else TE_COL[te_group(r.rmclass)]
        x0, x1 = max(r.b, 0), min(r.e, L)
        b.add_patch(Rectangle((x0, 0.15), x1 - x0, 0.45, fc=col, ec="white", lw=0.4))
        if x1 - x0 >= 0.06 * L:                                        # family named once in the row label when there is one
            one_fam = M[M.is_te].family.map(fam_name).nunique() == 1
            b.text((x0 + x1) / 2, 0.68, (fam_part(r.family) if one_fam else f"{fam_name(r.family)} {fam_part(r.family)}").strip()
                   + f" ({r.div:.1f}% div.)", ha="center", va="bottom", fontsize=7, color="#333")
    fams = M[M.is_te].family.map(fam_name).unique() if len(M) else []
    b.text(-0.01 * L, 0.38, "RepeatMasker" + (f": {fams[0]}" if len(fams) == 1 else ""), ha="right", va="center", fontsize=8, color="#444")
    if ltr_id:
        b.text(L * 1.01, 0.38, f"LTR-LTR identity {ltr_id[0]:.1f}% ({ltr_id[1]} bp)", ha="left", va="center", fontsize=7, color="#555")
    for k, r in enumerate(R):
        y = -(k + 0.5)
        for s, e in r["segs"]:
            b.add_patch(Rectangle((s, y - 0.17), e - s + 1, 0.34, fc="#B9770E", ec="none"))
        b.text(-0.01 * L, y, f"{r['te']}  {fam_name(r['alias'])}  {r['chrom']}:{r['start']:,}", ha="right", va="center", fontsize=7.5, color="#333")
        b.text(L * 1.01, y, f"{r['cov'] / L:.0%} of deleted seq., {r['pid']:.0f}% identity", ha="left", va="center", fontsize=7, color="#555")
    if not R:
        b.text(0.5 * L, -0.5, "no other TAIR10 TE copy (>= 80% identity, >= 100 bp)", ha="center", fontsize=8, color="#777")
    b.set_xlabel(f"position in the deleted Col-0 sequence (bp); rows: other TAIR10 TE copies it matches "
                 f"({n_full} cover >= 80% of it; top {len(R)} shown)", fontsize=8.5)
    for ax in (a, b):
        for s_ in ("top", "right", "left"): ax.spines[s_].set_visible(False)
    b.annotate(f"{sym}: {L:,} bp of Col-0 deleted at {chrom}:{d0:,}; {len(set(x for _, x in recs))} distinct ALT alleles at the site, the lead's drawn",
               (0.0, 1.0), xycoords="axes fraction", xytext=(0, 26), textcoords="offset points", va="bottom", fontsize=8, color="#555")
    handles = [Rectangle((0, 0), 1, 1, fc=v) for v in TE_COL.values()] + [Rectangle((0, 0), 1, 1, fc="#B5B5B5")]
    b.legend(handles, list(TE_COL) + ["simple repeat"], ncol=7, fontsize=7, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.5 / (1 + 0.25 * n)))
    base = f"{FD}/cargo"
    for ext in ("png", "pdf"):
        lib.save_unlinked(fig, f"{base}.{ext}", dpi=200, bbox_inches="tight", pad_inches=0.05)
    print(f"{sym}: {L} bp deleted ({chrom}:{d0}-{d1}), {len(M)} RM fragments, LTR-LTR {ltr_id}, {n_full} TAIR10 TE copies >= 80% -> {base}.png")
    for r in (M.itertuples() if len(M) else []):
        print(f"   RM {r.b}-{r.e} {r.family} {r.rmclass} div {r.div}")
    for r in R:
        print(f"   {r['te']} {r['alias']} {r['chrom']}:{r['start']}: {r['cov']} bp ({r['cov']/L:.0%}), {r['pid']:.1f}% id")


def insertion_cargo(c):
    """(alts, L, M, R, G, sy) for an insertion candidate: the panel ALT alleles at the site, the inserted length, its
    RepeatMasker fragments (insertion coordinates b..e), the TAIR10 genes it copies (top 8 by coverage: gene, label,
    sym, segs, cov, pid, local, fwd, gcov = share of the gene body covered), the gene table and the symbol cache. Also used by candidate_evidence_figure.py."""
    vf = pysam.VariantFile(lib.panel_vcf(c["chrom"]))                 # the panel version's VCF (KMATE_PANEL)
    alts = [(len(r.ref), a) for r in vf.fetch(c["chrom"], c["pos"] - 1, c["pos"]) if r.pos == c["pos"] for a in (r.alts or ())
            if len(a) - len(r.ref) >= 50]
    pick = [a for rl, a in alts if len(a) == c["alt_len"]] or [a for _, a in alts]
    alt = pick[0]; ins = alt[c["ref_len"]:]; L = len(ins)
    # repeat masker, rep record of the event
    U = pd.read_csv(f"{lib.CONV_RESULTS}/gea_sv_unit_cargo.csv", usecols=["unit", "key", "cls8"], low_memory=False)
    u = U[U.unit == c["unit"]]
    key = u.key.iloc[0].replace("|", "|") if len(u) else None
    M = SC.mask_fragments([key]) if key else pd.DataFrame()
    if len(M):
        M = M.assign(b=M.qbeg - c["ref_len"], e=M.qend - c["ref_len"]); M = M[(M.e > 0)]
    # blastn vs TAIR10
    with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR", "/tmp")) as td:
        open(f"{td}/q.fa", "w").write(f">ins\n{ins}\n")
        out = subprocess.run([BLASTN, "-task", "blastn", "-query", f"{td}/q.fa", "-subject", SC.REF_FA, "-evalue", "1e-10",
                              "-perc_identity", "80", "-dust", "no", "-max_hsps", "200", "-outfmt", "6 qstart qend sseqid sstart send pident length"],
                             capture_output=True, text=True).stdout
    H = pd.DataFrame([l.split("\t") for l in out.strip().split("\n") if l], columns=["qs", "qe", "chr", "ss", "se", "pid", "len"])
    for k in ("qs", "qe", "ss", "se", "len"): H[k] = H[k].astype(int)
    H["pid"] = H.pid.astype(float); H["lo"] = H[["ss", "se"]].min(axis=1); H["hi"] = H[["ss", "se"]].max(axis=1)
    G = lib.load_genes(); sy = {}
    try:
        sy = json.load(open(f"{lib.CONV_RESULTS_SHARED}/gene_symbols_cache.json"))   # panel-independent, shared
    except Exception:
        pass
    rows = []
    for g in G.itertuples():
        h = H[(H.chr == g.chrom) & (H.hi >= g.start) & (H.lo <= g.end) & (H.len >= 100)]
        if not len(h):
            continue
        segs = merge([[a, b] for a, b in zip(h.qs, h.qe)])
        cov = sum(e - s + 1 for s, e in segs)
        near = g.chrom == c["chrom"] and abs((g.start + g.end) / 2 - c["pos"]) <= LOCAL_KB
        nm = sy.get(g.gene) if isinstance(sy.get(g.gene), str) else g.gene
        fwd = np.average(((h.se >= h.ss) == (g.strand == "+")).astype(float), weights=h.len) >= 0.5   # copy reads left -> right along the insertion
        gsegs = merge([[max(x, g.start), min(y, g.end)] for x, y in zip(h.lo, h.hi)])     # the gene body the copy covers
        gcov = sum(e - s + 1 for s, e in gsegs) / (g.end - g.start + 1)
        rows.append(dict(gene=g.gene, label=nm or g.gene, segs=segs, cov=cov, pid=float(np.average(h.pid, weights=h.len)), local=near,
                         fwd=bool(fwd), gcov=gcov))
    R = sorted(rows, key=lambda r: -r["cov"])[:8]
    LB = gene_labels([r["gene"] for r in R], sy)
    for r in R: r["sym"] = r["label"]; r["label"] = LB.get(r["gene"], r["label"])
    return alts, L, M, R, G, sy


def one(sym):
    FD = find_folder(sym); folder = os.path.basename(FD)
    c = json.load(open(f"{FD}/candidate.json"))
    if c["vclass"] == "sv" and c["ref_len"] - c["alt_len"] >= 50:
        return deletion_cargo(sym, FD, c)
    if not (c["vclass"] == "sv" and c["alt_len"] > c["ref_len"]):
        print(f"{sym}: not an SV insertion or deletion ({c['vclass']} {c['ref_len']}/{c['alt_len']})")
        return
    alts, L, M, R, G, sy = insertion_cargo(c)
    # figure
    n = max(len(R), 1)
    fig, ax = plt.subplots(figsize=(11, 1.5 + 0.34 * n))
    ax.set_xlim(0, L * 1.32); ax.set_xticks([t for t in ax.get_xticks() if 0 <= t <= L]); ax.set_ylim(-(n + 1.2), 1.3)
    ax.add_patch(Rectangle((0, 0.15), L, 0.45, fc="#EEEEEE", ec="none"))               # the insertion itself
    for r in (M.itertuples() if len(M) else []):
        col = "#B5B5B5" if not r.is_te else TE_COL[te_group(r.rmclass)]
        ax.add_patch(Rectangle((max(r.b, 0), 0.15), min(r.e, L) - max(r.b, 0), 0.45, fc=col, ec="none"))
    ax.text(-0.01 * L, 0.38, "RepeatMasker", ha="right", va="center", fontsize=8, color="#444")
    for i, r in enumerate(R):
        y = -(i + 0.5)
        for s, e in r["segs"]:
            ax.add_patch(Rectangle((s, y - 0.17), e - s + 1, 0.34, fc="#1F618D" if r["local"] else "#B9770E", ec="none"))
        ax.text(-0.01 * L, y, f"{r['label']}", ha="right", va="center", fontsize=8, color="#333")
        ax.text(L * 1.01, y, f"{r['cov'] / L:.0%} of insertion, {r['pid']:.0f}% identity" + ("  (local)" if r["local"] else ""),
                ha="left", va="center", fontsize=7, color="#555")
    if not R:
        ax.text(0.5 * L, -0.8, "no TAIR10 gene match (>= 80% identity, >= 100 bp)", ha="center", fontsize=8, color="#777")
    ax.set_yticks([]); ax.set_xlabel("position in the inserted sequence (bp)", fontsize=9)
    for sp in ("top", "right", "left"): ax.spines[sp].set_visible(False)
    ax.annotate(f"{sym}: {L:,} bp insertion at {c['chrom']}:{c['pos']:,}; {len(set(a for _, a in alts))} distinct ALT alleles at the site, one drawn",
                (0.0, 1.0), xycoords="axes fraction", va="bottom", fontsize=8, color="#555")
    handles = [Rectangle((0, 0), 1, 1, fc=v) for v in TE_COL.values()] + [Rectangle((0, 0), 1, 1, fc="#B5B5B5")]
    ax.legend(handles, list(TE_COL) + ["simple repeat"], ncol=7, fontsize=7, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.28))
    fig.subplots_adjust(left=0.13, right=0.98, top=0.9, bottom=0.25)
    base = f"{find_folder(sym)}/cargo"
    for ext in ("png", "pdf"):
        lib.save_unlinked(fig, f"{base}.{ext}", dpi=200, bbox_inches="tight", pad_inches=0.05)   # row labels carry gene names
    diagram(sym, c, folder, G, sy, L, M, R)
    print(f"{sym}: {L} bp, {len(M)} RM fragments, {len(R)} TAIR10 genes matched -> {base}.png")
    for r in R:
        print(f"   {r['gene']} ({r['label']}): {r['cov']} bp ({r['cov']/L:.0%}), {r['pid']:.0f}% id, {'local' if r['local'] else 'elsewhere'}")


if __name__ == "__main__":
    for s in sys.argv[1:]:
        one(s)
