#!/usr/bin/env python
"""What each SV event of the CRK cluster is made of, and where each SV site sits -- tags for the tube / flow maps.

  site_location   where a site sits by the project's location rule (lib.locate): which gene body / promoter (1 kb), a TE,
                  or which two genes it lies between
  event_content   for the event's commonest allele record:
                  inserted / replacing sequence (ALT minus its anchor base): blastn against the TAIR10 genome (as
                  convergence/plot_sv_cargo.py: -task blastn, evalue 1e-10, >= 80% identity, dust off), hits assigned to
                  the TAIR10 genes, TE genes and transposable elements they overlap; a gene / TE is reported when its hits
                  cover >= MIN_BP of the query. "local" = the matched copy lies inside the cluster region
                  deleted / replaced Col-0 sequence (REF minus anchor): the TAIR10 genes, TE genes and TEs it overlaps
Shared constants (sv_content: blastn path, TAIR10 fasta; lib: annotation) are read only.
env: kmate (+ novelseq blastn).
"""
import os, sys, json, subprocess, tempfile
import numpy as np, pandas as pd

GS = "/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection"
CONV = f"{GS}/genes/convergence"
for p in (CONV, GS):
    if p not in sys.path: sys.path.insert(0, p)
import lib                                                        # noqa: E402
import sv_content as SC                                           # noqa: E402

BLASTN = f"{SC.NOVEL}/blastn"
MIN_BP = 100


def tair_features():
    """TAIR10 genes and TE genes (gene rows), transposable elements (id, family alias), Chr1-5 (as plot_sv_cargo)."""
    g = pd.read_csv(lib.TAIR10_GENES_TE, sep="\t", header=None, comment="#",
                    names=["chrom", "src", "feat", "start", "end", "score", "strand", "frame", "attr"])
    g = g[g.chrom.isin(SC.CHROMS)]
    genes = g[g.feat.isin(["gene", "transposable_element_gene"])].assign(gene=lambda d: d.attr.str.extract(r"ID=([^;]+)")[0])
    te = g[g.feat == "transposable_element"].assign(te=lambda d: d.attr.str.extract(r"ID=([^;]+)")[0],
                                                     alias=lambda d: d.attr.str.extract(r"Alias=([^;]+)")[0])
    return genes, te


def symbols():
    try:
        return json.load(open(f"{lib.CONV_RESULTS_SHARED}/gene_symbols_cache.json"))   # panel-independent, shared
    except Exception:
        return {}


def site_location(d, sym):
    """Where a site sits, by the project's location rule (`lib.locate` via `screen_sig_blocks.classify`: an SV by its two
    flanking bases, read from the SV catalogue by unit; promoter <= 1 kb, nearest TSS; TE-derived TAIR "genes" are not
    genes). d: the site's units (unit, chrom, pos, ref_len, alt_len); the highest-priority call of its units is shown."""
    sys.path.insert(0, f"{GS}/genes/dissection")
    import screen_sig_blocks as S
    name = lambda g: sym.get(g, g)
    C = S.classify(d[["unit", "chrom", "pos", "ref_len", "alt_len"]].reset_index(drop=True))[0]
    r = C.loc[C.tier.str[0].astype(int).idxmin()]
    if r.tier in ("1_CDS", "2_UTR", "5_intron"): return f"in {name(r.gene)} ({r.region})"
    if r.tier == "3_promoter": return f"{name(r.gene)} promoter"
    G = lib.location_genes(); G = G[G.chrom == r.chrom]
    left = G[G.end < r.loc_lo].sort_values("end").tail(1); right = G[G.start > r.loc_hi].sort_values("start").head(1)
    btw = "between " + " and ".join(name(g) for g in list(left.gene) + list(right.gene))
    return ("TE, " if r.tier == "6_TE" else "") + btw


def _union(iv):
    iv = sorted(iv); tot, cur = 0, None
    for a, b in iv:
        if cur is None or a > cur[1]: tot += 0 if cur is None else cur[1] - cur[0] + 1; cur = [a, b]
        else: cur[1] = max(cur[1], b)
    return tot + (cur[1] - cur[0] + 1 if cur else 0)


def blast_content(seq, genes, te, sym, lo, hi, chrom):
    """genes / TE genes / TE families the sequence copies (>= MIN_BP of the query covered)."""
    if len(seq) < 50: return []
    with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR", "/tmp")) as td:
        open(f"{td}/q.fa", "w").write(f">q\n{seq}\n")
        out = subprocess.run([BLASTN, "-task", "blastn", "-query", f"{td}/q.fa", "-subject", SC.REF_FA, "-evalue", "1e-10",
                              "-perc_identity", "80", "-dust", "no", "-max_hsps", "500",
                              "-outfmt", "6 qstart qend sseqid sstart send pident length"], capture_output=True, text=True).stdout
    H = pd.DataFrame([l.split("\t") for l in out.strip().split("\n") if l], columns=["qs", "qe", "chr", "ss", "se", "pid", "len"])
    if not len(H): return []
    for k in ("qs", "qe", "ss", "se", "len"): H[k] = H[k].astype(int)
    H["pid"] = H.pid.astype(float); H["lo"] = H[["ss", "se"]].min(axis=1); H["hi"] = H[["ss", "se"]].max(axis=1)
    rows = []
    for kind, F in (("gene", genes), ("te", te)):
        hits = {}                                            # feature row -> list of (qs, qe, pid): per-hit overlap lookup
        for c, h in H.groupby("chr"):
            Fc = F[F.chrom == c]
            st, en = Fc.start.to_numpy(), Fc.end.to_numpy()
            for r in h.itertuples():
                for k in np.where((st <= r.hi) & (en >= r.lo))[0]:
                    hits.setdefault(Fc.index[k], []).append((r.qs, r.qe, r.pid))
        for k, hh in hits.items():
            cov = _union([(a, b) for a, b, _ in hh])
            if cov < MIN_BP: continue
            f = F.loc[k]
            local = f.chrom == chrom and f.end >= lo and f.start <= hi
            pid = max(p for _, _, p in hh)
            if kind == "gene":
                is_te = f.feat == "transposable_element_gene"
                lab = ("TE gene " if is_te else "") + sym.get(f.gene, f.gene)
                rows.append(dict(kind="te_gene" if is_te else "gene", label=lab, cov=cov, pid=pid, local=local))
            else:
                rows.append(dict(kind="te", label=str(f.alias) if isinstance(f.alias, str) else f.te, cov=cov, pid=pid, local=local))
    return rows


def overlap_content(chrom, p0, p1, genes, te, sym):
    """TAIR10 genes / TE genes / TEs a Col-0 span overlaps (what a deletion removes)."""
    rows = []
    for f in genes[(genes.chrom == chrom) & (genes.start <= p1) & (genes.end >= p0)].itertuples():
        is_te = f.feat == "transposable_element_gene"
        rows.append(dict(kind="te_gene" if is_te else "gene", label=("TE gene " if is_te else "") + sym.get(f.gene, f.gene),
                         cov=min(p1, f.end) - max(p0, f.start) + 1, pid=100.0, local=True))
    for f in te[(te.chrom == chrom) & (te.start <= p1) & (te.end >= p0)].itertuples():
        rows.append(dict(kind="te", label=str(f.alias), cov=min(p1, f.end) - max(p0, f.start) + 1, pid=100.0, local=True))
    return rows


def summarise(rows, L, verb):
    """one short tag: protein-coding gene copies first (with coverage and identity), then TE families."""
    if not rows: return f"{verb}: no TAIR10 gene / TE match"
    R = pd.DataFrame(rows).sort_values("cov", ascending=False)
    R = R.drop_duplicates("label")
    g = R[R.kind == "gene"].head(3); t = R[R.kind != "gene"].head(2)
    parts = [f"{r.label} {r.cov / 1e3:.1f} kb {r.pid:.0f}%" + (" local" if r.local else "") for r in g.itertuples()]
    parts += [f"{r.label}" for r in t.itertuples()]
    return f"{verb}: " + "; ".join(parts)


def event_content(chrom, rec, genes, te, sym, lo, hi):
    """tag for one event from its commonest allele record (pos, ref_len, alt_len, alt)."""
    pos, rl, al, alt = int(rec["pos"]), int(rec["ref_len"]), int(rec["alt_len"]), str(rec["alt"])
    tags = []
    if al > 1:                                                   # carriers' sequence not in Col-0
        tags.append(summarise(blast_content(alt[1:], genes, te, sym, lo, hi, chrom), al - 1, "carries"))
    if rl > 1:                                                   # Col-0 sequence the carriers lack
        tags.append(summarise(overlap_content(chrom, pos + 1, pos + rl - 1, genes, te, sym), rl - 1, "removes"))
    return " | ".join(tags)


def blast_segments(seq, genes, te, sym):
    """per blastn hit of the sequence (positions on the query): what it overlaps in TAIR10, one row per (hit, feature),
    kind gene / te_gene / te; the hit's best feature first (protein-coding gene > TE family > TE gene). For drawing what an
    insertion carries, to scale."""
    if len(seq) < 50: return pd.DataFrame(columns=["qs", "qe", "kind", "label", "pid"])
    with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR", "/tmp")) as td:
        open(f"{td}/q.fa", "w").write(f">q\n{seq}\n")
        out = subprocess.run([BLASTN, "-task", "blastn", "-query", f"{td}/q.fa", "-subject", SC.REF_FA, "-evalue", "1e-10",
                              "-perc_identity", "80", "-dust", "no", "-max_hsps", "500",
                              "-outfmt", "6 qstart qend sseqid sstart send pident length"], capture_output=True, text=True).stdout
    H = pd.DataFrame([l.split("\t") for l in out.strip().split("\n") if l], columns=["qs", "qe", "chr", "ss", "se", "pid", "len"])
    rows = []
    if not len(H): return pd.DataFrame(columns=["qs", "qe", "kind", "label", "pid"])
    for k in ("qs", "qe", "ss", "se", "len"): H[k] = H[k].astype(int)
    H["pid"] = H.pid.astype(float); H["lo"] = H[["ss", "se"]].min(axis=1); H["hi"] = H[["ss", "se"]].max(axis=1)
    rank = {"gene": 0, "te": 1, "te_gene": 2}                    # a TE family name says more than a TE-gene id
    for c, h in H.groupby("chr"):
        Gc, Tc = genes[genes.chrom == c], te[te.chrom == c]
        for r in h.itertuples():
            hit = []
            for f in Gc[(Gc.start <= r.hi) & (Gc.end >= r.lo)].itertuples():
                is_te = f.feat == "transposable_element_gene"
                hit.append(("te_gene" if is_te else "gene", ("TE gene " if is_te else "") + sym.get(f.gene, f.gene)))
            for f in Tc[(Tc.start <= r.hi) & (Tc.end >= r.lo)].itertuples():
                hit.append(("te", str(f.alias) if isinstance(f.alias, str) else f.te))
            if hit:
                kind, lab = sorted(hit, key=lambda x: rank[x[0]])[0]
                rows.append(dict(qs=min(r.qs, r.qe), qe=max(r.qs, r.qe), kind=kind, label=lab, pid=r.pid))
    return pd.DataFrame(rows)
