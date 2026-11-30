#!/usr/bin/env python
"""Which transcription factors are MEASURED to bind the sequence a candidate variant changes -- DAP-seq, not motifs.

Motif scans (tfbs_turnover.py) say which TF *family* could read a site; DAP-seq (O'Malley et al. 2016, Plant Cistrome
Database, neomorph.salk.edu/dap_web) measured in-vitro binding of ~530 Arabidopsis TFs to Col-0 genomic DNA, so a peak
over the variant is direct evidence that that TF binds the reference sequence there. Two DNA sources per TF where
available: `col` (native, methylation kept) and `colamp` (PCR-amplified, methylation removed); a TF counts as binding
if either has a peak. Peaks are the published GEM events (201 bp around the summit), TAIR10 = our coordinates.

What it can and cannot say:
  * the REF footprint [pos, pos + ref_len - 1] is what a deletion removes, so a peak there is binding the deletion
    carriers LOSE; for an insertion only the insertion point is in the reference -- binding the inserted sequence
    might ADD is invisible to Col-0 DAP-seq;
  * in vitro: a peak means the TF can bind the naked sequence, not that it does in a given tissue or condition. That is
    what the TF annotation is for -- its GO terms (water deprivation, ABA, cold, heat, salt, osmotic, hypoxia) and its
    expression in 1001T rosettes (standard growth conditions): a stress-annotated TF that is quiet in rosettes is the
    pattern "binding that would only matter under stress".

Steps
  build                     parse the peak archive once        -> data/dapseq/dap_peaks.npz, dap_experiments.csv
  tfs                       annotate every DAP-seq TF          -> data/dapseq/dap_tfs.csv (GO stress flags, expression)
  query SYM [SYM ...]       candidates in genes/top_candidates or genes/unranked (their candidate.json)
        [--flank BP]        widen the footprint (default 0)
        [--no-background]   skip the matched-background percentile
  variants CSV FOLDER       several variants into one folder (columns label, chrom, pos, ref_len, alt_len, gene)
                            -> <FOLDER>/dapseq_<label>.{csv,png,pdf} and <FOLDER>/dapseq_variants.csv
                                                               -> <candidate folder>/dapseq.{csv,png,pdf} and a summary;
                                                                  one row per candidate in results/dapseq_candidates.csv
Background (query): the same count over tested GEA units of the same class (sv / smallindel) and region tier whose
REFERENCE footprint is within a factor of 1.5 of the candidate's (what DAP-seq can see), from results/gea_hit_landscape.csv.gz -- so "binds 12 TFs"
is read as a percentile of what comparable variants bind, not as a raw number (peaks are dense in promoters).

Running it for a candidate (any symbol with a folder in genes/top_candidates or genes/unranked):
    sbatch logs/jobs/dapseq.sbatch SYM [SYM ...]        (builds the peak table on first use; a few seconds per gene)
Not yet a step of candidate_dossier.py -- see genes/top_candidates/NOTE_dapseq.md.

Data: data/dapseq/raw/dap_download_may2016_peaks.zip and data/dapseq/_web/grid.json (the database's experiment table),
both downloaded 2026-10-12 from neomorph.salk.edu (gitignored data/). env: kmate. Compute node.
"""
import os, sys, json, zipfile, re, argparse
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
GEA = os.path.abspath(os.path.join(HERE, "..", ".."))
GENES = os.path.dirname(HERE)
sys.path.insert(0, HERE); sys.path.insert(0, GEA)
import lib                                                       # noqa: E402

DATA = f"{lib.PROJ}/data/dapseq"
ZIP = f"{DATA}/raw/dap_download_may2016_peaks.zip"
GRID = f"{DATA}/_web/grid.json"
PEAKS, EXPS, TFS = f"{DATA}/dap_peaks.npz", f"{DATA}/dap_experiments.csv", f"{DATA}/dap_tfs.csv"
EXPR = f"{lib.PROJ}/data/eqtl/expr_1001T_gene_summary_cpm.csv"      # the one expression rule (`lib.expression`)
RES = lib.CONV_RESULTS               # results{lib.VSUF} (KMATE_PANEL): gea_hit_landscape background, dapseq_candidates.csv
MIN_FRIP = 5.0                       # percent; the paper's quality bar (the database reports RiP in %)
PEAK_W = 201                         # GEM events are fixed 201 bp windows
MAX_ROWS = 40                        # figure: above this many bound TFs, one row per TF family
STRESS = {"GO:0009414": "water deprivation", "GO:0009737": "ABA", "GO:0009409": "cold", "GO:0009408": "heat",
          "GO:0009651": "salt", "GO:0006970": "osmotic", "GO:0001666": "hypoxia"}
# dossier roots: one tree for every panel version (2026-10-23)
ROOTS = ("top_candidates/top_top_candidates", "top_candidates/top_top_candidates/secondary", "top_candidates", "unranked",
         "ranked", "top_snps", "snps_candidate_ranked")


def build():
    E = pd.DataFrame(json.load(open(GRID))["data"])
    E["RiP"] = pd.to_numeric(E.RiP, errors="coerce"); E["nPeaks"] = pd.to_numeric(E.nPeaks, errors="coerce")
    E = E.rename(columns={"at_id": "tf_agi", "family_display": "family", "dna_source_unified": "dna"})
    E["tf_agi"] = E.tf_agi.str.upper()
    z = zipfile.ZipFile(ZIP)
    files = [n for n in z.namelist() if n.endswith("_GEM_events.narrowPeak")]
    rows, ch, st, ex = [], [], [], []
    for i, n in enumerate(sorted(files)):
        m = re.match(r"dap_data_v4/peaks/([^/]+)/([^/]+)/", n)
        name_rep = f"{m.group(1)}.{m.group(2)}"
        meta = E[E.name_rep == name_rep]
        if not len(meta):
            print(f"  no table row for {name_rep}; skipped"); continue
        r = meta.iloc[0]
        d = pd.read_csv(z.open(n), sep="\t", header=None, usecols=[0, 1, 2])
        d = d[d[0].isin([f"chr{k}" for k in range(1, 6)])]
        assert ((d[2] - d[1]) == PEAK_W).all(), f"{name_rep}: peak width is not {PEAK_W}"
        k = len(rows)
        rows.append(dict(exp=k, name_rep=name_rep, tf_agi=r.tf_agi, tf_name=m.group(2).rsplit("_col", 1)[0],
                         family=r.family, dna=r.dna, nPeaks=r.nPeaks, RiP=r.RiP, n_parsed=len(d),
                         passes=bool(r.RiP >= MIN_FRIP)))
        ch.append(d[0].str[3:].astype(np.int8).to_numpy()); st.append((d[1] + 1).to_numpy(np.int64)); ex.append(np.full(len(d), k, np.int32))
    X = pd.DataFrame(rows)
    ch, st, ex = np.concatenate(ch), np.concatenate(st), np.concatenate(ex)
    o = np.lexsort((st, ch))
    np.savez_compressed(PEAKS, chrom=ch[o], start=st[o], exp=ex[o])
    X.to_csv(EXPS, index=False)
    print(f"{len(X)} experiments ({int(X.passes.sum())} pass FRiP >= {MIN_FRIP}%), {X.tf_agi.nunique()} TFs, "
          f"{len(st):,} peaks -> {PEAKS}")


def tfs():
    import gea_go_enrichment as GE
    X = pd.read_csv(EXPS)
    T = GE.load_obo(f"{GE.CACHE}/go-basic.obo"); A = GE.ancestors(T); GO = GE.gene_go(T, A)
    S = X.groupby("tf_agi").agg(tf_name=("tf_name", "first"), family=("family", "first"),
                                dna=("dna", lambda s: ",".join(sorted(set(s)))), passes=("passes", "any")).reset_index()
    for t, lab in STRESS.items():
        S[f"go_{lab.replace(' ', '_')}"] = [t in GO.get(g, set()) for g in S.tf_agi]
    flag = [c for c in S.columns if c.startswith("go_")]
    S["stress_go"] = S[flag].apply(lambda r: ",".join(c[3:] for c in flag if r[c]), axis=1)
    S["is_stress_tf"] = S.stress_go != ""
    Ex = pd.read_csv(EXPR).set_index("gene")
    S["rosette_median_raw"] = S.tf_agi.map(Ex.median_cpm); S["rosette_frac_expr"] = S.tf_agi.map(Ex.frac_expr_noMU)
    S["rosette_quiet"] = S.rosette_frac_expr < 0.10
    S.to_csv(TFS, index=False)
    print(f"{len(S)} TFs; abiotic-stress GO: {int(S.is_stress_tf.sum())}; quiet in 1001T rosettes (< 10% of "
          f"accessions): {int(S.rosette_quiet.sum())}; both: {int((S.is_stress_tf & S.rosette_quiet).sum())} -> {TFS}")


class Peaks:
    """Bound passing experiments per footprint, from the sorted peak arrays (peaks are fixed-width windows)."""
    def __init__(self):
        P = np.load(PEAKS); X = pd.read_csv(EXPS)
        ok = X.set_index("exp").passes.to_numpy()
        keep = ok[P["exp"]]
        self.ch, self.st, self.ex = P["chrom"][keep], P["start"][keep], P["exp"][keep]
        self.tf = X.set_index("exp").tf_agi.to_numpy()
        self.bounds = {c: (np.searchsorted(self.ch, c), np.searchsorted(self.ch, c, side="right")) for c in range(1, 6)}

    def tfs(self, chrom, lo, hi):
        """distinct TF AGIs with a peak overlapping [lo, hi] (1-based inclusive)."""
        a, b = self.bounds[int(str(chrom).replace("Chr", ""))]
        s = self.st[a:b]
        i0 = np.searchsorted(s, lo - PEAK_W + 1); i1 = np.searchsorted(s, hi, side="right")   # start in [lo-200, hi]
        return sorted(set(self.tf[self.ex[a + i0:a + i1]]))


def footprint(pos, ref_len, flank):
    return pos - flank, pos + max(int(ref_len), 1) - 1 + flank


def find_folder(sym):
    for r in ROOTS:
        d = f"{GENES}/{r}"
        hit = [x for x in sorted(os.listdir(d)) if x.endswith("_" + sym)] if os.path.isdir(d) else []
        if hit: return f"{d}/{hit[0]}"
    import dossier_paths as DP                                # a dossier nested in another (CRK cluster, SIGE): any depth
    d = DP.dossier_folders().get(sym)
    if d: return d
    raise FileNotFoundError(f"no dossier folder for {sym} in {ROOTS}")


def background(PK, c, flank):
    """bound-TF counts over tested units matched to the candidate on what DAP-seq can see: the REFERENCE footprint.
    Matched on class (sv / smallindel), region tier and REF length within x1.5 -- not on net size or ins/del type: a
    replacement (e.g. REF 3,162 -> ALT 4,582 bp, net +1,420, called an insertion) removes 3.2 kb of reference, and
    comparing it with true insertions (1 bp footprint) made every replacement look exceptional (fixed 2026-10-12).
    A pure insertion (ref_len <= 2) is matched to other pure insertions."""
    U = pd.read_csv(f"{RES}/gea_hit_landscape.csv.gz", usecols=["unit", "chrom", "pos", "ref_len", "cls", "kind", "size",
                                                                 "tier_1kb"])
    kind = "deletion" if c["ref_len"] > c["alt_len"] else "insertion"
    cls = "sv" if abs(c["alt_len"] - c["ref_len"]) > 50 else "smallindel"
    sz = abs(c["alt_len"] - c["ref_len"])
    tier = (U.loc[U.unit == int(c["unit"]), "tier_1kb"] if pd.notna(c.get("unit")) else      # by unit, never by position:
            U.loc[(U.chrom == c["chrom"]) & (U.pos == c["pos"]) & (U.ref_len == c["ref_len"]), "tier_1kb"])  # 14% share one
    tier = tier.iloc[0] if len(tier) else None
    rl = int(c["ref_len"])
    if c.get("vclass") == "snp" or (rl == 1 and int(c["alt_len"]) == 1):
        # a SNP: compared with a seeded random 20,000 tested SNP positions (tile_cr50, MAF > 0.05) -- same 1-bp
        # footprint, the same kind of variant
        S_ = pd.read_csv(f"{lib.GEA_TILE}/lfmm_snp_gen9_bio1.csv",
                         usecols=["chrom", "pos", "MAF"])
        S_ = S_[(S_.MAF > 0.05) & ~((S_.chrom == c["chrom"]) & (S_.pos == c["pos"]))].sample(20000, random_state=0)
        TFS_ = pd.read_csv(TFS).set_index("tf_agi")
        n_all, n_str = [], []
        for r in S_.itertuples():
            t = PK.tfs(r.chrom, *footprint(r.pos, 1, flank))
            n_all.append(len(t)); n_str.append(int(TFS_.reindex(t).is_stress_tf.fillna(False).sum()))
        return np.array(n_all), np.array(n_str), dict(cls="snp", kind="snp", tier="any", size=0, ref_len=1, n=len(S_))
    lenmatch = (U.ref_len <= 2) if rl <= 2 else U.ref_len.between(rl / 1.5, rl * 1.5)
    B = U[(U.cls == cls) & lenmatch & ((U.tier_1kb == tier) if tier is not None else True)
          & ~((U.chrom == c["chrom"]) & (U.pos == c["pos"]))]
    S = pd.read_csv(TFS).set_index("tf_agi")
    n_all, n_str = [], []
    for r in B.itertuples():
        t = PK.tfs(r.chrom, *footprint(r.pos, r.ref_len, flank))
        n_all.append(len(t)); n_str.append(int(S.reindex(t).is_stress_tf.fillna(False).sum()))
    return np.array(n_all), np.array(n_str), dict(cls=cls, kind=kind, tier=tier, size=sz, ref_len=rl, n=len(B))


def tair_tes(chrom, a, b):
    """TAIR10 transposable elements in [a, b] with their family / superfamily (TAIR10_Transposable_Elements.txt)."""
    f = os.path.join(os.path.dirname(lib.TAIR10_GENES_TE), "TAIR10_Transposable_Elements.txt")
    T = pd.read_csv(f, sep="\t")
    T = T[T.Transposon_Name.str.startswith(f"AT{str(chrom)[-1]}TE") & (T.Transposon_min_Start <= b) & (T.Transposon_max_End >= a)]
    return T


def plot(folder, sym, c, lo, hi, D, PK, na, ns, info, row, pad=1500, name="dapseq"):
    """<folder>/dapseq.{png,pdf}: A locus (genes, reference TEs, footprint, every bound TF's peaks), B / C the matched
    background for TFs bound and stress-annotated TFs bound. No titles (house rule)."""
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    import plot_theme as TH
    TH.apply()
    a, b = lo - pad, hi + pad
    G = lib.load_genes(); G = G[(G.chrom == c["chrom"]) & (G.end >= a) & (G.start <= b)].drop_duplicates("gene")
    TE = tair_tes(c["chrom"], a, b)
    # more than MAX_ROWS bound TFs: one row per family (union of its members' peaks), red if any member is stress-annotated
    if len(D) > MAX_ROWS:
        R = (D.groupby("family").agg(n=("tf_agi", "size"), n_stress=("is_stress_tf", "sum"),
                                     members=("tf_agi", list), stress_names=("tf_name", lambda x: list(x)))
             .reset_index())
        R["stress_names"] = [", ".join(str(t) for t, st_ in zip(D[D.family == fm].tf_name, D[D.family == fm].is_stress_tf) if st_)
                             for fm in R.family]
        R = R.sort_values(["n_stress", "n"], ascending=False).reset_index(drop=True)
        rows_ = [(r.members, bool(r.n_stress), f"{r.family}: {r.n} TFs" + (f" · stress: {r.stress_names}" if r.n_stress else ""))
                 for r in R.itertuples()]
    else:
        rows_ = []
        for r in D.itertuples():
            fx = "" if pd.isna(r.rosette_frac_expr) else f" · rosette {r.rosette_frac_expr:.0%}"
            sg = f" · {str(r.stress_go).replace('_', ' ')}" if r.is_stress_tf else ""
            rows_.append(([r.tf_agi], bool(r.is_stress_tf), f"{r.tf_name} ({r.family}){sg}{fx}"))
    nt = max(len(rows_), 1)
    fig = plt.figure(figsize=(14, 2.2 + 0.30 * nt + 0.8))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.0, 0.30 * nt + 0.4], width_ratios=[2.2, 1, 1], hspace=0.08, wspace=0.42)
    ax0 = fig.add_subplot(gs[0, 0]); ax1 = fig.add_subplot(gs[1, 0], sharex=ax0)
    STRC, OTHC = TH.ACCENT, "#7A8793"
    for ax in (ax0, ax1):
        ax.axvspan(lo, hi, color=TH.ACCENT, alpha=0.08, lw=0, zorder=0)
    # A1: genes (y=1) and TEs (y=0)
    for g in G.itertuples():
        ax0.add_patch(Rectangle((g.start, 0.75), g.end - g.start, 0.5, color=TH.ACCENT if g.gene == c["gene"] else "#B0B0B0", lw=0))
        ax0.annotate(f"{g.gene} {'◀' if g.strand == '-' else '▶'}", (max(g.start, a) + (min(g.end, b) - max(g.start, a)) / 2, 1.33),
                     ha="center", va="bottom", fontsize=7.5, color=TH.ACCENT if g.gene == c["gene"] else TH.MUTED)
    for k, t in enumerate(TE.sort_values("Transposon_min_Start").itertuples()):     # labels staggered: TEs abut
        ax0.add_patch(Rectangle((t.Transposon_min_Start, -0.25), t.Transposon_max_End - t.Transposon_min_Start, 0.5,
                                color="#C9A227", alpha=0.8, lw=0))
        ax0.annotate(f"{t.Transposon_Family} ({t.Transposon_Super_Family})",
                     ((max(t.Transposon_min_Start, a) + min(t.Transposon_max_End, b)) / 2, -0.33 - 0.42 * (k % 3)),
                     ha="center", va="top", fontsize=6.5, color="#8A6D0B")
    kind = "deletion" if c["ref_len"] > c["alt_len"] else "insertion"
    ax0.annotate(f"{c.get('label', kind)}  ({lo:,}-{hi:,})", ((lo + hi) / 2, 2.05), ha="center", va="bottom", fontsize=8,
                 color=TH.ACCENT)
    ax0.set_ylim(-1.7, 2.5); ax0.set_yticks([0, 1]); ax0.set_yticklabels(["TAIR10 TE", "genes"], fontsize=8)
    ax0.tick_params(axis="x", labelbottom=False); ax0.grid(False)
    for sp in ax0.spines.values(): sp.set_visible(False)
    TH.panel(ax0, "A", "DAP-seq binding over the variant (in vitro, Col-0 DNA)", y=1.18)
    # A2: one row per bound TF, all its peaks in the window
    bnd = PK.bounds[int(str(c["chrom"]).replace("Chr", ""))]
    st, ex = PK.st[bnd[0]:bnd[1]], PK.ex[bnd[0]:bnd[1]]
    w = (st >= a - PEAK_W) & (st <= b)
    st, ex = st[w], ex[w]
    labels = []
    tf_of = PK.tf[ex]
    for i, (members, is_st, lab) in enumerate(rows_):
        y = nt - 1 - i
        col = STRC if is_st else OTHC
        for x in np.unique(st[np.isin(tf_of, members)]):
            ax1.add_patch(Rectangle((x, y - 0.32), PEAK_W, 0.64, color=col, lw=0, alpha=0.75))
        labels.append((y, lab, col))
    for y, t, col in labels:
        ax1.annotate(t, (a, y), xytext=(-6, 0), textcoords="offset points", ha="right", va="center", fontsize=7.2, color=col)
    ax1.set_ylim(-0.7, nt - 0.3); ax1.set_yticks([]); ax1.set_xlim(a, b)
    from matplotlib.ticker import FuncFormatter, MaxNLocator
    ax1.xaxis.set_major_locator(MaxNLocator(4)); ax1.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}"))
    ax1.set_xlabel(f"{c['chrom']} position (bp)"); TH.grid_only(ax1, "x")
    if not len(D):
        ax1.annotate("no DAP-seq peak over the footprint", (0.5, 0.5), xycoords="axes fraction", ha="center", color=TH.MUTED)
    # B / C: background
    for j, (arr, val, lab, L) in enumerate([(na, len(D), "TFs bound", "B"), (ns, int(D.is_stress_tf.sum()) if len(D) else 0,
                                            "stress-annotated TFs bound", "C")]):
        ax = fig.add_subplot(gs[:, 1 + j])
        if arr is None or not len(arr):
            ax.axis("off"); continue
        bins = np.arange(0, max(arr.max(), val) + 2) - 0.5
        ax.hist(arr, bins=bins, color=TH.FAINT, edgecolor="white", lw=0.4)
        ax.axvline(val, color=TH.ACCENT, lw=2)
        pct = row["pct_tf"] if j == 0 else row["pct_stress"]
        ax.annotate(f"{sym}: {val}\npercentile {pct:.2f}", (val, ax.get_ylim()[1] * 0.97), xytext=(4, 0),
                    textcoords="offset points", va="top", fontsize=8, color=TH.ACCENT)
        ax.set_xlabel(lab); ax.set_ylabel("matched tested variants" if j == 0 else ""); TH.grid_only(ax, "y")
        TH.panel(ax, L, (f"vs {info['n']:,} random tested SNP positions" if info["cls"] == "snp" else
                         f"vs {info['n']:,} tested {info['cls']}s, REF {info['ref_len'] / 1.5:,.0f}-{info['ref_len'] * 1.5:,.0f} bp")
                 if j == 0 else "same background", y=1.05)
    for ext in ("png", "pdf"):
        lib.save_unlinked(fig, f"{folder}/{name}.{ext}", dpi=170, bbox_inches="tight")   # never in place (hard links)
    plt.close(fig)
    print(f"figure -> {folder}/{name}.png")


def run_variant(PK, S, c, folder, sym, flank, do_bg, name="dapseq"):
    """One variant (dict with chrom, pos, ref_len, alt_len, gene, label): bound TFs, background, figure.
    Writes <folder>/<name>.{csv,png,pdf}; returns the summary row."""
    lo, hi = footprint(c["pos"], c["ref_len"], flank)
    t = PK.tfs(c["chrom"], lo, hi)
    D = S.reindex(t).reset_index()
    D = D.sort_values(["is_stress_tf", "rosette_quiet", "family"], ascending=[False, False, True])
    if os.path.lexists(f"{folder}/{name}.csv"): os.remove(f"{folder}/{name}.csv")
    D.to_csv(f"{folder}/{name}.csv", index=False)
    kind = ("snp" if c["ref_len"] == c["alt_len"] == 1 else "deletion" if c["ref_len"] > c["alt_len"] else "insertion")
    print(f"\n=== {sym} ({c['gene']}) {c['chrom']}:{lo:,}-{hi:,}  {c.get('label', kind)}"
          + ("  [SNP: binding over the site itself]" if kind == "snp"
             else "  [insertion: only the insertion point is in the reference]" if kind == "insertion" and c["ref_len"] <= 2
             else "  [replacement: binding over the replaced reference sequence]" if kind == "insertion" else ""))
    print(f"{len(D)} TFs with a DAP-seq peak over the footprint; abiotic-stress GO {int(D.is_stress_tf.sum())}; "
          f"stress AND quiet in rosettes {int((D.is_stress_tf & D.rosette_quiet).sum())}")
    if len(D):
        print(D[["tf_agi", "tf_name", "family", "stress_go", "rosette_frac_expr", "dna"]]
              .assign(rosette_frac_expr=D.rosette_frac_expr.round(2)).to_string(index=False))
    row = dict(sym=sym, gene=c["gene"], chrom=c["chrom"], pos=c["pos"], ref_len=c["ref_len"], alt_len=c["alt_len"],
               n_tf=len(D), n_stress_tf=int(D.is_stress_tf.sum()),
               n_stress_quiet=int((D.is_stress_tf & D.rosette_quiet).sum()),
               tfs=";".join(D.tf_name.astype(str)), stress_tfs=";".join(D[D.is_stress_tf].tf_name.astype(str)))
    na = ns = info = None
    if do_bg:
        na, ns, info = background(PK, c, flank)
        if len(na):
            row.update(bg_n=info["n"], bg_tier=info["tier"], bg_median_tf=float(np.median(na)),
                       pct_tf=float((na < len(D)).mean() + 0.5 * (na == len(D)).mean()),
                       bg_median_stress=float(np.median(ns)),
                       pct_stress=float((ns < row["n_stress_tf"]).mean() + 0.5 * (ns == row["n_stress_tf"]).mean()),
                       bg_share_any_stress=float((ns > 0).mean()))
            print(f"background: {info['n']:,} tested {info['cls']} units, tier {info['tier']}, REF footprint "
                  f"{info['ref_len'] / 1.5:.0f}-{info['ref_len'] * 1.5:.0f} bp: median {np.median(na):.0f} TFs bound "
                  f"(this one: {len(D)}, percentile {row['pct_tf']:.2f}); median {np.median(ns):.0f} stress TFs "
                  f"(this one: {row['n_stress_tf']}, percentile {row['pct_stress']:.2f}; "
                  f"{(ns > 0).mean():.0%} bind >= 1)")
    plot(folder, sym, c, lo, hi, D, PK, na, ns, info, row, name=name)
    return row


def query(syms, flank, do_bg):
    PK = Peaks(); S = pd.read_csv(TFS).set_index("tf_agi"); out = []
    for sym in syms:
        folder = find_folder(sym); c = json.load(open(f"{folder}/candidate.json"))
        out.append(run_variant(PK, S, c, folder, sym, flank, do_bg))
    R = pd.DataFrame(out); f = f"{RES}/dapseq_candidates.csv"
    if os.path.exists(f):
        old = pd.read_csv(f); R = pd.concat([old[~old.sym.isin(R.sym)], R], ignore_index=True)
    R.to_csv(f, index=False)
    print(f"\nwrote {f}")


def variants(csv, folder, flank, do_bg):
    """Several variants into one folder (e.g. every significant SV at a locus): CSV columns label, chrom, pos, ref_len,
    alt_len, gene; one <folder>/dapseq_<label>.{csv,png,pdf} each and <folder>/dapseq_variants.csv."""
    PK = Peaks(); S = pd.read_csv(TFS).set_index("tf_agi"); out = []
    V = pd.read_csv(csv)
    for v in V.itertuples():
        c = dict(chrom=v.chrom, pos=int(v.pos), ref_len=int(v.ref_len), alt_len=int(v.alt_len), gene=v.gene,
                 label=f"{v.label}: {abs(int(v.alt_len) - int(v.ref_len)):,} bp "
                       f"{'deletion' if v.ref_len > v.alt_len else 'insertion'}")
        out.append(run_variant(PK, S, c, folder, str(v.label), flank, do_bg, name=f"dapseq_{v.label}"))
    R = pd.DataFrame(out)
    if os.path.lexists(f"{folder}/dapseq_variants.csv"): os.remove(f"{folder}/dapseq_variants.csv")
    R.to_csv(f"{folder}/dapseq_variants.csv", index=False)
    print(f"\nwrote {folder}/dapseq_variants.csv"); print(R.drop(columns=["tfs", "stress_tfs"]).round(2).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("step", choices=["build", "tfs", "query", "variants"])
    ap.add_argument("syms", nargs="*", help="query: candidate symbols; variants: CSV FOLDER")
    ap.add_argument("--flank", type=int, default=0)
    ap.add_argument("--no-background", action="store_true")
    a = ap.parse_args()
    if a.step == "build": build()
    elif a.step == "tfs": tfs()
    elif a.step == "variants": variants(a.syms[0], a.syms[1], a.flank, not a.no_background)
    else: query(a.syms, a.flank, not a.no_background)
