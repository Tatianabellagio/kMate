#!/usr/bin/env python
"""Six annotation layers for the significant SV insertions -- the most accurate description of
each one we can build from what is on disk.

The pangenome archive (20260209_Exposito-Alonso) ships NO TE annotation: its "RepeatMasker" track
holds only centromere / telomere / rDNA / organellar / N-gap intervals, and the rest is TRASH
satellites, Liftoff (TAIR10 and TAIR12) and Helixer.

  1. TE       the project's one TE classification, read, not recomputed: RepeatMasker -s with the
              RepBase A. thaliana library on the whole allele (`_te_classify.py`;
              graffite/sv_repeat_class_records.csv, via `sv_content.record_content`). Per record:
              span_te (fraction of the allele masked as TE), span_simple, cargo, top_family,
              top_superfamily, top_family_frac, top_div (% divergence from the consensus; lower =
              younger), n_te_families, and GraffiTE's TSD call (tsd_status PASS / FAIL /
              not_tested, tsd_len). The class built on it is sv_event_gcargo.csv's (`content_class`,
              build_sv_cargo.py); nothing here classifies.
  2. str_*    Structural signatures at the insertion point, in the CARRIER assembly: target-site
              duplication (TSD), terminal repeats (LTR pair / TIR), terminal poly-A/T. A TSD plus
              terminal repeats is the signature of a genuine recent transposition; its absence
              argues for a duplication, an assembly artefact, or an old degraded copy.
              This layer came back almost empty on the first pass: no terminal repeat of any
              length at any of the 1,008 records, and short TSDs at chance (see MIN_REAL_TSD).
              GraffiTE's own TSD search (layer 1, tsd_status) is the independent check; it only
              tests near-full-length single-copy candidates, so `not_tested` is not absence.
  3. rec_*    Recurrence across the whole panel: mmseqs search of each inserted sequence against
              all 172,220 arch3 insertion sequences. Sequence that recurs at many INDEPENDENT loci
              is mobile even when it is absent from Col-0 -- the only handle on sequence that no
              library names.
  4. prot_*   blastx against the UniProt Arabidopsis proteome: gene-derived cargo too diverged for
              nucleotide alignment, whether a reading frame survives, and TE-encoded proteins
              (gag / pol / reverse transcriptase / transposase) -- protein evidence, not a class.
  5. car_*    Where it landed in the assembly that CARRIES it (Col-0 coordinates can mislead: a
              Col-0 gene desert may be inside a gene in the carrier): overlap and distance to
              Helixer models, Liftoff TAIR10 genes and Liftoff TAIR12 genes.
  6. trf_*    Tandem Repeat Finder on the inserted sequence: period, copy number, purity.

Per arch3 record (1,008 rows for the 193 hit loci), then collapsed per locus on the dominant record.
Layers 2-6 are cached under results/annot_cache; delete a cache file to recompute that layer.

Env: kmate for this script; blastx / mmseqs / trf from the novelseq env. Compute node.
NOTE: makeblastdb fails on /global/home (mmap error), so all BLAST databases live on scratch
(SCRATCH_TMP).
Writes results/sv_hit_annotation.csv (per record) and sv_hit_annotation_loci.csv (per locus).
"""
from __future__ import annotations
import gzip, os, re, subprocess, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sv_content as SC                                          # noqa: E402

GEA = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = f"{HERE}/results"
CACHE = f"{OUT}/annot_cache"
R1 = f"{GEA}/r1_sv_negative_selection/results/sv_adaptive"
NOVEL = SC.NOVEL
REL = SC.REL
SCRATCH_TMP = "/global/scratch/projects/fc_moilab/tbellg/kmate/tmp_annot"
K4 = ["chrom", "pos", "ref_len", "alt_len"]
PROT_URL = "https://rest.uniprot.org/uniprotkb/stream?query=organism_id:3702&format=fasta&compressed=true"
TE_PROT = re.compile(r"transpos|retrovir|gag|pol polyprotein|reverse transcriptase|integrase|"
                     r"RNase H|copia|gypsy|helitron|mutator|harbinger|retroelement", re.I)
FLANK = 40            # bp of carrier flank inspected for a TSD
MIN_TSD, MAX_TSD = 2, 20
# a 2-3 bp flanking direct repeat is chance: permuting the flanks between records reproduces the
# observed "any TSD" rate exactly (10.8% obs vs 10.3% null, p = 0.32). Only >= 4 bp is above the
# null (2.4% vs 1.1%, p = 0.005), so only those are reported as a TSD.
MIN_REAL_TSD = 4
MIN_TERM = 10         # shortest terminal inverted repeat reported
MIN_LTR = 80          # shortest terminal DIRECT repeat called an LTR


def sh(cmd, **kw):
    return subprocess.run(cmd, capture_output=True, text=True, check=True, **kw).stdout


def rc(s):
    return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def ident(a, b):
    if not a or len(a) != len(b):
        return 0.0
    return float(np.mean(np.frombuffer(a.encode(), np.uint8) == np.frombuffer(b.encode(), np.uint8)))


# ---------------------------------------------------------------------------------------------
# inputs
# ---------------------------------------------------------------------------------------------
def load_records() -> pd.DataFrame:
    R = pd.read_csv(f"{OUT}/sv_hit_dossier_records.csv", keep_default_na=False)
    for c in ("pos", "ref_len", "alt_len"):
        R[c] = R[c].astype(int)
    R["ok"] = R.lifted.astype(str).str.lower().eq("true")
    for c in ("tstart", "tend"):
        R[c] = pd.to_numeric(R[c], errors="coerce")
    return R


def inserted_seqs(R: pd.DataFrame) -> dict:
    ref = SC.load_ref()
    alt = SC.load_alt(f"{R1}/seq", set(R.key))
    return {k: SC.inserted_part(ref[c][p - 1:p - 1 + rl], alt[k])
            for k, c, p, rl in zip(R.key, R.chrom, R.pos, R.ref_len)}


def write_fasta(seqs: dict, path: str, minlen: int = 1) -> str:
    txt = "".join(f">{k.replace('|', '_')}\n{s}\n" for k, s in seqs.items() if len(s) >= minlen)
    # leave the file (and its mtime) alone when the content is unchanged, so downstream search
    # results built from it stay reusable across runs
    if os.path.exists(path) and open(path).read() == txt:
        return path
    with open(path, "w") as f:
        f.write(txt)
    return path


# ---------------------------------------------------------------------------------------------
# 1. TE classification: the production per-record columns (read, not recomputed)
# ---------------------------------------------------------------------------------------------
def te_content(R: pd.DataFrame) -> pd.DataFrame:
    """SC.TE_COLS per record, from graffite/sv_repeat_class_records.csv."""
    T = SC.record_content(set(R.key))[["key"] + SC.TE_COLS]
    print(f"  [1] TE classification: {int(T.span_te.notna().sum())}/{len(R)} records "
          f"({int((T.span_te > 0).sum())} with TE sequence)", flush=True)
    return T


# ---------------------------------------------------------------------------------------------
# 2. structural signatures in the carrier assembly
# ---------------------------------------------------------------------------------------------
def carrier_seq(asm: str, tname: str, cache={}) -> str:
    fa = f"{REL}/chr_only/{asm}.chr.fa"
    key = (asm, tname)
    if key in cache:
        return cache[key]
    if len(cache) > 6:
        cache.clear()
    out = sh(["/global/home/users/tbellg/miniforge3/envs/kmate/bin/samtools",
              "faidx", fa, tname])
    cache[key] = "".join(out.split("\n")[1:]).upper()
    return cache[key]


def terminal_repeats(s: str) -> dict:
    """LTR pair (direct terminal repeat), TIR (inverted terminal repeat), terminal poly-A/T."""
    out = dict(str_ltr_len=0, str_ltr_id=np.nan, str_tir_len=0, str_polyA=0)
    n = len(s)
    for L in range(min(1500, n // 2), MIN_LTR - 1, -10):         # direct terminal repeat = LTR
        if ident(s[:L], s[-L:]) >= 0.85:
            out["str_ltr_len"] = L; out["str_ltr_id"] = round(100 * ident(s[:L], s[-L:]), 1)
            break
    r = rc(s)
    for L in range(min(200, n // 2), MIN_TERM - 1, -1):          # terminal inverted repeat
        if ident(s[:L], r[:L]) >= 0.85:
            out["str_tir_len"] = L
            break
    m1 = re.search(r"(A{8,}|T{8,})$", s); m2 = re.match(r"^(A{8,}|T{8,})", s)
    out["str_polyA"] = max(len(m1.group(0)) if m1 else 0, len(m2.group(0)) if m2 else 0)
    return out


def structural(R: pd.DataFrame, ins: dict) -> pd.DataFrame:
    cache = f"{CACHE}/structural.csv"
    if os.path.exists(cache):
        return pd.read_csv(cache, keep_default_na=False)
    print("  [2] structural signatures (TSD / LTR / TIR) ...", flush=True)
    rows = []
    for r in R.sort_values(["asm", "tname"]).itertuples():
        d = dict(key=r.key, **terminal_repeats(ins[r.key]))
        if r.ok and str(r.asm) and np.isfinite(r.tstart):
            seq = carrier_seq(str(r.asm), r.tname)
            ts, te = int(r.tstart), int(r.tend)
            piece = seq[ts:te]
            fwd = ident(piece[:200], ins[r.key][:200])
            rev = ident(piece[:200], rc(ins[r.key])[:200])
            up, dn = seq[max(0, ts - FLANK):ts], seq[te:te + FLANK]
            best = (0, 0.0)
            for L in range(MAX_TSD, MIN_TSD - 1, -1):            # longest direct repeat flanking it
                if len(up) >= L and len(dn) >= L and ident(up[-L:], dn[:L]) >= 0.9:
                    best = (L, round(100 * ident(up[-L:], dn[:L]), 1)); break
            d.update(str_orient=("+" if fwd >= rev else "-"), str_lift_id=round(100 * max(fwd, rev), 1),
                     str_tsd_len=best[0], str_tsd_id=best[1], str_tsd_seq=(dn[:best[0]] if best[0] else ""),
                     str_up=up[-20:], str_dn=dn[:20])
        rows.append(d)
    D = pd.DataFrame(rows)
    D.to_csv(cache, index=False)
    return D


# ---------------------------------------------------------------------------------------------
# 3. recurrence across all panel insertions (mmseqs)
# ---------------------------------------------------------------------------------------------
def recurrence(seqs: dict) -> pd.DataFrame:
    cache = f"{CACHE}/recurrence.csv"
    if os.path.exists(cache):
        return pd.read_csv(cache, keep_default_na=False)
    print("  [3] mmseqs recurrence vs all 172k panel insertions ...", flush=True)
    wd = f"{SCRATCH_TMP}/mmseqs"; os.makedirs(wd, exist_ok=True)
    q = write_fasta(seqs, f"{wd}/hits.fa", minlen=30)
    tgt = f"{wd}/all_ins.fa"
    if not os.path.exists(tgt):
        with open(tgt, "w") as o:
            for ch in SC.CHROMS:
                for line in open(f"{R1}/seq/insertions_{ch}.fa"):
                    o.write(line.replace("|", "_") if line[0] == ">" else line)
    res = f"{wd}/hits_vs_all.m8"
    if not os.path.exists(res):
        sh([f"{NOVEL}/mmseqs", "easy-search", q, tgt, res, f"{wd}/tmp", "--search-type", "3",
            "--min-seq-id", "0.8", "-c", "0.5", "--cov-mode", "1", "--max-seqs", "3000",
            "--threads", str(SC.THREADS), "-e", "1e-10", "--format-output",
            "query,target,fident,alnlen,qcov,tcov,evalue,bits"])
    M = pd.read_csv(res, sep="\t", header=None,
                    names=["q", "t", "fident", "alnlen", "qcov", "tcov", "evalue", "bits"])
    ctx = pd.read_csv(f"{R1}/insertion_context.csv", usecols=["chrom", "rec", "pos", "size"])
    ctx["t"] = ctx.chrom + "_" + ctx.rec.astype(str)
    M = M.merge(ctx[["t", "chrom", "pos"]], on="t", how="left")
    M["locus"] = M.chrom + ":" + (M.pos // 1000).astype("Int64").astype(str)
    rows = {}
    for k, g in M.groupby("q"):
        key = k.replace("_", "|", 1)
        own = key.split("|")[0]
        loci = g.locus.dropna().unique()
        rows[key] = dict(rec_n_records=len(g), rec_n_loci=len(loci),
                         rec_n_chrom=g.chrom.nunique(),
                         rec_top_id=round(100 * g.fident.max(), 1),
                         rec_median_id=round(100 * g.fident.median(), 1))
    D = pd.DataFrame.from_dict(rows, orient="index").rename_axis("key").reset_index()
    D.to_csv(cache, index=False)
    return D


# ---------------------------------------------------------------------------------------------
# 4. protein evidence (blastx vs the UniProt Arabidopsis proteome)
# ---------------------------------------------------------------------------------------------
def protein(seqs: dict) -> pd.DataFrame:
    cache = f"{CACHE}/protein.csv"
    if os.path.exists(cache):
        return pd.read_csv(cache, keep_default_na=False)
    print("  [4] blastx vs UniProt Arabidopsis proteome ...", flush=True)
    wd = f"{SCRATCH_TMP}/prot"; os.makedirs(wd, exist_ok=True)
    faa = f"{wd}/at_prot.fa"
    if not os.path.exists(faa):
        import urllib.request
        gz = f"{wd}/at_prot.fa.gz"
        urllib.request.urlretrieve(PROT_URL, gz)
        with gzip.open(gz, "rt") as i, open(faa, "w") as o:
            o.write(i.read())
    if not os.path.exists(faa + ".pin"):
        sh([f"{NOVEL}/makeblastdb", "-dbtype", "prot", "-in", faa, "-out", faa])
    q = write_fasta(seqs, f"{wd}/ins.fa", minlen=60)
    fmt = "qseqid sseqid pident length qlen evalue bitscore stitle"
    out = sh([f"{NOVEL}/blastx", "-query", q, "-db", faa, "-evalue", "1e-5", "-max_target_seqs", "5",
              "-num_threads", str(SC.THREADS), "-outfmt", f"6 {fmt}"])
    B = pd.DataFrame([l.split("\t") for l in out.splitlines()], columns=fmt.split())
    if not len(B):
        return pd.DataFrame(columns=["key"])
    for c in ("pident", "length", "qlen", "bitscore"):
        B[c] = pd.to_numeric(B[c])
    rows = {}
    for k, g in B.groupby("qseqid"):
        g = g.sort_values("bitscore", ascending=False)
        b = g.iloc[0]
        te = g.stitle.str.contains(TE_PROT)
        rows[k.replace("_", "|", 1)] = dict(
            prot_best=b.stitle.split(" OS=")[0][:90], prot_pident=round(b.pident, 1),
            prot_aa=int(b.length), prot_frac_aa=round(3 * b.length / max(b.qlen, 1), 2),
            prot_is_te=bool(te.iloc[0]), prot_te_hits=int(te.sum()), prot_n_hits=len(g))
    D = pd.DataFrame.from_dict(rows, orient="index").rename_axis("key").reset_index()
    D.to_csv(cache, index=False)
    return D


# ---------------------------------------------------------------------------------------------
# 5. landing site in the carrier assembly (Helixer, Liftoff TAIR10, Liftoff TAIR12)
# ---------------------------------------------------------------------------------------------
CAR_TRACKS = {
    "hx": (f"{REL}/13_annotation_helixer_v0.3.5", "{a}_helixer.gff3.gz", "ID"),
    "lo10": (f"{REL}/12_annotation_liftoff_TAIR10_sc0.90", "{a}.TAIR10.genes.gff", "ID"),
    "lo12": (f"{REL}/12_annotation_liftoff_TAIR12_sc0.90", "{a}.TAIR12.genes.gff", "ID"),
}


def _car_asm(args):
    asm, g = args
    seqids = set(g.tname)
    tr = {}
    for nm, (d, pat, idk) in CAR_TRACKS.items():
        path = os.path.join(d, pat.format(a=asm))
        genes, cds = [], []
        if os.path.exists(path):
            op = gzip.open if path.endswith(".gz") else open
            with op(path, "rt") as fh:
                for line in fh:
                    if line[0] == "#":
                        continue
                    f = line.rstrip("\n").split("\t")
                    if len(f) < 9 or f[0] not in seqids:
                        continue
                    if f[2] == "gene":
                        m = re.search(rf"(?:^|;){idk}=([^;]+)", f[8])
                        genes.append((int(f[3]), int(f[4]), m.group(1) if m else ""))
                    elif f[2] == "CDS":
                        cds.append((int(f[3]), int(f[4]), ""))
        tr[nm] = (SC.Track(genes) if genes else SC.Track([]), SC.Track(cds) if cds else SC.Track([]))
    rows = []
    for r in g.itertuples():
        a, b = int(r.tstart) + 1, int(r.tend)
        d = dict(key=r.key)
        for nm, (G, C) in tr.items():
            hits = G.hits(a, b)
            if len(hits):
                d[f"car_{nm}_gene"] = ",".join(sorted({G.lab[i] for i in hits})[:3])
                d[f"car_{nm}_dist"] = 0
                d[f"car_{nm}_frac"] = round(G.cover(a, b), 3)
                d[f"car_{nm}_cds_frac"] = round(C.cover(a, b), 3)
            else:
                near, dist = "", -1
                if len(G.st):
                    j = int(np.argmin(np.minimum(np.abs(G.st - b), np.abs(G.en - a))))
                    near = G.lab[j]; dist = int(min(abs(G.st[j] - b), abs(G.en[j] - a)))
                d.update({f"car_{nm}_gene": near, f"car_{nm}_dist": dist,
                          f"car_{nm}_frac": 0.0, f"car_{nm}_cds_frac": 0.0})
        rows.append(d)
    return rows


def carrier_site(R: pd.DataFrame) -> pd.DataFrame:
    cache = f"{CACHE}/carrier_site.csv"
    if os.path.exists(cache):
        return pd.read_csv(cache, keep_default_na=False)
    print("  [5] carrier landing site (Helixer / Liftoff TAIR10 / TAIR12) ...", flush=True)
    from concurrent.futures import ProcessPoolExecutor
    jobs = list(R[R.ok & R.tstart.notna()].groupby("asm"))
    rows = []
    with ProcessPoolExecutor(SC.THREADS) as ex:
        for part in ex.map(_car_asm, jobs):
            rows.extend(part)
    D = pd.DataFrame(rows)
    D.to_csv(cache, index=False)
    return D


# ---------------------------------------------------------------------------------------------
# 6. tandem repeat finder
# ---------------------------------------------------------------------------------------------
def tandem(seqs: dict) -> pd.DataFrame:
    cache = f"{CACHE}/trf.csv"
    if os.path.exists(cache):
        return pd.read_csv(cache, keep_default_na=False)
    print("  [6] TRF ...", flush=True)
    wd = f"{SCRATCH_TMP}/trf"; os.makedirs(wd, exist_ok=True)
    fa = write_fasta(seqs, f"{wd}/ins.fa", minlen=30)
    # -ngs streams the repeat table to stdout and writes no .dat file
    p = subprocess.run([f"{NOVEL}/trf", fa, "2", "7", "7", "80", "10", "50", "500", "-h", "-ngs"],
                       cwd=wd, capture_output=True, text=True)
    res, cur = {}, None
    for line in p.stdout.splitlines():
        if line.startswith("@"):
            cur = line[1:].strip().replace("_", "|", 1); continue
        f = line.split()
        if cur and len(f) >= 15 and f[0].isdigit():
            span = int(f[1]) - int(f[0]) + 1
            prev = res.get(cur)
            if prev is None or span > prev["trf_span"]:
                res[cur] = dict(trf_period=int(f[2]), trf_copies=float(f[3]), trf_pct_match=int(f[5]),
                                trf_span=span, trf_unit=f[13][:60])
    D = pd.DataFrame.from_dict(res, orient="index").rename_axis("key").reset_index()
    D.to_csv(cache, index=False)
    return D


# ---------------------------------------------------------------------------------------------
def describe(r) -> str:
    """One sentence per record, from the layers -- the most specific statement each supports."""
    bits = []
    if isinstance(r.top_family, str) and r.top_family:
        bits.append(f"{r.top_superfamily or '?'} {r.top_family} ({100*r.span_te:.0f}% of the allele TE"
                    + (f", {r.top_div:.1f}% diverged" if r.top_div == r.top_div else "")
                    + (f", {int(r.n_te_families)} TE families" if r.n_te_families > 1 else "") + ")")
    elif r.span_simple > 0:
        bits.append(f"simple repeat / low complexity ({100*r.span_simple:.0f}% of the allele)")
    if r.tsd_status == "PASS":
        bits.append(f"GraffiTE TSD {int(r.tsd_len)} bp")
    if r.str_ltr_len:
        bits.append(f"terminal direct repeat {int(r.str_ltr_len)} bp at {r.str_ltr_id}% id (LTR-like)")
    if r.str_tir_len >= 10:
        bits.append(f"terminal inverted repeat {int(r.str_tir_len)} bp")
    if r.str_tsd_len >= MIN_REAL_TSD:
        bits.append(f"TSD {int(r.str_tsd_len)} bp ({r.str_tsd_seq})")
    if r.str_polyA >= 8:
        bits.append(f"poly-A/T tail {int(r.str_polyA)} bp")
    if r.trf_period and r.trf_copies >= 2:
        bits.append(f"tandem array period {int(r.trf_period)} x{r.trf_copies:.1f} ({r.trf_pct_match}% match)")
    if r.rec_n_loci and r.rec_n_loci > 1:
        bits.append(f"recurs at {int(r.rec_n_loci)} panel insertion loci on {int(r.rec_n_chrom)} chromosomes")
    if isinstance(r.prot_best, str) and r.prot_best:
        bits.append(("TE protein: " if r.prot_is_te else "protein: ")
                    + f"{r.prot_best} ({r.prot_pident:.0f}% over {int(r.prot_aa)} aa)")
    return "; ".join(bits) if bits else "no signal from any layer"


def main():
    os.makedirs(CACHE, exist_ok=True); os.makedirs(SCRATCH_TMP, exist_ok=True)
    R = load_records()
    print(f"{len(R)} records at {R.groupby(K4).ngroups} hit loci; {int(R.ok.sum())} with a lift-back")
    ins = inserted_seqs(R)
    R = R.drop(columns=[c for c in SC.TE_COLS if c in R])          # re-read from the source below
    for nm, D in (("te", te_content(R)), ("str", structural(R, ins)), ("rec", recurrence(ins)),
                  ("prot", protein(ins)), ("car", carrier_site(R)), ("trf", tandem(ins))):
        R = R.merge(D, on="key", how="left")
        print(f"  [{nm}] {len(D)} records annotated", flush=True)
    for c in ("span_te", "span_simple", "top_family_frac", "n_te_families", "tsd_len",
              "str_ltr_len", "str_tir_len", "str_tsd_len",
              "str_polyA", "trf_period", "trf_copies", "rec_n_loci", "rec_n_chrom", "prot_pident",
              "prot_aa", "str_ltr_id"):
        R[c] = pd.to_numeric(R.get(c), errors="coerce").fillna(0)
    R["top_div"] = pd.to_numeric(R.top_div, errors="coerce")       # NaN where there is no TE call
    for c in ("cargo", "top_family", "top_superfamily", "tsd_status"):
        R[c] = R[c].fillna("").astype(str)
    R["prot_is_te"] = R.get("prot_is_te").astype(str).eq("True")
    R["annotation"] = [describe(r) for r in R.itertuples()]
    keep = SC.TE_COLS + [c for c in R.columns if c.startswith(("str_", "rec_", "prot_", "car_", "trf_"))]
    R[K4 + ["key", "n_alt", "freq", "annotation"] + keep].to_csv(f"{OUT}/sv_hit_annotation.csv", index=False)

    dom = R.sort_values("n_alt", ascending=False).groupby(K4, sort=False).first().reset_index()
    agg = R.groupby(K4).agg(ann_n_records=("key", "size"),
                            ann_tsd_records=("str_tsd_len", lambda s: int((s > 0).sum())),
                            ann_top_families=("top_family", lambda s: ",".join(sorted({x for x in s if isinstance(x, str) and x})[:3]))).reset_index()
    L = dom[K4 + ["key", "annotation"] + keep].merge(agg, on=K4)
    L.to_csv(f"{OUT}/sv_hit_annotation_loci.csv", index=False)
    print(f"\nwrote {OUT}/sv_hit_annotation.csv ({len(R)} records) and sv_hit_annotation_loci.csv ({len(L)} loci)")
    print(f"\nlayer coverage over the {len(L)} loci (dominant record):")
    print(f"  TE sequence (span_te>0) {int((L.span_te > 0).sum())}   [>= 50% of the allele: {int((L.span_te >= 0.5).sum())}]")
    print(f"  GraffiTE TSD PASS       {int((L.tsd_status == 'PASS').sum())}   [tested: {int(L.tsd_status.isin(['PASS', 'FAIL']).sum())}]")
    print(f"  TSD >= {MIN_REAL_TSD} bp (above null)  {int((L.str_tsd_len >= MIN_REAL_TSD).sum())}"
          f"   [any length, incl. chance: {int((L.str_tsd_len > 0).sum())}]")
    print(f"  terminal direct repeat  {int((L.str_ltr_len > 0).sum())}")
    print(f"  terminal inverted rep.  {int((L.str_tir_len >= 10).sum())}")
    print(f"  recurs at >1 locus      {int((L.rec_n_loci > 1).sum())}")
    print(f"  protein hit             {int((L.prot_aa > 0).sum())}  (TE protein {int(L.prot_is_te.sum())})")
    print(f"  tandem array (TRF)      {int((L.trf_period > 0).sum())}")
    print(f"  in a carrier gene       Helixer {int((L.car_hx_frac > 0).sum())}, "
          f"Liftoff10 {int((L.car_lo10_frac > 0).sum())}, Liftoff12 {int((L.car_lo12_frac > 0).sum())}")


if __name__ == "__main__":
    main()
