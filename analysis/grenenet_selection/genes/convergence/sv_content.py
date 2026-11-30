"""Content of SV insertion records -- shared by build_sv_cargo.py, build_sv_hit_dossier.py,
build_sv_hit_annotation.py and the cargo/ scripts.

What an inserted sequence IS comes from ONE source for the whole project, the r1 SV work
(lib.SV_ADAPTIVE = r1_sv_negative_selection/results/sv_adaptive{lib.VSUF}, `SVA` below):

  record_content()  per SV record: the TE classification of the whole allele (ALT of an insertion,
                    REF of a deletion; RepeatMasker -s with RepBase athrep.ref, `_te_classify.py`,
                    graffite/sv_repeat_class_records.csv): span_te, span_simple, cargo, top_family,
                    top_superfamily, top_family_frac, top_div, n_te_families, tsd_status, tsd_len;
                    and the CONTENT CLASS of the record's Truvari event (`_sv_gcargo_classes.py`,
                    sv_event_gcargo.csv, column cls -> `content_class`), read record -> event_key
                    (records table) -> rep_key (events table) -> cls. Plus the Col-0 genes a carrier
                    assembly places inside the insertion (asm_genes/, Liftoff, with their relation
                    to the site: local_dup / dispersed_dup / relocated / allelic / organellar).
  content_class()   the same class for a set of record keys.
  mask_fragments()  every RepeatMasker hit of that same masking run, with allele coordinates.

The 8 content classes, in display order (`CONTENT`): TE, partial TE, known gene + TE, unannotated
gene + TE, known gene, no TE, unannotated gene, no TE, simple repeat, nothing identified. A record
with no event (the 50 bp records sit outside the Truvari map) has content_class "".

Descriptive evidence that is NOT a class (kept as annotation; it never moves a locus between classes):

  flank_blast()   blastn of the inserted part against TAIR10 +/-WIN bp around the site: how much of it
                  is a copy of sequence within ADJ_BP of the insertion point (a tandem expansion).
  carrier()       bp-level overlap of the lifted-back insertion with the carrier assembly's Helixer
                  gene / CDS, Liftoff gene / CDS, TRASH arrays and repeat compartments; whether an
                  overlapped Helixer model is an orphan (no Liftoff gene overlaps it).
  locus_maxima()  per-locus maxima of the above.

Gene-BODY overlap in the carrier is reported but is NOT content evidence: it restates where the
insertion sits. Only CDS coverage speaks to content.
"""
from __future__ import annotations
import glob, gzip, os, re, subprocess
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd

NOVEL = "/global/home/users/tbellg/miniforge3/envs/novelseq/bin"
REL = "/global/scratch/users/tbellg/pang/pang_1001gplus/20260209_Exposito-Alonso"
REF_FA = f"{REL}/chr_only/TAIR10.chr.iupacN.fa"
GEA = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
import sys; sys.path.insert(0, GEA)
import lib                                                       # noqa: E402
SVA = lib.SV_ADAPTIVE          # the panel version's SV event layer (KMATE_PANEL; arch3 = results/sv_adaptive)
REC_TABLE = f"{SVA}/graffite/sv_repeat_class_records.csv"
EVT_TABLE = f"{SVA}/graffite/sv_repeat_class_events.csv"
GCARGO = f"{SVA}/sv_event_gcargo.csv"
ASM_GENES = f"{SVA}/asm_genes/insertion_asm_genes_Chr{{i}}.csv"
MASK_OUT = f"{SVA}/graffite/mask/chunk_*/repeatmasker_dir/indels.fa.out"   # ids "Chr1_12345"
CHROMS = [f"Chr{i}" for i in range(1, 6)]
WIN = 5000                    # flank window for the tandem-expansion check
ADJ_BP = 50                   # a local copy within this of the insertion point is "adjacent"
ORGANELLAR = {"chloroplast", "mitochondria", "5S_rDNA", "45S_rDNA", "N_stretch"}
# the 8 classes of sv_event_gcargo.csv (`cls`), in its display order
CONTENT = ["TE", "partial TE", "known gene + TE", "unannotated gene + TE", "known gene, no TE",
           "unannotated gene, no TE", "simple repeat", "nothing identified"]
# per-record TE columns of graffite/sv_repeat_class_records.csv, carried under their own names
TE_COLS = ["span_te", "span_simple", "cargo", "top_family", "top_superfamily", "top_family_frac",
           "top_div", "n_te_families", "tsd_status", "tsd_len"]
CARGO = ["te_full", "te_most", "te_partial", "te_trace", "non_te"]       # `cargo`, on span_te
SIMPLE_CLASSES = {"Simple_repeat", "Low_complexity", "Satellite"}       # RepeatMasker, not TE
THREADS = int(os.environ.get("KMATE_THREADS", len(os.sched_getaffinity(0))))
# everything that changes the evidence; the cache is reused only if this matches
EVIDENCE_PARAMS = dict(WIN=WIN, ADJ_BP=ADJ_BP, blast="blastn -task blastn -evalue 1e-5 -max_hsps 50 -dust no",
                       ref_span_hsps="dropped", version=2)


# ------------------------------------------------------------------------------------------------
# content: the one source
# ------------------------------------------------------------------------------------------------
def asm_genes() -> pd.DataFrame:
    """Per insertion EVENT (rep key): the Col-0 genes a carrier assembly places inside the insertion
    (Liftoff) and their relation to the site, ','-joined and aligned."""
    W = pd.concat([pd.read_csv(ASM_GENES.format(i=i), usecols=["key", "lo_genes", "lo_relation"],
                               keep_default_na=False) for i in range(1, 6)])
    return pd.DataFrame({"rep_key": W.key,
                         "asm_lo_genes": W.lo_genes.astype(str).str.replace(";", ","),
                         "asm_lo_relation": W.lo_relation.astype(str).str.replace(";", ",")})


def record_content(keys=None) -> pd.DataFrame:
    """One row per SV record key: TE_COLS, event_key, rep_key, content_class (the event's cls),
    gene_kind (known / unannotated / ""), gene_called (False = the insertion was not placed in a
    carrier assembly, so its gene content is unknown), asm_lo_genes, asm_lo_relation."""
    R = pd.read_csv(REC_TABLE, usecols=["key", "event_key"] + TE_COLS)
    if keys is not None:
        R = R[R.key.isin(set(keys))]
    E = pd.read_csv(EVT_TABLE, usecols=["event_key", "rep_key"])
    G = pd.read_csv(GCARGO, usecols=["key", "cls", "gene_kind", "gene_called"]) \
        .rename(columns={"key": "rep_key", "cls": "content_class"})
    R = R.merge(E, on="event_key", how="left").merge(G, on="rep_key", how="left") \
         .merge(asm_genes(), on="rep_key", how="left")
    for c in ("cargo", "top_family", "top_superfamily", "tsd_status", "event_key", "rep_key",
              "content_class", "gene_kind", "asm_lo_genes", "asm_lo_relation"):
        R[c] = R[c].fillna("").astype(str)
    R["gene_called"] = R.gene_called.astype(str).str.lower().eq("true")
    assert R.content_class.isin(CONTENT + [""]).all(), "unknown class in sv_event_gcargo.csv"
    return R.reset_index(drop=True)


def content_class(keys) -> pd.Series:
    """record key -> content class of its event (sv_event_gcargo.csv `cls`; "" if no event)."""
    R = record_content(keys)
    return R.set_index("key").content_class


def mask_fragments(keys=None) -> pd.DataFrame:
    """Every RepeatMasker hit of the production masking run (the run sv_repeat_class_records.csv is
    built from), per record key, in WHOLE-allele coordinates (1-based, inclusive). `is_te` is False
    for Simple_repeat / Low_complexity / Satellite, as in `_te_classify.py`."""
    ids = None if keys is None else {k.replace("|", "_", 1) for k in keys}
    rows = []
    for path in sorted(glob.glob(MASK_OUT)):
        for line in open(path):
            f = line.split()
            if len(f) < 11 or not f[0].isdigit():
                continue
            if ids is not None and f[4] not in ids:
                continue
            rows.append((f[4].replace("_", "|", 1), int(f[5]), int(f[6]), "+" if f[8] == "+" else "-",
                         f[9], f[10], float(f[1]), int(f[0])))
    M = pd.DataFrame(rows, columns=["key", "qbeg", "qend", "strand", "family", "rmclass", "div", "sw"])
    M["is_te"] = ~M.rmclass.isin(SIMPLE_CLASSES)
    return M


# ------------------------------------------------------------------------------------------------
# sequences
# ------------------------------------------------------------------------------------------------
def load_ref() -> dict:
    ref, name, buf = {}, None, []
    for line in open(REF_FA):
        if line[0] == ">":
            if name:
                ref[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    ref[name] = "".join(buf)
    return {k: v.upper() for k, v in ref.items() if k in CHROMS}


def load_alt(fasta_dir: str, keys: set) -> dict:
    out = {}
    for ch in CHROMS:
        k = None
        for line in open(f"{fasta_dir}/insertions_{ch}.fa"):
            if line[0] == ">":
                k = line[1:].strip()
            elif k in keys:
                out[k] = line.strip().upper()
    assert set(out) == keys, f"{len(keys - set(out))} records missing from the insertion FASTA"
    return out


def inserted_span(ref_allele: str, alt: str) -> tuple:
    """(i, j): ALT[i:len(ALT) - j] is the net new sequence, after the common prefix (i bases)
    and suffix (j bases) ALT shares with REF."""
    i = 0
    while i < min(len(ref_allele), len(alt)) and ref_allele[i] == alt[i]:
        i += 1
    j = 0
    while j < min(len(ref_allele), len(alt)) - i and ref_allele[-1 - j] == alt[-1 - j]:
        j += 1
    return i, j


def inserted_part(ref_allele: str, alt: str) -> str:
    """ALT minus the common prefix/suffix it shares with REF -- the net new sequence."""
    i, j = inserted_span(ref_allele, alt)
    return alt[i:len(alt) - j]


# ------------------------------------------------------------------------------------------------
# flank blast
# ------------------------------------------------------------------------------------------------
FMT = "qseqid sseqid qlen qstart qend sstart send pident length bitscore"


def _blast_chunk(args):
    q, s = args
    # -dust no: DUST would mask exactly the simple-repeat expansions this is meant to find
    out = subprocess.run([f"{NOVEL}/blastn", "-task", "blastn", "-query", q, "-subject", s,
                          "-evalue", "1e-5", "-outfmt", f"6 {FMT}", "-max_hsps", "50", "-dust", "no"],
                         capture_output=True, text=True, check=True).stdout
    return [l.split("\t") for l in out.splitlines()]


def flank_blast(recs: pd.DataFrame, ins: dict, ref: dict, workdir: str, chunk: int = 50) -> pd.DataFrame:
    """recs: key, chrom, pos, ref_len. Each query is searched only against its own chunk's windows
    and hits to other queries' windows are discarded. HSPs contained in the REF span of a
    replacement record (ref_len > 1) are dropped."""
    os.makedirs(workdir, exist_ok=True)
    rr = recs[recs.key.map(lambda k: len(ins[k]) >= 20)].reset_index(drop=True)
    jobs = []
    for c0 in range(0, len(rr), chunk):
        q, s = f"{workdir}/q{c0}.fa", f"{workdir}/s{c0}.fa"
        with open(q, "w") as fq, open(s, "w") as fs:
            for r in rr.iloc[c0:c0 + chunk].itertuples():
                lo = max(0, r.pos - 1 - WIN); hi = r.pos - 1 + r.ref_len + WIN
                fq.write(f">{r.key}\n{ins[r.key]}\n")
                fs.write(f">{r.key}|{lo}\n{ref[r.chrom][lo:hi]}\n")
        jobs.append((q, s))
    rows = []
    with ProcessPoolExecutor(THREADS) as ex:
        for part in ex.map(_blast_chunk, jobs, chunksize=4):
            rows.extend(part)
    for q, s in jobs:
        os.remove(q); os.remove(s)
    B = pd.DataFrame(rows, columns=FMT.split())
    B = B[B.sseqid.str.rsplit("|", n=1).str[0] == B.qseqid].copy()
    for c in ("qlen", "qstart", "qend", "sstart", "send", "length"):
        B[c] = B[c].astype(int)
    B["pident"] = B.pident.astype(float); B["bitscore"] = B.bitscore.astype(float)
    B["lo"] = B.sseqid.str.rsplit("|", n=1).str[1].astype(int)
    pos = dict(zip(rr.key, rr.pos)); rl = dict(zip(rr.key, rr.ref_len))
    B["g0"] = B.lo + np.minimum(B.sstart, B.send); B["g1"] = B.lo + np.maximum(B.sstart, B.send)
    B["ins_at"] = B.qseqid.map(pos); B["ins_end"] = B.ins_at + B.qseqid.map(rl) - 1
    B["dist"] = np.maximum(0, np.maximum(B.g0 - B.ins_end, B.ins_at - B.g1))
    # a replacement record's ALT is a diverged version of the REF span it replaces; an HSP lying
    # inside that span is the allele matching its own reference, not an adjacent copy
    rep = B.qseqid.map(rl) > 1
    B = B[~(rep & (B.g0 >= B.ins_at) & (B.g1 <= B.ins_end))]
    res = {}
    for k, g in B.groupby("qseqid"):
        ql = g.qlen.iloc[0]
        cov = np.zeros(ql, bool); acov = np.zeros(ql, bool)
        for a, b, d in zip(g.qstart, g.qend, g.dist):
            cov[min(a, b) - 1:max(a, b)] = True
            if d <= ADJ_BP:
                acov[min(a, b) - 1:max(a, b)] = True
        best = g.loc[g.bitscore.idxmax()]
        res[k] = dict(flank_cov=cov.mean(), flank_adj_cov=acov.mean(),
                      flank_best_id=best.pident, flank_best_dist=int(best.dist))
    F = pd.DataFrame.from_dict(res, orient="index")
    F.index.name = "key"
    return F


# ------------------------------------------------------------------------------------------------
# carrier-assembly coverage, bp level
# ------------------------------------------------------------------------------------------------
class Track:
    """Sorted intervals of one seqid: starts, ends, labels; overlap queries by searchsorted."""

    def __init__(self, rows):
        rows.sort()
        self.st = np.array([r[0] for r in rows], dtype=np.int64)
        self.en = np.array([r[1] for r in rows], dtype=np.int64)
        self.lab = [r[2] for r in rows]
        self.maxlen = int((self.en - self.st).max()) + 1 if rows else 0

    def hits(self, a, b):
        if not len(self.st):
            return np.array([], dtype=np.int64)
        i0 = np.searchsorted(self.st, a - self.maxlen, side="left")
        i1 = np.searchsorted(self.st, b, side="right")
        idx = np.arange(i0, i1)
        return idx[self.en[idx] >= a]

    def cover(self, a, b):
        idx = self.hits(a, b)
        if not len(idx):
            return 0.0
        m = np.zeros(b - a + 1, bool)
        for i in idx:
            m[max(self.st[i], a) - a:min(self.en[i], b) - a + 1] = True
        return float(m.mean())


def _attr(at, key):
    m = re.search(rf"(?:^|;){key}=([^;]+)", at)
    return m.group(1) if m else ""


def _read_tracks(path, seqids, keep):
    """keep(feature_type, attrs) -> label or None. Returns {seqid: Track}."""
    out = {}
    if not os.path.exists(path):
        return {}
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[0] not in seqids:
                continue
            lab = keep(f[2], f[8])
            if lab is not None:
                out.setdefault(f[0], []).append((int(f[3]), int(f[4]), lab))
    return {k: Track(v) for k, v in out.items()}


def _carrier_asm(args):
    asm, g = args
    seqids = set(g.tname)
    gene = lambda t, a: _attr(a, "ID") if t == "gene" else None
    cds = lambda t, a: "" if t == "CDS" else None
    hxg = _read_tracks(f"{REL}/13_annotation_helixer_v0.3.5/{asm}_helixer.gff3.gz", seqids, gene)
    hxc = _read_tracks(f"{REL}/13_annotation_helixer_v0.3.5/{asm}_helixer.gff3.gz", seqids, cds)
    lg_path = f"{REL}/12_annotation_liftoff_TAIR10_sc0.90/{asm}.TAIR10.genes.gff"
    log = _read_tracks(lg_path, seqids, lambda t, a: f"{_attr(a, 'ID')}|{_attr(a, 'extra_copy_number')}" if t == "gene" else None)
    loc = _read_tracks(lg_path, seqids, cds)
    tr = _read_tracks(f"{REL}/03_annotation_TRASH_v2/{asm}.scaffolds_contigs.reformatted.gff", seqids,
                      lambda t, a: _attr(a, "Name"))
    rp = _read_tracks(f"{REL}/02_annotation_RepeatMasker/{asm}.Repeats_merged.gff", seqids, lambda t, a: t)
    E = Track([])
    rows = []
    for r in g.itertuples():
        a, b = int(r.tstart) + 1, int(r.tend)
        H, HC, LG, LC = (d.get(r.tname, E) for d in (hxg, hxc, log, loc))
        T, P = tr.get(r.tname, E), rp.get(r.tname, E)
        orphan, hlen = [], []
        for i in H.hits(a, b):
            if not len(LG.hits(H.st[i], H.en[i])):
                orphan.append(H.lab[i])
            hlen.append(int(H.en[i] - H.st[i] + 1))
        lids = [LG.lab[i] for i in LG.hits(a, b)]
        rows.append(dict(
            key=r.key,
            c_helixer_frac=H.cover(a, b), c_helixer_cds_frac=HC.cover(a, b),
            c_helixer_orphan=",".join(orphan), c_helixer_len=max(hlen) if hlen else 0,
            c_liftoff_frac=LG.cover(a, b), c_liftoff_cds_frac=LC.cover(a, b),
            c_liftoff_genes=",".join(sorted({x.split("|")[0] for x in lids})),
            c_liftoff_extra_copy=",".join(sorted({x.split("|")[1] for x in lids} - {""})),
            c_trash_frac=T.cover(a, b),
            c_trash_family=",".join(sorted({T.lab[i] for i in T.hits(a, b)} - {""})),
            c_repeat_frac=P.cover(a, b),
            c_repeat_type=",".join(sorted({P.lab[i] for i in P.hits(a, b)})),
            c_organellar_frac=Track([(int(P.st[i]), int(P.en[i]), "") for i in P.hits(a, b)
                                     if P.lab[i] in ORGANELLAR]).cover(a, b)))
    return rows


def carrier(recs: pd.DataFrame) -> pd.DataFrame:
    """recs: key, asm, tname, tstart, tend, ok. Only trusted lift-backs (ok) are annotated."""
    ok = recs[recs.ok]
    jobs = list(ok.groupby("asm"))
    rows = []
    with ProcessPoolExecutor(THREADS) as ex:
        for part in ex.map(_carrier_asm, jobs):
            rows.extend(part)
    return pd.DataFrame(rows).set_index("key")


# ------------------------------------------------------------------------------------------------
# per-locus evidence maxima (descriptive; no class is built from them)
# ------------------------------------------------------------------------------------------------
MAX_COLS = {"flank_adj_cov": "max_flank_adj", "c_helixer_cds_frac": "max_helixer_cds",
            "c_liftoff_cds_frac": "max_liftoff_cds", "c_liftoff_frac": "max_liftoff",
            "c_trash_frac": "max_trash", "c_organellar_frac": "max_organellar"}


def locus_maxima(R: pd.DataFrame, keys: list) -> pd.DataFrame:
    """Per-locus maxima of the evidence. Records without a trusted lift-back have no carrier
    evidence; `carrier_evidence` says whether ANY record of the locus had one."""
    X = R[keys + list(MAX_COLS)].copy()
    X["carrier_evidence"] = pd.to_numeric(X.c_trash_frac, errors="coerce").notna()
    for c in MAX_COLS:
        X[c] = pd.to_numeric(X[c], errors="coerce").fillna(0.0)
    return X.groupby(keys).max().rename(columns=MAX_COLS).reset_index()
