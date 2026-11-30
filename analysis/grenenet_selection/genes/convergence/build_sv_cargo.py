#!/usr/bin/env python
"""What do the significant SV *insertions* carry -- independent of where they landed?

The gene screens (`build_functional_variants.py`, `screen_3criteria.py`) ask whether a hit
disrupts or flanks a TAIR10 gene. That is the whole question for a deletion, whose content is
TAIR10 sequence. It is half the question for an insertion: the inserted sequence is absent
from TAIR10, so an insertion with no gene handle at its site may still carry a gene copy, a
TE, or novel sequence. `r1_sv_negative_selection` classifies the content of every arch3 SV
(`sv_insertion_cargo_repeatmasker.ipynb`); this joins that to the v2 GEA hit list
(results/candidate_list_v2_events_cr50/v2_variants_classified.csv: SV units with ALT longer
than REF; GEA only, the v2 list has no GWAS arm).

TWO FACTS ABOUT THE PANEL THIS DEPENDS ON (both verified here, not assumed):

1. One insertion is usually SEVERAL arch3 records -- the same insertion on different founder
   haplotypes, split by internal SNPs or by small length differences, each record carried by a
   disjoint founder subset. The v2 GEA tests the Truvari EVENT (`unit`, v2/units.py:
   nonsnp_event_units.npz), the union of its member records; at a v2 hit a median 5 (max 58)
   member records. Here the LOCUS is that unit: hits are matched to records through the unit's
   member af_store rows, never on (chrom, pos, ref_len, alt_len). Content is collapsed per unit
   (majority over the member records; every value seen is kept in `content_all`), and the
   trajectory is computed on the SUMMED allele frequency across the members, i.e. the frequency
   of "insertion present", the biologically meaningful allele. chrom / pos / ref_len / alt_len /
   size of a locus row are the unit's representative member (most carriers).

2. `af_store/index_nonsnp` is exactly the panel's non-SNP records in panel order, per chrom.
   So a record ordinal maps to ONE af_store row, and that row to ONE unit -- no four-field-key
   ambiguity. This is the pairing `screen_3criteria.py` could not make (it expands ambiguous
   keys instead).

CONTENT (`sv_content.record_content`, the project's one source): per record, the TE columns of
graffite/sv_repeat_class_records.csv (span_te, cargo, top_family, top_superfamily, top_div, ...) and
`content_class` = the 8-class `cls` of the record's Truvari event in sv_event_gcargo.csv (record ->
event_key -> rep_key -> cls), plus the Col-0 genes a carrier assembly places inside the insertion
(asm_genes/, `asm_lo_genes` / `asm_lo_relation`). Every record has it, hits and background alike.
Descriptive content evidence (adjacent-copy blastn, bp-level carrier CDS / TRASH / organellar
coverage; `sv_content.py`) is computed for the hit loci and every frequency-eligible background
locus (any member record freq >= 0.05) and cached per record in
results/content_evidence_records.csv (records missing from the cache are computed and appended).
It never sets a class.

Env: kmate, compute node. ~3 min (mmap read of the gen9 pool matrix) + evidence on first run.
Writes results/sv_hit_cargo.csv (one row per hit unit), sv_hit_cargo_records.csv (one row per member
record, with its own chrom/pos/ref_len/alt_len and its `unit`), and sv_insertion_loci_background.csv
(every arch3 insertion unit, collapsed the same way; the max_* evidence columns are empty for
background units below the MAF cut). Eligible = any member record with panel MAF >= 0.05 (`maf_max`).
"""
from __future__ import annotations
import os, sys
import numpy as np, pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))
import lib                                                       # noqa: E402
import screen_3criteria as S3                                    # noqa: E402
import sv_content as SC                                          # noqa: E402
sys.path.insert(0, os.path.join(HERE, "v2"))
import units as UN                                               # noqa: E402

R1 = f"{lib.GEA}/r1_sv_negative_selection/results/sv_adaptive"
OUT = f"{HERE}/results"
V2 = f"{OUT}/candidate_list_v2_events_cr50"
CHROMS = [f"Chr{i}" for i in range(1, 6)]
K4 = ["chrom", "pos", "ref_len", "alt_len"]
LOC = ["unit"]                                   # the locus: a v2 GEA unit (SV = Truvari event)
NO_HANDLE = {"6_TE", "7_proximal_intergenic", "8_gene_desert"}
EVIDENCE_CACHE = f"{OUT}/content_evidence_records.csv"
HIT_COLS = ["tier", "region", "gene", "nearest_gene", "dist_to_gene", "te_overlap",
            "gea_best_axis", "gea_sig_axes", "gea_nlp", "gea_n_clusters", "gea_sig_clusters",
            "gea_min_lam", "gea_MAF", "block", "n_records"]


def load_hits() -> pd.DataFrame:
    V = pd.read_csv(f"{V2}/v2_variants_classified.csv")
    H = V[(V.vclass == "sv") & (V.alt_len > V.ref_len)].copy()
    assert not H.unit.duplicated().any()
    H["gene_handle"] = ~(H.tier.isna() | H.tier.isin(NO_HANDLE))
    print(f"{len(H)} SV-insertion hit units among {len(V)} v2 GEA units "
          f"({int(H.gene_handle.sum())} with a gene handle at the site)")
    return H


def tair10_genes() -> dict:
    """TAIR10 `gene` features per chrom (the insertion's own site gene)."""
    g = {c: [] for c in CHROMS}
    for line in open(lib.TAIR10_GENES_TE):
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[0] not in g or f[2] != "gene":
            continue
        gid = next((x[3:] for x in f[8].split(";") if x.startswith("ID=")), "")
        g[f[0]].append((int(f[3]), int(f[4]), gid))
    out = {}
    for c, v in g.items():
        v.sort()
        out[c] = (np.array([x[0] for x in v]), np.array([x[1] for x in v]), np.array([x[2] for x in v]))
    return out


def genes_at(chrom, pos, G) -> np.ndarray:
    """','-joined TAIR10 gene IDs containing each (chrom, pos); '' if none."""
    out = np.full(len(pos), "", dtype=object)
    chrom = np.asarray(chrom).astype(str); pos = np.asarray(pos)
    for c, (st, en, gid) in G.items():
        for i in np.where(chrom == c)[0]:
            j = np.searchsorted(st, pos[i], side="right")
            hit = [gid[k] for k in range(max(0, j - 50), j) if en[k] >= pos[i]]
            out[i] = ",".join(sorted(set(hit)))
    return out


def insertion_records() -> pd.DataFrame:
    """Every arch3 SV insertion with its four-field key, exact af_store row, v2 `unit`, and content
    (sv_content.record_content: TE columns, event content class, carrier-assembly genes)."""
    D = pd.read_csv(f"{R1}/insertion_context.csv")
    D["key"] = D.chrom + "|" + D.rec.astype(str)
    idx = np.load(f"{lib.AF_STORE}/index_nonsnp.npz", allow_pickle=True)
    ich = idx["chrom"].astype(str)
    parts = []
    for ch in CHROMS:
        m = np.load(f"{lib.PROJ}/panel/arch3/{ch.lower()}/var_pa_231_arch3_{ch.lower()}.meta.npz",
                    allow_pickle=True)
        rl = m["ref_len"].astype(np.int64); al = m["alt_len"].astype(np.int64)
        pos = m["pos"].astype(np.int64)
        ns = np.where((rl != 1) | (al != 1))[0]
        sel = np.where(ich == ch)[0]
        assert len(sel) == len(ns) and (idx["pos"][sel] == pos[ns]).all() \
            and (idx["ref_len"][sel] == rl[ns]).all() and (idx["alt_len"][sel] == al[ns]).all(), \
            f"{ch}: af_store index is not the panel non-SNP subset in order"
        row_of_rec = np.full(len(pos), -1, np.int64); row_of_rec[ns] = sel
        d = D[D.chrom == ch]; rec = d.rec.to_numpy()
        assert (pos[rec] == d.pos.to_numpy()).all() and ((al - rl)[rec] == d["size"].to_numpy()).all()
        parts.append(d.assign(ref_len=rl[rec], alt_len=al[rec], store_row=row_of_rec[rec]))
    D = pd.concat(parts, ignore_index=True)
    assert (D.store_row >= 0).all()
    U = np.load(UN.UNITS_NPZ, allow_pickle=True)                 # af_store row -> v2 unit (every row is in one unit)
    assert len(U["indices"]) == len(ich)
    unit_of = np.empty(len(ich), np.int64)
    unit_of[U["indices"]] = np.repeat(np.arange(len(U["indptr"]) - 1), np.diff(U["indptr"]))
    D["unit"] = unit_of[D.store_row.to_numpy()]

    RC = SC.record_content(set(D.key))
    D = D.merge(RC, on="key", how="left")
    for c in ("content_class", "cargo", "top_family", "top_superfamily", "tsd_status", "event_key",
              "rep_key", "gene_kind", "asm_lo_genes", "asm_lo_relation"):
        D[c] = D[c].fillna("")
    D["gene_called"] = D.gene_called.fillna(False).astype(bool)
    print(f"  content: {int((D.content_class != '').sum()):,}/{len(D):,} insertion records have an event class; "
          f"{int(D.span_te.notna().sum()):,} a TE classification", flush=True)
    A = pd.read_csv(f"{R1}/liftback_annotation.csv", dtype={"asm": str}, keep_default_na=False)
    A["lifted"] = A.ok.astype(str).str.lower().isin(["true", "1"])
    D = D.merge(A[["key", "lifted", "asm", "tname", "tstart", "tend", "helixer", "liftoff", "trash", "repeat"]],
                on="key", how="left")
    D["lifted"] = D.lifted.fillna(False).astype(bool)
    for c in ("helixer", "liftoff", "trash", "repeat"):
        D[c] = D[c].fillna("")
    # which Col-0 gene the insertion sits in (copied_gene = carried genes other than this one)
    D["site_gene"] = genes_at(D.chrom, D.pos, tair10_genes())
    return D


def mode(s, order=()):
    """Majority value; ties go to the earlier value of `order` (the display order of the class,
    TE first), else alphabetical."""
    s = s[s != ""]
    if not len(s):
        return ""
    m = s.mode().tolist()
    if len(m) > 1:
        pri = {c: i for i, c in enumerate(order)}
        m.sort(key=lambda v: (pri.get(v, len(pri)), v))
    return m[0]


def mode_content(s):
    return mode(s, SC.CONTENT)


def mode_cargo(s):
    return mode(s, SC.CARGO)


def n_distinct(s):
    return s[s != ""].nunique()


def union(s):
    vals = sorted({x for v in s for x in str(v).split(",") if x})
    return ",".join(vals)


def counts(s):
    """'a:3,b:1' -- every value present among the split records, with its record count."""
    vc = s[s != ""].value_counts()
    return ",".join(f"{k}:{v}" for k, v in vc.items())


def collapse(D: pd.DataFrame) -> pd.DataFrame:
    """One row per v2 unit (the insertion locus; for an SV a Truvari event). chrom / pos / ref_len /
    alt_len / size are the unit's representative member (v2/units.py `info`); `n_alleles` counts the
    distinct (pos, ref_len, alt_len) among the members.

    `content_class` (the event's 8-class cls), `cargo`, `top_family` and `top_superfamily` are
    the majority call over the member records; `content_all` / `top_family_all` carry EVERY value
    seen with its record count, span_te / span_simple / top_div are medians, and helixer /
    liftoff / trash / repeat / asm_lo_* are the union over records. Nothing is dropped -- the
    per-record table has the rest.
    """
    g = D.groupby(LOC)
    C = g.agg(n_rec=("key", "size"), n_alleles=("rec_allele", "nunique"),
              freq_max=("freq", "max"), n_alt_sum=("n_alt", "sum"), n_called=("n_called", "mean"),
              content_class=("content_class", mode_content), n_content=("content_class", n_distinct),
              content_all=("content_class", counts), n_events=("event_key", n_distinct),
              gene_called=("gene_called", "any"),
              cargo=("cargo", mode_cargo), top_family=("top_family", mode),
              top_family_all=("top_family", counts), top_superfamily=("top_superfamily", mode),
              span_te=("span_te", "median"), span_simple=("span_simple", "median"),
              top_div=("top_div", "median"),
              lifted_frac=("lifted", "mean"),
              helixer=("helixer", union), liftoff=("liftoff", union),
              trash=("trash", union), repeat=("repeat", union),
              asm_lo_genes=("asm_lo_genes", union), asm_lo_relation=("asm_lo_relation", union),
              site_gene=("site_gene", union)).reset_index()
    C["freq_sum"] = C.n_alt_sum / C.n_called
    C["maf_max"] = g.freq.agg(lambda f: float(np.max(np.minimum(f, 1 - f)))).values
    rep = UN.info(C.unit.to_numpy())[["unit"] + K4]
    C = rep.assign(size=rep.alt_len - rep.ref_len).merge(C, on="unit", validate="1:1")
    for c in ("helixer", "liftoff", "trash", "repeat"):
        C[c + "_hit"] = C[c].str.len() > 0
    # a Col-0 gene the insertion carries in its carrier assembly (the liftback's Liftoff overlap,
    # or asm_genes' carried genes) other than the gene it sits in
    site = C.site_gene.map(at_ids)
    C["copied_gene"] = [",".join(sorted((at_ids(l) | at_ids(a)) - st))
                        for l, a, st in zip(C.liftoff, C.asm_lo_genes, site)]
    if "flank_cov" in D:                         # content evidence exists for some records
        C = C.merge(SC.locus_maxima(D, LOC), on=LOC, how="left")
    return C


def at_ids(v: str) -> set:
    """AT-IDs from a Liftoff gene string; strips Liftoff's copy suffix (AT1G01010_1)."""
    return {x.split("_")[0].upper() for x in str(v).split(",") if x[:2].upper() == "AT"}


def content_evidence(D: pd.DataFrame, keys: set) -> pd.DataFrame:
    """Flank-copy and bp-level carrier evidence for the given records (cached by key; records not
    in the cache are computed and appended to it)."""
    import json
    want = set(keys)
    meta_f = EVIDENCE_CACHE + ".params.json"
    fresh = os.path.exists(meta_f) and json.load(open(meta_f)) == SC.EVIDENCE_PARAMS
    if fresh and os.path.exists(EVIDENCE_CACHE):
        cached = pd.read_csv(EVIDENCE_CACHE)          # default NA handling: numeric columns stay numeric
        for c in ("c_helixer_orphan", "c_liftoff_genes", "c_liftoff_extra_copy", "c_trash_family", "c_repeat_type"):
            if c in cached:
                cached[c] = cached[c].fillna("").astype(str)
        if keys <= set(cached.key):
            return cached[cached.key.isin(keys)]
        keys = keys - set(cached.key)                    # compute only the records not cached yet
    else:
        cached = None
    sub = D[D.key.isin(keys)].copy()
    print(f"  content evidence for {len(sub):,} records ...", flush=True)
    ref = SC.load_ref()
    alt = SC.load_alt(f"{R1}/seq", set(sub.key))
    ins = {k: SC.inserted_part(ref[c][p - 1:p - 1 + rl], alt[k])
           for k, c, p, rl in zip(sub.key, sub.chrom, sub.pos, sub.ref_len)}
    F = SC.flank_blast(sub[["key", "chrom", "pos", "ref_len"]], ins, ref, f"{OUT}/content_tmp")
    print("    flank blast done", flush=True)
    sub["ok"] = sub.lifted
    Cr = SC.carrier(sub[["key", "asm", "tname", "tstart", "tend", "ok"]])
    print("    carrier coverage done", flush=True)
    E = pd.DataFrame({"key": sub.key.values, "ins_len": [len(ins[k]) for k in sub.key]})
    E = E.merge(F, left_on="key", right_index=True, how="left").merge(Cr, left_on="key", right_index=True, how="left")
    for c in ("flank_cov", "flank_adj_cov"):
        E[c] = E[c].fillna(0.0)
    if cached is not None:
        E = pd.concat([cached, E], ignore_index=True)
    E.to_csv(EVIDENCE_CACHE, index=False)
    json.dump(SC.EVIDENCE_PARAMS, open(meta_f, "w"))
    return E[E.key.isin(want)]


def trajectories(rows: np.ndarray):
    """p0 and gen9 per-garden mean AF for a set of af_store rows (records)."""
    p0 = S3.founding_p0(rows)
    gm, gard = S3.garden_means(rows)
    return p0, gm, gard


def c2c3(p0: np.ndarray, last: np.ndarray, bio1: np.ndarray, bio12: np.ndarray, prefix: str) -> pd.DataFrame:
    """last: gardens x loci. Same definitions as screen_3criteria."""
    delta = last - p0[None, :]
    fin = np.isfinite(delta); n_g = fin.sum(0)
    out = {}
    with np.errstate(invalid="ignore"):
        out["p0"] = p0
        out["C2_n_big"] = (np.abs(delta) > 0.05).sum(0)
        out["C2_consistency"] = np.maximum((delta > 0).sum(0), (delta < 0).sum(0)) / np.maximum(n_g, 1)
        out["C2_mean_delta"] = np.nanmean(delta, 0)
        out["C2_max_abs_delta"] = np.nanmax(np.abs(np.where(fin, delta, np.nan)), 0)
    n = delta.shape[1]
    r1 = np.full(n, np.nan); p1 = r1.copy(); r12 = r1.copy(); p12 = r1.copy()
    for j in range(n):
        m = fin[:, j]
        if m.sum() < 10 or not np.isfinite(p0[j]) or p0[j] <= 0:
            continue
        a = stats.spearmanr(delta[m, j], bio1[m]); b = stats.spearmanr(delta[m, j], bio12[m])
        r1[j], p1[j], r12[j], p12[j] = a.statistic, a.pvalue, b.statistic, b.pvalue
    use1 = np.abs(np.nan_to_num(r1)) >= np.abs(np.nan_to_num(r12))
    out["C3_rho_bio1"], out["C3_rho_bio12"] = r1, r12
    out["C3_best_axis"] = np.where(use1, "bio1", "bio12")
    out["C3_best_rho"] = np.where(use1, r1, r12); out["C3_best_p"] = np.where(use1, p1, p12)
    o = pd.DataFrame(out)
    o["PASS_C2"] = (o.C2_n_big >= 3) & (o.C2_consistency >= 0.60)
    o["PASS_C3"] = o.C3_best_p < 0.05
    return o.add_prefix(prefix)


def pct(s): return f"{100*s.mean():5.1f}%"


def main():
    H = load_hits(); D = insertion_records()
    D["rec_allele"] = D.pos.astype(str) + ":" + D.ref_len.astype(str) + ":" + D.alt_len.astype(str)
    maf = np.minimum(D.freq, 1 - D.freq)
    fmax = maf.groupby(D.unit).transform("max")                 # locus MAF = best member record
    hit_rec = D.unit.isin(H.unit)
    E = content_evidence(D, set(D.key[(fmax >= 0.05) | hit_rec]))
    D = D.merge(E, on="key", how="left")
    R = H[LOC + ["gene_handle"] + HIT_COLS].merge(D, on=LOC, how="left")
    assert R.key.notna().all(), "an SV-insertion hit unit has no arch3 insertion record"
    n_mem = np.diff(np.load(UN.UNITS_NPZ)["indptr"])[H.unit.to_numpy()]
    assert (R.groupby("unit").size().reindex(H.unit).to_numpy() == n_mem).all(), \
        "a hit unit's member records are not all arch3 insertion records"
    print(f"  {len(R)} insertion records at {len(H)} hit units "
          f"(records per unit: median {R.groupby(LOC).size().median():.0f}, max {R.groupby(LOC).size().max()})")

    # ---- trajectories: per record, then summed per locus --------------------------------
    rows = R.store_row.to_numpy()
    p0, gm, gard = trajectories(rows)
    sites = gm.index.to_numpy()
    bio1 = gard.loc[sites, "bio1"].to_numpy(float); bio12 = gard.loc[sites, "bio12"].to_numpy(float)
    last = gm.to_numpy(dtype=np.float32)                          # gardens x records
    rec_stats = c2c3(p0, last, bio1, bio12, "rec_")
    R = pd.concat([R.reset_index(drop=True), rec_stats], axis=1)
    R.to_csv(f"{OUT}/sv_hit_cargo_records.csv", index=False)

    loc_id = R.groupby(LOC, sort=False).ngroup().to_numpy()
    nloc = loc_id.max() + 1
    p0_sum = np.zeros(nloc); last_sum = np.zeros((last.shape[0], nloc), dtype=np.float32)
    p0f = np.nan_to_num(p0); lastf = np.nan_to_num(last)
    np.add.at(p0_sum, loc_id, p0f)
    for j in range(len(loc_id)):
        last_sum[:, loc_id[j]] += lastf[:, j]
    loc_stats = c2c3(p0_sum, last_sum, bio1, bio12, "sum_")
    # per-locus best single record (what the GEA actually tested)
    best = (R.assign(_p=R.rec_C3_best_p.fillna(1)).sort_values("_p")
              .groupby(LOC, sort=False).first()
              .reset_index()[LOC + ["rec_p0", "rec_C3_best_axis", "rec_C3_best_rho", "rec_C3_best_p",
                                   "rec_C2_n_big", "rec_C2_consistency", "freq"]]
              .rename(columns={"freq": "rec_freq"}))
    C = collapse(D[D.unit.isin(H.unit)])
    first_loc = pd.DataFrame({k: R.groupby(loc_id)[k].first() for k in LOC})
    loc_stats = pd.concat([first_loc.reset_index(drop=True), loc_stats], axis=1)
    L = (H[LOC + ["gene_handle"] + HIT_COLS].merge(C, on=LOC).merge(loc_stats, on=LOC).merge(best, on=LOC))
    assert (L[K4].to_numpy() == H.set_index("unit").loc[L.unit, K4].to_numpy()).all(), "unit representative disagrees with v2 table"
    L.to_csv(f"{OUT}/sv_hit_cargo.csv", index=False)
    print(f"  wrote {OUT}/sv_hit_cargo.csv ({len(L)} units) and sv_hit_cargo_records.csv ({len(R)} records)")

    # ---- 1. composition vs background (both per locus) --------------------------------
    BG = collapse(D)
    BG.to_csv(f"{OUT}/sv_insertion_loci_background.csv", index=False)
    BGe = BG[BG.maf_max >= 0.05]                      # a record eligible for the MAF>0.05 GEA
    print("\n== content class (sv_event_gcargo.csv cls), % of insertion LOCI ==")
    print(f"{'':26}{'hit loci':>10}{'all loci':>10}{'eligible':>10}   (locus = unit; eligible = any member record freq>=0.05)")
    for c in SC.CONTENT + [""]:
        print(f"{c or '(no event)':<26}{pct(L.content_class == c):>10}{pct(BG.content_class == c):>10}{pct(BGe.content_class == c):>10}")
    print("\n== TE span of the allele (graffite cargo), % of insertion LOCI ==")
    for c in SC.CARGO:
        print(f"{c:<26}{pct(L.cargo == c):>10}{pct(BG.cargo == c):>10}{pct(BGe.cargo == c):>10}")
    for c, l in (("helixer", "de novo gene (Helixer)"), ("liftoff", "known Col-0 gene"),
                 ("trash", "satellite/tandem"), ("repeat", "repeat compartment")):
        print(f"{l:<26}{pct(L[c+'_hit']):>10}{pct(BG[c+'_hit']):>10}{pct(BGe[c+'_hit']):>10}")
    print(f"{'lifted (any rec)':<26}{pct(L.lifted_frac > 0):>10}{pct(BG.lifted_frac > 0):>10}{pct(BGe.lifted_frac > 0):>10}")
    print(f"{'gene content called':<26}{pct(L.gene_called):>10}{pct(BG.gene_called):>10}{pct(BGe.gene_called):>10}")
    print(f"\nmedian size        hits {L['size'].median():,.0f}   all {BG['size'].median():,.0f}   eligible {BGe['size'].median():,.0f}")
    print(f"median n_rec/locus hits {L.n_rec.median():.0f}   all {BG.n_rec.median():.0f}   eligible {BGe.n_rec.median():.0f}")
    print(f"median freq_sum    hits {L.freq_sum.median():.3f}   all {BG.freq_sum.median():.3f}   eligible {BGe.freq_sum.median():.3f}")
    print(f"content class disagrees across member records: {int((L.n_content > 1).sum())}/{len(L)} hit loci")
    print(pd.crosstab(L.cargo, L.content_class).reindex(index=SC.CARGO).fillna(0).astype(int).to_string())

    # ---- 2. by gene handle at the SITE ---------------------------------------------------
    print("\n== hit loci: site tier x content class ==")
    print(pd.crosstab(L.tier.fillna("none"), L.content_class).to_string())
    print("\nTE superfamily / family of TE hit loci (n>=2):")
    te = L[L.content_class == "TE"]
    for c in ("top_superfamily", "top_family"):
        v = te[c].replace("", "?").value_counts()
        print(v[v >= 2].to_string())

    # ---- 3. tables --------------------------------------------------------------------
    pd.set_option("display.width", 300); pd.set_option("display.max_columns", 60)
    cols = ["unit", "chrom", "pos", "size", "n_rec", "freq_sum", "tier", "nearest_gene", "dist_to_gene",
            "content_class", "top_family", "span_te", "helixer_hit", "liftoff", "asm_lo_genes", "trash", "repeat",
            "gea_best_axis", "gea_sig_axes", "gea_nlp", "gea_n_clusters",
            "sum_p0", "sum_C2_n_big", "sum_C2_consistency", "sum_C3_best_axis", "sum_C3_best_rho", "sum_C3_best_p",
            "rec_C3_best_rho", "rec_C3_best_p"]
    nh = L[~L.gene_handle].sort_values("sum_C3_best_p")
    print(f"\n== {len(nh)} hit loci with NO gene handle at the site -- what the insertion carries ==")
    print(nh[cols].round(3).to_string(index=False))
    g = L[L.liftoff_hit | L.helixer_hit].sort_values("sum_C3_best_p")
    print(f"\n== {len(g)} hit loci whose inserted sequence carries a gene (Liftoff known / Helixer de novo) ==")
    print(g[cols].round(3).to_string(index=False))
    s = L[L.sum_PASS_C2 & L.sum_PASS_C3].sort_values("sum_C3_best_p")
    print(f"\n== {len(s)} hit loci passing C2+C3 on the summed insertion-present allele ==")
    print(s[cols].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
