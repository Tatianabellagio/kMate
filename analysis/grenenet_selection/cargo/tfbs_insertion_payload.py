#!/usr/bin/env python
"""What TF-binding sites does each significant SV insertion BRING IN?

The companion question to `tfbs_turnover.py`. That script asks what a variant does to
*reference* sequence. This one asks about the inserted sequence itself: it is absent from
TAIR10, so every motif inside it is allele-specific by construction -- a pure gain. Neither
the ATAC track nor the 1001T eQTL can see it (both are Col-0 reference-coordinate), so the
sequence has to speak for itself.

Scope: the 193 hit insertion loci, one dominant record each. No background locus set.

## Why a per-sequence null is unavoidable

619 PlantTFDB motifs scanned over a 475 bp sequence return tens of hits at p < 1e-4 BY
CHANCE (~2 x 475 x 619 x 1e-4 ~ 59 expected). A raw motif count per locus is therefore
meaningless, and an AT-rich insertion will "carry" more AT-rich motifs than a GC-rich one
for no biological reason at all.

So each insertion is its own control: `fasta-shuffle-letters -kmer 2` builds N_SHUF
replicates that preserve the sequence's length AND dinucleotide composition, and the same
FIMO scan and the same filters run over both. The reported number is
    observed sites  vs  the mean over its own shuffles,
with an empirical p = the fraction of shuffles reaching the observed count. That keeps the
whole analysis inside the hits -- no comparison to other loci is made or implied.

Counting is at a fixed **p-value** threshold on both sides, because FIMO's q-value is
computed over whatever is in the input file and so is not comparable between a real
sequence and its shuffles. `q < Q_MAX` is carried as an extra flag on real hits only.
Low-complexity and repeat-tract matches (`tfbs_turnover.low_complexity` / `repeat_tract`,
the CAM5 and AT4G13200 lessons) are dropped from both sides identically, and so are tandem
arrays with a LONGER period -- see `long_repeat_tract`. That last filter is not optional:
without it the plant telomere 7-mer (TTTAGGG/AAACCCT) is the single biggest "result" in the
analysis, and it is repeat-copy-number variation at five pericentromeric Chr1 loci.

## What is joined on

The payload only matters where it can act, so each locus carries its landing context
(promoter / intron / UTR / CDS / intergenic, nearest gene and its function), its content
(`content_class`, the SV event's class in sv_event_gcargo.csv, and the RepBase TE classification of
the allele -- top_family / top_superfamily / span_te / top_div from graffite/sv_repeat_class_records.csv,
the project's one source, carried by the dossier), the annotation layers (panel recurrence --
sequence that recurs is delivering its payload to many sites at once), and whether the insertion point sits in open chromatin in the
multi-tissue ATAC union. A motif payload landing in a promoter that is accessible in leaf is
a different proposition from the same payload in a gene desert.

Outputs -> results/tfbs_payload/
  payload_sites.csv    every kept FIMO hit on a real insertion, with its TF family
  payload_loci.csv     one row per locus: observed vs shuffled, enrichment, empirical p
  payload_families.csv one row per (locus, TF family) that is over-represented vs shuffles

Usage:  python tfbs_insertion_payload.py [--shuffles 100] [--thresh 1e-4] [--procs 8]
env: kmate for this script; FIMO + fasta-shuffle-letters from the `meme` env.
"""
from __future__ import annotations

import argparse
import re
import os
import subprocess
import sys
import tempfile
from multiprocessing import Pool

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
GEA = os.path.abspath(os.path.join(HERE, ".."))
# the hit tables and the shared FIMO/content helpers live in genes/convergence, which is
# another agent's tree: this script READS from it and writes only under cargo/results
CONV = f"{GEA}/genes/convergence"
sys.path.insert(0, HERE); sys.path.insert(0, CONV); sys.path.insert(0, GEA)
import sv_content as SC                                          # noqa: E402
from tfbs_turnover import (MOTIFS, FAMILY, FIMO, Q_MAX,          # noqa: E402
                           low_complexity, repeat_tract)

R = f"{CONV}/results"                     # inputs
OUT = f"{HERE}/results/tfbs_payload"      # outputs
R1 = f"{GEA}/r1_sv_negative_selection/results/sv_adaptive"
SHUF = "/global/home/users/tbellg/miniforge3/envs/meme/bin/fasta-shuffle-letters"
ATAC = ("/global/scratch/projects/fc_moilab/weiwei/synthetic_evolution/"
        "ATAC-seq/ATAC-seq_multitissue.bed")
K4 = ["chrom", "pos", "ref_len", "alt_len"]
TISSUES = ["flower", "leaf", "root", "shoot"]


# ---------------------------------------------------------------------------------------------
# inputs
# ---------------------------------------------------------------------------------------------
def load_loci() -> pd.DataFrame:
    """The 193 hit loci, their dominant record, landing context and annotation layers."""
    D = pd.read_csv(f"{R}/sv_hit_dossier.csv", keep_default_na=False)
    A = pd.read_csv(f"{R}/sv_hit_annotation_loci.csv", keep_default_na=False)
    for c in ("pos", "ref_len", "alt_len"):
        D[c] = D[c].astype(int); A[c] = A[c].astype(int)
    D = D.merge(A.drop(columns=[c for c in A.columns if c in D.columns and c not in K4]),
                on=K4, how="left")
    for c in ("size", "gea_nlp", "gwas_n_gardens", "dist_to_gene", "freq_sum", "n_carriers",
              "n_called", "span_te", "top_div", "rec_n_loci", "trf_period", "trf_copies",
              "trf_span", "dust_frac", "gc"):
        D[c] = pd.to_numeric(D[c], errors="coerce")
    D["site_cat"] = [site_cat(r) for r in D.itertuples()]
    return D


def site_cat(r) -> str:
    """Same landing-site classifier the notebook uses."""
    if str(r.site_feature).startswith("CDS"):
        return "CDS"
    if r.site_gene_type == "TE_gene":
        return "TE gene"
    if r.site_gene_type == "pseudogene":
        return "pseudogene"
    if r.site_feature in ("5'UTR", "3'UTR", "exon(non-coding)"):
        return "UTR / ncRNA exon"
    if "intron" in str(r.site_feature) or r.site_feature == "splice-region":
        return "intron"
    if r.site_feature:
        return "other genic"
    return {"3_promoter": "promoter (<= 1 kb)", "6_TE": "TE region",
            "7_proximal_intergenic": "intergenic", "8_gene_desert": "gene desert"}.get(r.tier, "intergenic")


def inserted_seqs(D: pd.DataFrame) -> dict:
    """The net new sequence of each locus' dominant record, keyed by locus id."""
    keys = set(D.dom_key)
    ref = SC.load_ref()
    alt = SC.load_alt(f"{R1}/seq", keys)
    out = {}
    for lid, k, c, p, rl in zip(D.locus_id, D.dom_key, D.chrom, D.pos, D.ref_len):
        out[lid] = SC.inserted_part(ref[c][p - 1:p - 1 + rl], alt[k])
    return out


# ---------------------------------------------------------------------------------------------
# FIMO over the real sequences and their dinucleotide shuffles
# ---------------------------------------------------------------------------------------------
def write_fasta(seqs: dict, path: str) -> str:
    with open(path, "w") as f:
        for k, s in seqs.items():
            if s:
                f.write(f">{k}\n{s}\n")
    return path


def shuffled_fasta(src: str, dst: str, n: int, seed: int = 1) -> str:
    """N dinucleotide-preserving shuffles per sequence (names become <id>_<i>)."""
    with open(dst, "w") as o:
        p = subprocess.run([SHUF, "-kmer", "2", "-copies", str(n), "-seed", str(seed), src],
                           stdout=o, stderr=subprocess.PIPE, text=True)
    if p.returncode != 0:
        raise SystemExit(f"fasta-shuffle-letters failed: {(p.stderr or '')[-400:]}")
    return dst


def _fimo_chunk(args) -> pd.DataFrame:
    fa, thresh = args
    with tempfile.TemporaryDirectory() as td:
        cmd = [FIMO, "--oc", td, "--thresh", str(thresh), "--verbosity", "1", MOTIFS, fa]
        p = subprocess.run(cmd, capture_output=True, text=True)
        tsv = f"{td}/fimo.tsv"
        if p.returncode != 0 or not os.path.exists(tsv):
            raise SystemExit(f"FIMO failed: {(p.stderr or '')[-400:]}")
        d = pd.read_csv(tsv, sep="\t", comment="#")
    d = d.dropna(subset=["motif_id", "sequence_name"])
    return d.rename(columns={"p-value": "pval", "q-value": "qval"})


def split_fasta(path: str, n: int, wd: str) -> list:
    """Split into n chunks on record boundaries, so FIMO can run in parallel."""
    recs, cur = [], []
    for line in open(path):
        if line.startswith(">") and cur:
            recs.append("".join(cur)); cur = []
        cur.append(line)
    if cur:
        recs.append("".join(cur))
    n = max(1, min(n, len(recs)))
    out = []
    for i in range(n):
        p = f"{wd}/chunk{i}.fa"
        with open(p, "w") as f:
            f.writelines(recs[i::n])
        out.append(p)
    return out


def scan(fa: str, thresh: float, procs: int, wd: str) -> pd.DataFrame:
    chunks = split_fasta(fa, procs, wd)
    with Pool(len(chunks)) as pool:
        parts = pool.map(_fimo_chunk, [(c, thresh) for c in chunks])
    return pd.concat(parts, ignore_index=True)


TELO = re.compile(r"AAACCCT|AGGGTTT|TTTAGGG|CCCTAAA", re.I)


def long_repeat_tract(s: str, kmin: int = 4, kmax: int = 12, min_units: int = 3) -> bool:
    """A tandem repeat with a period too long for `tfbs_turnover.repeat_tract` (which stops at 3).

    Measured here: the plant telomere unit is the 7-mer TTTAGGG / AAACCCT, so an interstitial
    telomeric array sails through the di/tri-nucleotide filter and FIMO then reports it as a
    dense cluster of binding sites. On the first pass it produced the single largest "signal"
    in the whole analysis -- SRS at 22x on ONE motif, 62% of whose matches are telomeric, plus
    38% of MYB_related and 49% of Trihelix -- concentrated in five pericentromeric Chr1 loci.
    Telobox-binding proteins (TRB, and the MYB_related telobox factors) do bind this sequence,
    so it is not purely an artefact; but it is repeat-copy-number variation, not the arrival of
    a new regulatory element, and it swamps everything else if left in.
    """
    s = (s or "").upper()
    for k in range(kmin, kmax + 1):
        for i in range(k):
            unit = s[i:i + k]
            if len(unit) < k:
                continue
            run = 0
            for j in range(i, len(s) - k + 1, k):
                run = run + 1 if s[j:j + k] == unit else 0
                if run >= min_units:
                    return True
    return False


def keep_hits(d: pd.DataFrame, thresh: float) -> pd.DataFrame:
    """Identical filtering on real and shuffled sides: p threshold + complexity rules."""
    d = d[pd.to_numeric(d.pval, errors="coerce") < thresh].copy()
    seq = d.matched_sequence.astype(str)
    d["low_complexity"] = [low_complexity(s) for s in seq]
    d["repeat_tract"] = [repeat_tract(s) for s in seq]
    d["long_repeat"] = [long_repeat_tract(s) for s in seq]
    d["telomeric"] = [bool(TELO.search(s)) for s in seq]
    return d[~d.low_complexity & ~d.repeat_tract & ~d.long_repeat & ~d.telomeric].copy()


# ---------------------------------------------------------------------------------------------
# open chromatin at the landing site
# ---------------------------------------------------------------------------------------------
def atac_at(D: pd.DataFrame) -> pd.DataFrame:
    """Does the insertion point fall in a multi-tissue ATAC peak, and in how many tissues?"""
    A = pd.read_csv(ATAC, sep="\t")
    A.columns = [c.split("/")[0] for c in A.columns]
    A["chrom"] = "Chr" + A.chrom.astype(str)
    rows = []
    for (ch, pos) in zip(D.chrom, D.pos):
        g = A[(A.chrom == ch) & (A.start <= pos) & (A.end >= pos)]
        if len(g):
            b = g.iloc[0]
            rows.append(dict(atac_peak=True, atac_n_tissue=int(b.num),
                             atac_tissues=",".join(t for t in TISSUES if int(b.get(t, 0)) > 0)))
        else:
            near = A[A.chrom == ch]
            d = np.minimum(abs(near.start - pos), abs(near.end - pos)).min() if len(near) else np.nan
            rows.append(dict(atac_peak=False, atac_n_tissue=0, atac_tissues="",
                             atac_dist=int(d) if np.isfinite(d) else np.nan))
    P = pd.DataFrame(rows)
    if "atac_dist" not in P:
        P["atac_dist"] = np.nan
    return P


# ---------------------------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--shuffles", type=int, default=100)
    ap.add_argument("--thresh", type=float, default=1e-4)
    ap.add_argument("--procs", type=int, default=len(os.sched_getaffinity(0)))
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)

    D = load_loci()
    D["locus_id"] = [f"{c}_{p}" for c, p in zip(D.chrom, D.pos)]
    print(f"{len(D)} hit insertion loci", flush=True)
    seqs = inserted_seqs(D)
    D["ins_bp"] = D.locus_id.map(lambda k: len(seqs.get(k, "")))
    print(f"inserted sequence: {D.ins_bp.sum():,} bp total, median {D.ins_bp.median():.0f} bp", flush=True)

    # FIMO reports the MEME file's primary name, which here is the TF's AGI (Gene_id); the
    # Matrix_id (MP00xxx) comes through as motif_alt_id. Joining on Matrix_id silently yields
    # no family for any hit.
    fam = pd.read_csv(FAMILY, sep="\t").rename(columns={"Gene_id": "motif_id", "Family": "tf_family",
                                                        "Matrix_id": "matrix_id"})
    fam = fam[["motif_id", "tf_family", "matrix_id"]].drop_duplicates("motif_id")

    with tempfile.TemporaryDirectory() as wd:
        real_fa = write_fasta(seqs, f"{wd}/real.fa")
        print(f"  FIMO on the real sequences ({a.procs} procs) ...", flush=True)
        real = keep_hits(scan(real_fa, a.thresh, a.procs, wd), a.thresh)
        print(f"  {len(real)} kept sites on real sequence", flush=True)
        print(f"  FIMO on {a.shuffles} dinucleotide shuffles of each ...", flush=True)
        shuf_fa = shuffled_fasta(real_fa, f"{wd}/shuf.fa", a.shuffles)
        shuf = keep_hits(scan(shuf_fa, a.thresh, a.procs, wd), a.thresh)
        print(f"  {len(shuf)} kept sites over all shuffles", flush=True)

    real = real.merge(fam, on="motif_id", how="left")
    real["tf_family"] = real.tf_family.fillna("?")
    real["locus_id"] = real.sequence_name
    real["q_ok"] = pd.to_numeric(real.qval, errors="coerce") < Q_MAX
    real.to_csv(f"{OUT}/payload_sites.csv", index=False)

    shuf = shuf.merge(fam, on="motif_id", how="left")
    shuf["tf_family"] = shuf.tf_family.fillna("?")
    # fasta-shuffle-letters names replicates "<id>_shuf_<i>", and <id> itself contains "_"
    sp = shuf.sequence_name.astype(str).str.rsplit("_shuf_", n=1)
    shuf["locus_id"] = sp.str[0]
    shuf["rep"] = sp.str[1]
    assert shuf.locus_id.isin(set(seqs)).all(), "shuffled replicate names do not map back to a locus"

    # ---- per locus: observed vs its own shuffles
    obs = real.groupby("locus_id").agg(n_sites=("motif_id", "size"),
                                       n_motifs=("motif_id", "nunique"),
                                       n_families=("tf_family", "nunique"),
                                       n_sites_q=("q_ok", "sum")).reset_index()
    per_rep = shuf.groupby(["locus_id", "rep"]).size().rename("n").reset_index()
    nul = per_rep.groupby("locus_id").n.agg(exp_sites="mean", exp_sd="std",
                                            exp_p95=lambda s: s.quantile(0.95)).reset_index()
    L = D.merge(obs, on="locus_id", how="left").merge(nul, on="locus_id", how="left")
    for c in ("n_sites", "n_motifs", "n_families", "n_sites_q"):
        L[c] = L[c].fillna(0).astype(int)
    # loci whose shuffles produced no hits at all still need an expectation of 0
    L["exp_sites"] = L.exp_sites.fillna(0.0)
    L["enrich"] = L.n_sites / L.exp_sites.replace(0, np.nan)
    cnt = {(l, r): n for l, r, n in per_rep.itertuples(index=False)}
    L["emp_p"] = [
        (1 + sum(cnt.get((lid, str(i)), 0) >= obs_n for i in range(1, a.shuffles + 1))) / (a.shuffles + 1)
        for lid, obs_n in zip(L.locus_id, L.n_sites)]
    L["sites_per_kb"] = 1000 * L.n_sites / L.ins_bp.replace(0, np.nan)
    # 193 loci are tested, so ~10 reach p <= 0.05 by chance. BH over the empirical p-values.
    o = np.argsort(L.emp_p.to_numpy()); m = len(L)
    q = np.empty(m); run = 1.0
    for rank, i in enumerate(o[::-1]):
        run = min(run, L.emp_p.to_numpy()[i] * m / (m - rank))
        q[i] = run
    L["emp_q"] = q

    P = atac_at(L)
    L = pd.concat([L.reset_index(drop=True), P], axis=1)
    keep = ["locus_id"] + K4 + ["size", "ins_bp", "test", "gea_nlp", "gea_best_axis", "gwas_n_gardens",
            "freq_sum", "n_carriers", "n_called", "content_class", "top_family", "top_superfamily",
            "span_te", "top_div",
            "rec_n_loci", "site_cat", "nearest_gene", "site_symbol", "dist_to_gene",
            "n_sites", "n_sites_q", "n_motifs", "n_families", "sites_per_kb",
            "exp_sites", "exp_sd", "exp_p95", "enrich", "emp_p", "emp_q",
            "trf_period", "trf_copies", "trf_span", "dust_frac", "gc",
            "atac_peak", "atac_n_tissue", "atac_tissues", "atac_dist", "nearest_gene_fn"]
    keep = [c for c in keep if c in L.columns]
    L = L[keep].sort_values(["emp_p", "enrich"], ascending=[True, False])
    L.to_csv(f"{OUT}/payload_loci.csv", index=False)

    # ---- per (locus, TF family): which families the insertion brings in above its own null
    of = real.groupby(["locus_id", "tf_family"]).size().rename("n_sites").reset_index()
    sf = (shuf.groupby(["locus_id", "tf_family", "rep"]).size().rename("n").reset_index()
              .groupby(["locus_id", "tf_family"]).n.agg(exp_mean="mean", exp_n_rep="size").reset_index())
    F = of.merge(sf, on=["locus_id", "tf_family"], how="left")
    # a family absent from every shuffle has expectation 0 over N_SHUF reps, not a missing value
    F["exp_mean"] = F.exp_mean.fillna(0) * F.exp_n_rep.fillna(0) / a.shuffles
    F["enrich"] = F.n_sites / F.exp_mean.replace(0, np.nan)
    F = F.merge(L[["locus_id", "site_cat", "nearest_gene", "atac_peak", "content_class", "top_family"]],
                on="locus_id", how="left")
    F.sort_values(["locus_id", "n_sites"], ascending=[True, False]).to_csv(
        f"{OUT}/payload_families.csv", index=False)

    # ---- report
    sig = L[L.emp_p <= 0.05]
    print(f"\nwrote {OUT}/payload_{{sites,loci,families}}.csv")
    print(f"\nloci carrying more TF sites than their own dinucleotide shuffles (emp p <= 0.05): "
          f"{len(sig)}/{len(L)}")
    print(f"  of those, in a promoter (<= 1 kb) or genic: "
          f"{int(sig.site_cat.isin(['promoter (<= 1 kb)','intron','UTR / ncRNA exon','CDS']).sum())}")
    print(f"  of those, insertion point in an ATAC peak: {int(sig.atac_peak.sum())}")
    print(f"\nall 193 loci, insertion point in an ATAC peak: {int(L.atac_peak.sum())}")
    # a dinucleotide shuffle destroys tandem structure, so a repeat-rich insertion can enrich for
    # a trivial reason: report how much of the signal sits on loci with a TRF array
    if "trf_period" in L:
        tr = L.trf_period.fillna(0) > 0
        print(f"enriched loci (emp p <= 0.05) carrying a TRF tandem array: "
              f"{int((tr & (L.emp_p <= 0.05)).sum())}/{len(sig)}  "
              f"(all loci with an array: {int(tr.sum())}/{len(L)})")
    print("\ntop 25 by empirical p then enrichment:\n")
    cols = ["locus_id", "ins_bp", "site_cat", "nearest_gene", "site_symbol", "content_class",
            "top_family", "n_sites", "exp_sites", "enrich", "emp_p", "atac_peak", "atac_n_tissue"]
    print(L[[c for c in cols if c in L.columns]].head(25).round(2).to_string(index=False))


if __name__ == "__main__":
    main()
