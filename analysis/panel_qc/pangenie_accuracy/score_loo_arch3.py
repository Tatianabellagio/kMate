#!/usr/bin/env python
"""Score PanGenie calls of an assembly founder against its own assembly, in arch3 space.

Why a new scorer. `loo_concordance.py` splits multi-allelic records into one row per ALT
but gives every row the record-level "carries any non-REF allele" dose, so (a) calling the
wrong allele in a bubble scores as correct and (b) a 30-allele bubble contributes 30
concordant rows per founder. ~99% of SV rows sit in multi-allelic bubbles, so the SV
numbers were mostly this artifact (10002/Chr1 large SV nRD 0.4% -> 12% allele-exact).

Here both sides go through the production decomposition instead (panel/arch3): every
multi-allelic ALT maps to the atomic (biallelic) catalog variants on its graph path
(INFO/ID), and a founder's dose for an atomic variant = number of its GT alleles whose path
carries it -- exactly `convert-to-biallelic.py`. Truth is the founder's own column of the
panel's long-read side (`cactus_78_chr*_haploid.vcf.gz`, already in that space; under arch3v2
the gap-masked one, where a founder's REF calls inside its own scaffold-gap bubble are missing,
panel/arch3v2 fix 4). The PanGenie per-founder VCFs are matched to the catalogue directly
(POS + REF, then each ALT by sequence), not through the panel build's transfer_id_annotation.py,
so the bcftools-merge REF trimming that arch3v2 fix 1 repairs never touches this matching
(`unmatched_records` counts any record that fails). QC as production (`prod_qc`): GQ<20 ->
missing on the multi-allelic record (`qc_pg_v4_filter.sh`) and het -> missing per atomic
variant (arch3 A2 haploidize); both only mask, so their order does not matter.

Works for graphs WITH the founder (the old `loo_genotyped/` calls) and WITHOUT it
(`trueloo_genotyped/`): ALTs are matched to the full-graph annotation by allele string, so
a graph with the founder's private alleles trimmed maps cleanly, and atomic variants no
remaining allele carries come out "absent" (not in the graph -> unrecoverable).

Per truth carrier (the assembly carries the ALT) at each stage, exactly one of:
  recovered   PanGenie calls it (hom; raw stage: hom or het)
  called_ref  PanGenie calls the founder REF there
  no_call     PanGenie genotype missing (./., GQ-masked, het-masked)
  skipped     the variant is in the graph, but PanGenie's GraphBuilder drops its bubble
              (360 of 5.2M records: an allele with undefined bases, or within 2k of a
              chromosome end) -- never genotyped for any short-read founder, production too
  absent      the variant is not in the graph PanGenie genotyped against
plus fp = PanGenie calls a carrier where the assembly says REF, and nRD over atomic
variants where both are called and either is non-REF.

Every row is reported twice: filter=none (all catalog variants) and filter=baseline (only
panel records the analyses keep: >= 2 carriers and call rate >= 50%; needs
panel_record_stats.py). A variant outside the panel fails the baseline.

Panel version: env KMATE_PANEL = arch3v2 (default, production since 2026-10-22) | arch3. Caches go to _cache_<panel>/,
scores to scores/ (arch3) or scores_arch3v2/. The catalogue, the PanGenie calls and the
GraphBuilder-skipped mask are the same for both.

usage (README.md; run.sh runs every step):
  score_loo_arch3.py prepare [chrom]              # per-chrom caches: catalogue map, truth, skipped mask (~25 min)
  score_loo_arch3.py score <ecotype> <vcf> <tag>  # -> scores{_arch3v2}/<tag>_<ecotype>.csv (~5 min)
env: kmate.
"""
from __future__ import annotations
import os
import pickle
import subprocess
import sys
import zlib
import numpy as np
import pandas as pd

BCF = "/global/home/users/tbellg/miniforge3/envs/kmate/bin/bcftools"
PROJ = "/global/scratch/projects/fc_moilab/tbellg/kmate"
ARCH3 = f"{PROJ}/panel/arch3"        # the multi-allelic + atomic catalogue: shared by every panel version
HERE = os.path.dirname(os.path.abspath(__file__))
# Panel version (env KMATE_PANEL, as analysis/grenenet_selection/lib.py): arch3v2 (default, production) or arch3
# (panel/arch3v2/README.md). It sets the truth (the panel's long-read genotypes; arch3v2 = gap-masked, fix 4), the
# panel records behind the filters and frequency strata, and the SV event map; outputs of arch3v2 carry "_arch3v2".
PANEL = os.environ.get("KMATE_PANEL", "arch3v2")
if PANEL not in ("arch3", "arch3v2"):
    raise ValueError(f"KMATE_PANEL must be arch3 or arch3v2, not {PANEL!r}")
VSUF = "" if PANEL == "arch3" else f"_{PANEL}"
PANEL_DIR = f"{PROJ}/panel/{PANEL}"
CACHE = f"{HERE}/_cache_{PANEL}"
SCORES = f"{HERE}/scores{VSUF}"
# scripts of this folder that take every panel-dependent path from here; under arch3v2 any other script that imports
# this module (audit_sv_identity, classical_vs_pangenie, n_gaps/n_gaps_data, ...) refuses to start
PANEL_AWARE = {"score_loo_arch3.py", "score_events.py", "score_freq.py", "score_filters.py",
               "false_call_diagnostics.py", "panel_record_stats.py", "size_rule.py", "n_vs_kept.py", "flc_short_read.py"}
if PANEL != "arch3":
    _main = os.path.basename(getattr(sys.modules["__main__"], "__file__", "") or "")
    if _main not in PANEL_AWARE:
        raise RuntimeError(f"KMATE_PANEL={PANEL}, but {_main or 'this session'} is not panel-aware (score_loo_arch3.PANEL_AWARE)")


def truth_vcf(c: int) -> str:
    """The panel version's long-read side (78 founders, haploid, atomic records): the truth."""
    return f"{PANEL_DIR}/chr{c}/cactus_78_chr{c}_haploid{'_gapmasked' if PANEL == 'arch3v2' else ''}.vcf.gz"


def var_pa_prefix(c: int) -> str:
    """{prefix}.{var_pa,var_called,meta}.npz of the panel version (as lib.var_pa_prefix)."""
    return f"{PANEL_DIR}/chr{c}/var_pa_231_{PANEL}_chr{c}"


CLS = ["SNP", "small", "sv_50_500", "sv_500_5k", "sv_5k"]
STAGES = ["raw", "het", "prod"]
GQ_MIN = 20
N_FOUNDERS = 231
# filters on the panel record (panel_record_stats.py): "baseline" is the filter every
# downstream analysis applies -- not private (>= 2 carriers) and call rate >= 50% of founders
FILTERS = ("none", "baseline")


def filter_masks(c: int) -> dict:
    R = np.load(f"{CACHE}/records_chr{c}.npz")
    inp = R["col"] >= 0
    return {"none": np.ones(len(inp), bool),
            "baseline": inp & (R["n_carriers"] >= 2) & (R["n_called"] >= 0.5 * N_FOUNDERS)}


# any full-graph PanGenie run: atomic variants it never emits = GraphBuilder-skipped bubbles
FULL_GRAPH_RUN = f"{PROJ}/panel/pangenie_genotyping/data/loo_genotyped/10002_genotyping.vcf.gz"


def crc(s: str) -> int:
    return zlib.crc32(s.encode())


def stream(args):
    p = subprocess.Popen([BCF, "query"] + args, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    for line in p.stdout:
        yield line.rstrip("\n").split("\t")
    p.stdout.close()
    if p.wait():
        raise RuntimeError(f"bcftools query failed: {args}")


def prod_qc(raw: np.ndarray, gq: np.ndarray) -> np.ndarray:
    """Production QC of PanGenie doses: het -> missing per atomic variant, then GQ < 20 -> missing."""
    het = np.where(raw == 1, -1, raw)
    return np.where((gq < GQ_MIN) & (het >= 0), -1, het)


def size_class(rl: int, al: int) -> int:
    """lib.py convention: SNP = 1/1; SV = |alt_len - ref_len| > 50 bp; else small."""
    if rl == 1 and al == 1:
        return 0
    d = abs(al - rl)
    return 1 if d <= 50 else 2 if d <= 500 else 3 if d <= 5000 else 4


def prepare(c: int):
    """catalog classes, multi-allelic ALT -> atomic indices, and the 78 truth columns."""
    os.makedirs(CACHE, exist_ok=True)
    idx, cls = {}, []
    for vid, rl, al in stream(["-f", "%INFO/ID\t%REF\t%ALT\n",   # ID column = bubble; atomic ID in INFO
                               f"{ARCH3}/chr{c}/chr{c}_135_annotated_biallelic.sorted.vcf.gz"]):
        idx[vid] = len(cls)
        cls.append(size_class(len(rl), len(al)))
    amap = {}          # (pos, crc(REF)) -> {(crc(ALT), len(ALT)): np.array(atomic indices)}
    for pos, ref, alt, ids in stream(["-f", "%POS\t%REF\t%ALT\t%INFO/ID\n",
                                      f"{ARCH3}/chr{c}/chr{c}_135_annotated.sorted.vcf.gz"]):
        alts, idl = alt.split(","), ids.split(",")
        assert len(alts) == len(idl), (c, pos)
        amap[(int(pos), crc(ref))] = {(crc(a), len(a)): np.array([idx[x] for x in i.split(":")], dtype=np.int32)
                                      for a, i in zip(alts, idl)}
    samples = subprocess.run([BCF, "query", "-l", truth_vcf(c)],
                             capture_output=True, text=True, check=True).stdout.split()
    T = np.full((len(cls), len(samples)), -1, dtype=np.int8)
    for vid, gts in stream(["-f", "%ID\t[%GT,]\n", truth_vcf(c)]):
        g = np.array(gts.rstrip(",").split(","))
        T[idx[vid]] = np.where(g == "1", 1, np.where(g == "0", 0, -1))
    with open(f"{CACHE}/chr{c}.pkl", "wb") as fh:
        pickle.dump(dict(cls=np.array(cls, dtype=np.int8), amap=amap, truth=T, samples=samples), fh,
                    protocol=pickle.HIGHEST_PROTOCOL)
    tmp = f"{CACHE}/skipped_chr{c}.tmp.npy"   # here, not lazily in the scoring array (concurrent tasks raced on the file);
    np.save(tmp, pg_doses(c, FULL_GRAPH_RUN, amap, len(cls))[0] == -9)   # written whole, then renamed
    os.replace(tmp, f"{CACHE}/skipped_chr{c}.npy")
    print(f"Chr{c}: {len(cls):,} atomic, {len(amap):,} multi-allelic, {len(samples)} truth founders "
          f"({truth_vcf(c)})", flush=True)


def pg_doses(c: int, vcf: str, amap: dict, n: int):
    """per atomic variant: raw dose (0/1/2, -1 missing, -9 not in graph) and record GQ."""
    dose = np.full(n, -9, dtype=np.int8)
    gq = np.full(n, -1, dtype=np.int32)
    unmatched = 0
    for pos, ref, alt, gt, q in stream(["-r", f"Chr{c}", "-f", "%POS\t%REF\t%ALT\t[%GT]\t[%GQ]\n", vcf]):
        rec = amap.get((int(pos), crc(ref)))
        if rec is None:
            unmatched += 1
            continue
        paths = [np.zeros(0, dtype=np.int32)] + [rec[(crc(a), len(a))] for a in alt.split(",")]
        allv = np.unique(np.concatenate(paths[1:]))
        al = gt.replace("|", "/").split("/")
        if "." in al:
            d = np.full(len(allv), -1, dtype=np.int8)
        else:
            d = sum(np.isin(allv, paths[int(a)]).astype(np.int8) for a in al)
        dose[allv] = d
        gq[allv] = int(q) if q not in (".", "") else -1
    return dose, gq, unmatched


def skipped_mask(c: int, *_old_args) -> np.ndarray:     # extra args: the old signature (n_gaps/test_pipeline/score_one.py)
    """Atomic variants a full-graph PanGenie run never emits (GraphBuilder-skipped bubbles); written by `prepare`."""
    return np.load(f"{CACHE}/skipped_chr{c}.npy")


def score(eco: str, vcf: str, tag: str):
    os.makedirs(SCORES, exist_ok=True)
    rows = []
    for c in range(1, 6):
        with open(f"{CACHE}/chr{c}.pkl", "rb") as fh:
            K = pickle.load(fh)
        t = K["truth"][:, K["samples"].index(eco)]
        raw, gq, unmatched = pg_doses(c, vcf, K["amap"], len(K["cls"]))
        skip_full = skipped_mask(c)
        # a bubble skipped in the full graph can become genotypable once the founder's allele
        # with the undefined base is trimmed -> "skipped" only where THIS run emitted nothing
        skipped = skip_full & (raw == -9)
        absent = (raw == -9) & ~skip_full
        het = np.where(raw == 1, -1, raw)
        prod = prod_qc(raw, gq)
        FM = filter_masks(c)
        for (st, d), fname in ((x, fn) for x in (("raw", raw), ("het", het), ("prod", prod)) for fn in FILTERS):
            carrier = (d == 2) | ((d == 1) & (st == "raw"))
            called = d >= 0
            for k, name in enumerate(CLS):
                m = (K["cls"] == k) & (t >= 0) & FM[fname]
                tc = m & (t == 1)
                both = m & called
                nonref = both & ((t == 1) | (d > 0))
                rows.append(dict(
                    ecotype=eco, tag=tag, chrom=c, size_class=name, stage=st, filter=fname,
                    truth_carriers=int(tc.sum()), recovered=int((tc & carrier).sum()),
                    called_ref=int((tc & (d == 0)).sum()), no_call=int((tc & (d == -1)).sum()),
                    skipped=int((tc & skipped).sum()), absent=int((tc & absent).sum()), fp=int((m & (t == 0) & carrier).sum()),
                    nonref=int(nonref.sum()), nonref_disc=int((nonref & (d != 2 * t)).sum()),
                    truth_ref_called=int((m & (t == 0) & called).sum()), unmatched_records=unmatched))
        print(f"  {tag} {eco} Chr{c} done (unmatched multi-allelic records: {unmatched})", flush=True)
    D = pd.DataFrame(rows)
    D.to_csv(f"{SCORES}/{tag}_{eco}.csv", index=False)
    g = D[(D.stage == "prod") & (D["filter"] == "baseline")].groupby("size_class", sort=False).sum(numeric_only=True)
    print(pd.DataFrame(dict(recall=g.recovered / g.truth_carriers, skipped=g.skipped / g.truth_carriers,
                            absent=g.absent / g.truth_carriers,
                            precision=g.recovered / (g.recovered + g.fp),
                            nRD=g.nonref_disc / g.nonref)).round(4).to_string())


if __name__ == "__main__":
    if sys.argv[1] == "prepare":
        for c in ([int(sys.argv[2])] if len(sys.argv) > 2 else range(1, 6)):
            prepare(c)
    else:
        score(*sys.argv[2:5])
