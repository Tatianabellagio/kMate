#!/usr/bin/env python
"""Motif (FIMO) turnover over EVERY member allele of an SV event, merged -> results{lib.VSUF}/tfbs/<SYM>_{hits,turnover}.csv (tfbs_turnover.OUT, KMATE_PANEL).

An SV event groups several panel records at one position; they share the REF span and differ in the ALT sequence. The
per-candidate scan (tfbs_turnover.run_one) reads one allele. Here run_one is called once per member allele and the motif
sites that differ between REF and ALT are merged: one row per (motif, strand, reference start, spans variant, inside
the ALT allele, effect), with `n_alleles` = how many member alleles show it. The evidence sheets read these files as
before. The representative-only files are kept as <SYM>_{hits,turnover}.rep.csv.
(DAP-seq needs no union: it reads binding on the REFERENCE footprint, which every member shares.)

Usage: PY tfbs_event_union.py SYM [SYM ...]   (default: every multi-record event in top_candidates/top_top_candidates)
env: kmate, with the meme env's fimo on PATH. Compute node, ~1 min per allele.
"""
import os, sys, glob, json, shutil, collections
import numpy as np, pandas as pd, pysam
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..")); sys.path.insert(0, HERE)
import lib
import tfbs_turnover as TF

UNITS = np.load(f"{lib.SV_ADAPTIVE}/nonsnp_event_units.npz", allow_pickle=True)   # the panel version's events (KMATE_PANEL)
IDX = np.load(f"{lib.AF_STORE}/index_nonsnp.npz", allow_pickle=True)
TOPTOP = f"{lib.DOSSIER_TOP}/top_top_candidates"
R = collections.namedtuple("R", "symbol target_gene chrom pos ref_len alt_len ftier set")


def members(unit):
    return UNITS["indices"][UNITS["indptr"][unit]:UNITS["indptr"][unit + 1]]


def member_alleles(c):
    """(REF, ALT) sequence of every panel record whose (pos, ref_len, alt_len) is a member key of the event."""
    keys = {(int(IDX["pos"][m]), int(IDX["ref_len"][m]), int(IDX["alt_len"][m])) for m in members(c["unit"])}
    vf = pysam.VariantFile(lib.panel_vcf(c["chrom"]))                 # the panel version's VCF
    out = []
    for p in sorted({k[0] for k in keys}):
        for rec in vf.fetch(c["chrom"], p - 1, p):
            if rec.pos != p: continue
            out += [(p, rec.ref.upper(), a.upper()) for a in rec.alts or () if (p, len(rec.ref), len(a)) in keys]
    return out


def union(c):
    sym, out = c["sym"], TF.OUT
    alleles = member_alleles(c)
    if len(members(c["unit"])) < 2:
        print(f"{sym}: single-record candidate, left as is"); return
    fa = pysam.FastaFile(TF.REF_FA); H, T = [], []
    for i, (pos, ref_a, alt_a) in enumerate(alleles):
        tag = f"{sym}__allele{i}"
        if TF.run_one(R(tag, c["gene"], c["chrom"], pos, len(ref_a), len(alt_a), "", "event_union"), 400, 1e-4, TF.FIMO, fa,
                      alleles=(ref_a, alt_a)) is None:
            raise SystemExit(f"{sym}: allele {i} could not be scanned")
        for kind, acc in (("hits", H), ("turnover", T)):
            f = f"{out}/{tag}_{kind}.csv"
            if os.path.exists(f):
                acc.append(pd.read_csv(f).assign(allele=i, alt_len=len(alt_a))); os.remove(f)
    for kind in ("hits", "turnover"):                      # keep the representative-only result once
        f = f"{out}/{sym}_{kind}.csv"
        if os.path.exists(f) and not os.path.exists(f"{out}/{sym}_{kind}.rep.csv"): shutil.copy2(f, f"{out}/{sym}_{kind}.rep.csv")
    Hu = pd.concat(H, ignore_index=True).assign(symbol=sym)
    Hu.to_csv(f"{out}/{sym}_hits.csv", index=False)
    key = ["motif", "strand", "gstart", "span_variant", "in_alt_allele", "effect"]
    Tu = pd.concat(T, ignore_index=True) if T else pd.DataFrame(columns=key)
    if len(Tu):
        Tu = (Tu.sort_values("best_q").groupby(key, as_index=False)
              .agg(family=("family", "first"), ref_score=("ref_score", "max"), alt_score=("alt_score", "max"),
                   best_q=("best_q", "min"), n_alleles=("allele", "nunique"))
              .assign(symbol=sym, gene=c["gene"]).sort_values(["gstart", "motif"]))
    Tu.to_csv(f"{out}/{sym}_turnover.csv", index=False)
    rep = pd.read_csv(f"{out}/{sym}_turnover.rep.csv") if os.path.exists(f"{out}/{sym}_turnover.rep.csv") else pd.DataFrame(columns=["effect"])
    n = lambda d, e: int((d.effect == e).sum()) if len(d) else 0
    print(f"{sym}: {len(alleles)} member alleles | representative LOST {n(rep, 'LOST')} GAINED {n(rep, 'GAINED')} "
          f"-> union LOST {n(Tu, 'LOST')} GAINED {n(Tu, 'GAINED')}")


if __name__ == "__main__":
    folders = [d for d in sorted(glob.glob(f"{TOPTOP}/*/") + glob.glob(f"{TOPTOP}/*/*/")) if os.path.exists(f"{d}candidate.json")]
    C = {json.load(open(f"{d}candidate.json"))["sym"]: json.load(open(f"{d}candidate.json")) for d in folders}
    syms = sys.argv[1:] or [s for s, c in C.items() if len(members(c["unit"])) > 1]
    for s in syms: union(C[s])
