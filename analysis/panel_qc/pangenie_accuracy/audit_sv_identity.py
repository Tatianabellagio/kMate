#!/usr/bin/env python
"""Audit: are PanGenie's SV "errors" real, or near-identical alleles scored as different?

Atomic variants in the arch3 catalog are identified by their exact graph path. Two
insertions of the same element that differ by one internal SNP get different IDs, so a
founder carrying insertion A that PanGenie calls as near-identical insertion B is scored as
one miss + one false call -- although biologically it carries "that insertion". If most SV
errors are like that, the problem is SV representation (collapse near-identical alleles),
not genotyping.

For each founder (true leave-one-out calls, production QC) and each SV-class false call
(truth REF, PanGenie hom-alt), look in the same bubble for an SV the founder truly carries
(truth ALT, any class >50 bp) and classify the false call:
  near_identical  same type, length within 10%, k-mer (k=15) Jaccard of the variant
                  sequence >= 0.9    -> same SV biologically, different path
  similar         same type, length within 25%, Jaccard >= 0.5
  different_sv    founder carries an SV in the bubble, but not a similar one
  founder_ref     founder carries no SV in the bubble (pure false call)
The same is done for SV misses (truth ALT, PanGenie REF or called a different allele):
is there a PanGenie-called near-identical SV in the same bubble?

Then "biological" recall/precision: a near-identical substitution counts as correct.

Out: audit_sv_identity.csv (per founder x size class x category counts)
usage: audit_sv_identity.py <ecotype> [<ecotype> ...]
env: kmate. ~6 min per founder.
"""
from __future__ import annotations
import os
import pickle
import sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from score_loo_arch3 import ARCH3, CACHE, CLS, GQ_MIN, pg_doses, stream   # noqa: E402

PG = "/global/scratch/projects/fc_moilab/tbellg/kmate/panel/pangenie_genotyping/data/trueloo_genotyped"
K_MER = 15


def kmers(s: str) -> set:
    return {s[i:i + K_MER] for i in range(0, max(len(s) - K_MER + 1, 1))}


def sv_table(c: int, cls: np.ndarray):
    """for SV-class atomic variants: type, length change, variant sequence."""
    svi = set(np.where(cls >= 2)[0].tolist())
    info = {}
    for i, (vid, ref, alt) in enumerate(stream(["-f", "%INFO/ID\t%REF\t%ALT\n",
                                                f"{ARCH3}/chr{c}/chr{c}_135_annotated_biallelic.sorted.vcf.gz"])):
        if i in svi:
            typ = vid.split("-")[2]
            seq = alt[1:] if typ == "INS" else ref[1:] if typ == "DEL" else ref + "|" + alt
            info[i] = (typ, len(alt) - len(ref), seq)
    return info


def similar(a, b, tol, jmin) -> bool:
    (ta, la, sa), (tb, lb, sb) = a, b
    if ta != tb or la * lb <= 0 or abs(la - lb) > tol * max(abs(la), abs(lb)):
        return False
    ka, kb = kmers(sa), kmers(sb)
    return len(ka & kb) / max(len(ka | kb), 1) >= jmin


def audit(eco: str):
    rows = []
    for c in range(1, 6):
        with open(f"{CACHE}/chr{c}.pkl", "rb") as fh:
            K = pickle.load(fh)
        t = K["truth"][:, K["samples"].index(eco)]
        raw, gq, _ = pg_doses(c, f"{PG}/{eco}_genotyping.vcf.gz", K["amap"], len(K["cls"]))
        d = np.where(raw == 1, -1, raw); d = np.where((gq < GQ_MIN) & (d >= 0), -1, d)
        info = sv_table(c, K["cls"])
        rec_of = {}                                    # atomic -> bubble members
        for rec in K["amap"].values():
            mem = np.unique(np.concatenate(list(rec.values())))
            for v in mem:
                rec_of[int(v)] = mem
        sv = K["cls"] >= 2
        fp = np.where(sv & (t == 0) & (d == 2))[0]
        fn = np.where(sv & (t == 1) & (d >= 0) & (d != 2))[0]   # genotyped, but not called
        for kind, idxs, partner in (("false_call", fp, lambda m: m[(t[m] == 1) & sv[m]]),
                                    ("miss", fn, lambda m: m[(d[m] == 2) & sv[m]])):
            for v in idxs:
                mem = rec_of.get(int(v), np.array([v]))
                cand = [int(x) for x in partner(mem) if int(x) != int(v) and int(x) in info]
                if not cand:
                    cat = "founder_ref" if kind == "false_call" else "no_called_sv"
                elif any(similar(info[int(v)], info[x], 0.10, 0.9) for x in cand):
                    cat = "near_identical"
                elif any(similar(info[int(v)], info[x], 0.25, 0.5) for x in cand):
                    cat = "similar"
                else:
                    cat = "different_sv"
                rows.append(dict(ecotype=eco, chrom=c, size_class=CLS[K["cls"][v]], kind=kind, cat=cat))
        # denominators for biological recall / precision
        for k in (2, 3, 4):
            m = K["cls"] == k
            rows.append(dict(ecotype=eco, chrom=c, size_class=CLS[k], kind="truth_carriers", cat="all",
                             n=int((m & (t == 1)).sum())))
            rows.append(dict(ecotype=eco, chrom=c, size_class=CLS[k], kind="recovered", cat="all",
                             n=int((m & (t == 1) & (d == 2)).sum())))
        print(f"  {eco} Chr{c}", flush=True)
    D = pd.DataFrame(rows)
    D["n"] = D["n"].fillna(1).astype(int) if "n" in D else 1
    return D.groupby(["ecotype", "size_class", "kind", "cat"], as_index=False).n.sum()


if __name__ == "__main__":
    out = pd.concat([audit(e) for e in sys.argv[1:]], ignore_index=True)
    path = f"{HERE}/audit_sv_identity.csv"
    if os.path.exists(path):
        old = pd.read_csv(path, dtype={"ecotype": str})
        out = pd.concat([old[~old.ecotype.isin(out.ecotype)], out], ignore_index=True)
    out.to_csv(path, index=False)
    print(out.pivot_table(index=["size_class", "kind"], columns="cat", values="n", aggfunc="sum").fillna(0).astype(int))
