#!/usr/bin/env python
"""Exact-matching benchmark counts split by variant frequency (ultra-rare / rare / common).

Frequency = the variant's minor-allele carrier count among the 231 founders of the panel
(panel_record_stats.py; folded: min(carriers, called - carriers)), i.e. how common it is in
the data the analyses use. Strata: ultra-rare <= 4 carriers (< ~2%), rare 5-11 (2-5%),
common >= 12 (lib.COMMON_MAC, MAF >= 5%). Variants outside the panel have no
frequency and are left out of every stratum. SVs are stratified per event in the notebook
(from events/ + event_stats.csv); the SV rows here are per atomic record and are not plotted.

Per (size class, frequency stratum, filter in {none, baseline}), production QC:
truth_carriers, recovered, fp -- enough for recall and precision.

Panel version: env KMATE_PANEL (score_loo_arch3.py).
Out: freq{,_arch3v2}/<tag>_<ecotype>.csv
usage: score_freq.py <ecotype> <vcf> <tag>
env: kmate. ~4 min.
"""
import os
import pickle
import sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from score_loo_arch3 import CACHE, CLS, VSUF, filter_masks, pg_doses, prod_qc   # noqa: E402

OUT = f"{HERE}/freq{VSUF}"

STRATA = (("ultra-rare", 0, 4), ("rare", 5, 11), ("common", 12, 10**6))


def main(eco, vcf, tag):
    os.makedirs(OUT, exist_ok=True)
    rows = []
    for c in range(1, 6):
        with open(f"{CACHE}/chr{c}.pkl", "rb") as fh:
            K = pickle.load(fh)
        R = np.load(f"{CACHE}/records_chr{c}.npz")
        inp = R["col"] >= 0
        minor = np.minimum(R["n_carriers"], R["n_called"] - R["n_carriers"])
        t = K["truth"][:, K["samples"].index(eco)]
        raw, gq, _ = pg_doses(c, vcf, K["amap"], len(K["cls"]))
        d = prod_qc(raw, gq)
        FM = filter_masks(c)
        tc, rec, fp = (t == 1), (t == 1) & (d == 2), (t == 0) & (d == 2)
        for fl in ("none", "baseline"):
            for sname, lo, hi in STRATA:
                fm = FM[fl] & inp & (minor >= lo) & (minor <= hi)
                for k, name in enumerate(CLS):
                    m = fm & (K["cls"] == k)
                    rows.append(dict(ecotype=eco, tag=tag, chrom=c, filter=fl, stratum=sname, size_class=name,
                                     truth_carriers=int((m & tc).sum()), recovered=int((m & rec).sum()),
                                     fp=int((m & fp).sum())))
        print(f"  {tag} {eco} Chr{c}", flush=True)
    pd.DataFrame(rows).to_csv(f"{OUT}/{tag}_{eco}.csv", index=False)


if __name__ == "__main__":
    main(*sys.argv[1:4])
