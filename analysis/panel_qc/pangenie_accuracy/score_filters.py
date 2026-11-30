#!/usr/bin/env python
"""Exact-matching benchmark counts under the downstream variant filters.

The analyses do not use every panel record: they filter on carriers (private variants out;
lib.COMMON_MAC = 12, MAF >= 5%) and on call rate across the 231 founders (>= 0.5, >= 0.9).
A record's carrier count and call rate are properties of the panel (panel_record_stats.py),
so each scored variant is kept or dropped by them exactly as the analyses would. Variants not in
the panel fail every tier except "all" and "none".

carriers tiers : all | non-private (>= 2) | common (12 <= carriers <= N-12, lib.COMMON_MAC)
call-rate tiers: none | >= 0.5 | >= 0.9
Per (size class, carriers tier, call-rate tier), production QC: truth_carriers, recovered, fp.

Panel version: env KMATE_PANEL (score_loo_arch3.py).
Out: filters{,_arch3v2}/<tag>_<ecotype>.csv
usage: score_filters.py <ecotype> <vcf> <tag>
env: kmate. ~4 min.
"""
import os
import pickle
import sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from score_loo_arch3 import CACHE, CLS, VSUF, pg_doses, prod_qc   # noqa: E402

OUT = f"{HERE}/filters{VSUF}"

N = 231
COMMON_MAC = 12


def tiers(n_car, n_cal, in_panel):
    mac = {"all": np.ones_like(in_panel), "non-private (>=2)": in_panel & (n_car >= 2),
           "common (MAC>=12)": in_panel & (n_car >= COMMON_MAC) & (n_car <= N - COMMON_MAC)}
    cr = {"none": np.ones_like(in_panel), ">=0.5": in_panel & (n_cal >= 0.5 * N),
          ">=0.9": in_panel & (n_cal >= 0.9 * N)}
    return mac, cr


def main(eco, vcf, tag):
    os.makedirs(OUT, exist_ok=True)
    rows = []
    for c in range(1, 6):
        with open(f"{CACHE}/chr{c}.pkl", "rb") as fh:
            K = pickle.load(fh)
        R = np.load(f"{CACHE}/records_chr{c}.npz")
        t = K["truth"][:, K["samples"].index(eco)]
        raw, gq, _ = pg_doses(c, vcf, K["amap"], len(K["cls"]))
        d = prod_qc(raw, gq)
        mac, cr = tiers(R["n_carriers"], R["n_called"], R["col"] >= 0)
        tc, rec, fp = (t == 1), (t == 1) & (d == 2), (t == 0) & (d == 2)
        for mn, mm in mac.items():
            for cn, cm in cr.items():
                keep = mm & cm
                for k, name in enumerate(CLS):
                    m = keep & (K["cls"] == k)
                    rows.append(dict(ecotype=eco, tag=tag, chrom=c, size_class=name, carriers=mn, call_rate=cn,
                                     truth_carriers=int((m & tc).sum()), recovered=int((m & rec).sum()),
                                     fp=int((m & fp).sum())))
        print(f"  {tag} {eco} Chr{c}", flush=True)
    pd.DataFrame(rows).to_csv(f"{OUT}/{tag}_{eco}.csv", index=False)


if __name__ == "__main__":
    main(*sys.argv[1:4])
