#!/usr/bin/env python
"""Production panel record counts by size class (lib.py convention), from the var_pa meta.

SNP = 1/1 bp; SV = |alt_len - ref_len| > 50 bp, split 50-500 / 500-5k / >5k; the rest is
"small" (indels <= 50 bp and MNPs). Counted for all records (filter=none) and for those the
analyses keep (filter=baseline: >= 2 carriers, call rate >= 50%).
Out: panel_class_counts.csv. env: kmate, ~1 min.
"""
import os
import numpy as np
import pandas as pd
import scipy.sparse as sp

A = "/global/scratch/projects/fc_moilab/tbellg/kmate/panel/arch3"
rows = []
for c in range(1, 6):
    base = f"{A}/chr{c}/var_pa_231_arch3_chr{c}"
    m = np.load(f"{base}.meta.npz", allow_pickle=True)
    rl, al = m["ref_len"], m["alt_len"]
    vp = sp.load_npz(f"{base}.var_pa.npz").tocsc(); vc = sp.load_npz(f"{base}.var_called.npz").tocsc()
    keep = (np.asarray((vp > 0).sum(0)).ravel() >= 2) & (np.asarray((vc > 0).sum(0)).ravel() >= 0.5 * vp.shape[0])
    d = np.abs(al - rl)
    cls = np.select([(rl == 1) & (al == 1), d <= 50, d <= 500, d <= 5000],
                    ["SNP", "small", "sv_50_500", "sv_500_5k"], "sv_5k")
    for fl, sel in (("none", np.ones(len(cls), bool)), ("baseline", keep)):
        rows += [dict(filter=fl, chrom=f"Chr{c}", size_class=k, n=int(v))
                 for k, v in zip(*np.unique(cls[sel], return_counts=True))]
D = pd.DataFrame(rows)
D.to_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)), "panel_class_counts.csv"), index=False)
print(D.groupby(["filter", "size_class"]).n.sum().to_string())
