#!/usr/bin/env python
"""Do PanGenie's false calls survive any filter we could add? (true leave-one-out calls)

For each atomic variant PanGenie calls hom-alt in a founder (het masked; ALL GQ values kept,
so the production GQ>=20 and any other threshold can be applied from the gq column),
compared with the founder's own assembly:
  - GQ of the record, and UK (unique k-mers in the bubble; PanGenie writes no per-allele AK
    in these VCFs). Calls are taken as production/score_loo_arch3 except for the GQ mask (applied
    downstream from the gq column): atomic dose from the GT alleles' paths, het (dose 1) masked per
    variant; atomic variants whose truth is missing are left out
  - context: does the founder carry some OTHER atomic variant in the same bubble
    ("substitution": its own allele missing from / not called in the graph, a neighbour's
    called instead) or is the founder REF across the whole bubble ("pure" false call)
Writes per-variant rows for called variants so thresholds can be explored:
  false_calls/<ecotype>.csv.gz : size_class, truth (0/1), gq, uk, bubble_nonref, baseline
    (baseline = the panel record passes the analyses' filter: >= 2 carriers, call rate >= 50%)

Panel version: env KMATE_PANEL (score_loo_arch3.py); out: false_calls{,_arch3v2}/.
usage: false_call_diagnostics.py <ecotype> <vcf>
env: kmate. ~5 min per founder.
"""
from __future__ import annotations
import os
import pickle
import sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from score_loo_arch3 import CACHE, CLS, VSUF, crc, filter_masks, stream   # noqa: E402

OUT = f"{HERE}/false_calls{VSUF}"


def main(eco: str, vcf: str):
    os.makedirs(OUT, exist_ok=True)
    out = []
    for c in range(1, 6):
        with open(f"{CACHE}/chr{c}.pkl", "rb") as fh:
            K = pickle.load(fh)
        t = K["truth"][:, K["samples"].index(eco)]
        base = filter_masks(c)["baseline"]
        for pos, ref, alt, uk, gt, q in stream(
                ["-r", f"Chr{c}", "-f", "%POS\t%REF\t%ALT\t%INFO/UK\t[%GT]\t[%GQ]\n", vcf]):
            al = gt.replace("|", "/").split("/")
            gq = int(q) if q not in (".", "") else -1
            if "." in al:
                continue                    # GQ is NOT filtered here: rows carry gq, so any threshold
                                            # (incl. below production's 20) can be applied downstream
            rec = K["amap"][(int(pos), crc(ref))]
            paths = [np.zeros(0, dtype=np.int32)] + [rec[(crc(a), len(a))] for a in alt.split(",")]
            allv = np.unique(np.concatenate(paths[1:]))
            dose = sum(np.isin(allv, paths[int(a)]).astype(np.int8) for a in al)
            called = allv[dose == 2]                        # het -> missing per atomic variant, as
            if not len(called):                             # production (arch3 A2) and score_loo_arch3
                continue
            full = np.unique(np.concatenate(list(rec.values())))   # whole bubble, full graph
            bubble_nonref = bool((t[full] == 1).any())
            tt = t[called]
            ok = tt >= 0
            out.append(pd.DataFrame(dict(size_class=K["cls"][called][ok], truth=tt[ok], gq=gq,
                                         uk=int(uk) if uk not in (".", "") else -1,
                                         bubble_nonref=bubble_nonref, baseline=base[called][ok])))
        print(f"  {eco} Chr{c}", flush=True)
    D = pd.concat(out, ignore_index=True)
    D["size_class"] = np.array(CLS)[D.size_class.values]
    D.to_csv(f"{OUT}/{eco}.csv.gz", index=False)
    fc = D[D.truth == 0]
    print(pd.DataFrame(dict(calls=D.groupby("size_class").size(),
                            false=fc.groupby("size_class").size(),
                            false_in_nonref_bubble=fc.groupby("size_class").bubble_nonref.mean()))
          .reindex(CLS).round(3).to_string())


if __name__ == "__main__":
    main(*sys.argv[1:3])
