#!/usr/bin/env python
"""Panel carrier count and call rate for every catalog variant and every SV event.

The downstream analyses filter records on the 231-founder panel: every analysis keeps >= 2
carriers and call rate >= 0.5 (the benchmark's "baseline"); some are stricter (MAC >= 12 and
<= N-12, call rate >= 0.9; lib.founder_record_keep). Those are properties of the record, not of any one founder, so they are
computed once here and joined onto the benchmark calls to ask how the filters change
precision / recall.

  records_chr{c}.npz (in _cache_<panel>/): per catalog atomic variant (score_loo_arch3 order):
      col (panel var_pa column, -1 = not in the segregating panel), n_carriers, n_called
  event_stats{,_arch3v2}.csv: per (map, chrom, event): union carriers (founder carries any
      allele of the event) and union called (called at any allele) -- the definition of
      r1_sv_negative_selection/_build_event_units.py

Panel version: env KMATE_PANEL (score_loo_arch3.py); records from panel/<panel>/, events from
the panel's sv_adaptive{,_arch3v2}/arch3_event_map.npz. Catalogue variants join panel records on
(POS, REF, ALT).
env: kmate. ~10 min.
"""
import os
import sys
import numpy as np
import pandas as pd
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from score_loo_arch3 import ARCH3, CACHE, VSUF, crc, stream, var_pa_prefix   # noqa: E402
from score_events import EVDIR, MAPS                                    # noqa: E402


def main():
    ev_rows = []
    for c in range(1, 6):
        base = var_pa_prefix(c)
        meta = np.load(f"{base}.meta.npz", allow_pickle=True)
        vp = (sp.load_npz(f"{base}.var_pa.npz").tocsc() > 0).astype(np.int8)
        vc = (sp.load_npz(f"{base}.var_called.npz").tocsc() > 0).astype(np.int8)
        ncar = np.asarray(vp.sum(0)).ravel(); ncal = np.asarray(vc.sum(0)).ravel()
        colof = {(int(p), crc(r), crc(a)): i for i, (p, r, a) in enumerate(zip(meta["pos"], meta["ref"], meta["alt"]))}
        assert len(colof) == len(meta["pos"]), "panel record keys (pos, REF, ALT) are not unique"
        cols = np.array([colof.get((int(p), crc(r), crc(a)), -1) for p, r, a in
                         stream(["-f", "%POS\t%REF\t%ALT\n",
                                 f"{ARCH3}/chr{c}/chr{c}_135_annotated_biallelic.sorted.vcf.gz"])], dtype=np.int64)
        ok = cols >= 0
        np.savez_compressed(f"{CACHE}/records_chr{c}.npz", col=cols,
                            n_carriers=np.where(ok, ncar[np.clip(cols, 0, None)], 0),
                            n_called=np.where(ok, ncal[np.clip(cols, 0, None)], 0))
        print(f"Chr{c}: {ok.sum():,} of {len(cols):,} catalog variants are panel records "
              f"({len(ncar):,} records)", flush=True)
        for name, f in MAPS.items():
            M = np.load(f"{EVDIR}/{f}")
            rec, evc = M[f"Chr{c}_rec"], M[f"Chr{c}_bubble"]
            codes, inv = np.unique(evc, return_inverse=True)
            A = sp.csr_matrix((np.ones(len(rec), np.int8), (rec, inv)), shape=(vp.shape[1], len(codes)))
            car = np.asarray(((vp @ A) > 0).sum(0)).ravel()          # founders carrying any allele
            cal = np.asarray(((vc @ A) > 0).sum(0)).ravel()          # founders called at any allele
            ev_rows.append(pd.DataFrame(dict(map=name, chrom=c, event=codes, n_carriers=car, n_called=cal)))
    pd.concat(ev_rows).to_csv(f"{HERE}/event_stats{VSUF}.csv", index=False)
    print(f"wrote {CACHE}/records_chr*.npz and event_stats{VSUF}.csv")


if __name__ == "__main__":
    main()
