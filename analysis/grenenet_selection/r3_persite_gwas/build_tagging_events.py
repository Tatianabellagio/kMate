#!/usr/bin/env python
"""build_tagging_events.py -- how well SNPs tag each SV EVENT of the founder panel (the paper's SV unit).

Same method as `build_tagging_masked.py` (pairwise-complete r2, best SNP within +-50 kb, candidate SNPs MAC >= 2,
at least int(0.5 x founders) jointly called; its functions are imported), but the anchor is a Truvari event
(`lib.SV_ADAPTIVE/arch3_event_map.npz`, every SV record = |alt_len - ref_len| > 50 belongs to one event):
  anchor dose  = founder carries ANY member allele          (union)
  anchor call  = founder is called at ANY member allele     (union)
  anchor pos / size = the event's most-carried member allele (ties: lowest record index)
Anchors: events with MAC >= 2 (MAC = min(ac, an - ac) on the union vectors); stricter filters are applied in the
notebook (ac, an, maf are stored). With all founders, ac / an are asserted equal to the master event table's
n_carriers / n_called (`sv_event_catalog.csv`, joined on its `key` = ChrN|<first record of the event>), and `key`
is stored, so the output joins to the catalogue exactly. Both SNP sources in one run (--modes):
  panel      the panel's SNP records with MAC >= 2 (call-masked; --snp-min-callrate adds a call-rate floor)
  shortread  GrENE-net phase-1 short-read SNPs (0/1/2, fully called; panel-independent), MAC >= 2
Panel version: KMATE_PANEL (lib.py). Writes `results/sv_snp_ld_v2{lib.VSUF}/tagging_svevent_{panel,shortread}
[_snpcr90][_lr78]_ChrN.npz`: chrom, pos, key, size, ac, an, maf, best_r2 (NaN = untestable), best_snp_pos,
n_snp_window, n_alleles, rep_col (panel column of the representative record: the join key to the GEA units).
Usage (kmate env, compute node; all runs: `_submit_tagging.sh`):  python build_tagging_events.py --chrom Chr1
"""
import argparse, os, sys, time
import numpy as np, pandas as pd, scipy.sparse as sp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(HERE))
import build_tagging_masked as btm
import lib

SA = lib.SV_ADAPTIVE           # the panel version's SV event layer (arch3: results/sv_adaptive)


def main():
    ap = argparse.ArgumentParser()
    btm.common_args(ap)
    ap.add_argument("--modes", default="panel,shortread")
    a = ap.parse_args(); t0 = time.time(); Cn = a.chrom

    G, C, pos, rl, al, founders_all = btm._load_panel(Cn)
    G, C, founders, fsfx = btm.subset_founders(G, C, founders_all, a.founder_list)
    cls, size = btm.classify(rl, al)
    ac_rec = G.sum(0)
    # ---- SV events: union over member alleles
    EM = np.load(f"{SA}/arch3_event_map.npz")
    cols = EM[f"{Cn}_rec"]; evid = EM[f"{Cn}_bubble"]
    assert np.array_equal(cols, np.where(cls == "SV")[0]), "event map: not exactly the SV records, in record order"
    n_ev = int(evid.max()) + 1
    Mm = sp.csr_matrix((np.ones(evid.size, np.float32), (np.arange(evid.size), evid)), shape=(evid.size, n_ev))
    EvP = (np.asarray((Mm.T @ G[:, cols].T).T) > 0).astype(np.float32)          # [F x n_ev]
    EvC = (np.asarray((Mm.T @ C[:, cols].T).T) > 0).astype(np.float32)
    order = np.lexsort((np.arange(cols.size), -ac_rec[cols], evid))
    first = order[np.r_[True, np.diff(evid[order]) != 0]]; assert first.size == n_ev
    rep = cols[first]
    ev_pos = pos[rep]; ev_size = size[rep]
    ev_ac = EvP.sum(0); ev_an = EvC.sum(0); ev_mac = np.minimum(ev_ac, ev_an - ev_ac)
    ev_maf = np.where(ev_an > 0, ev_mac / np.maximum(ev_an, 1), 0.0)
    keep_ev = np.where(ev_mac >= a.mac_floor)[0]
    first_rec = np.full(n_ev, np.iinfo(np.int64).max); np.minimum.at(first_rec, evid, cols)
    ev_key = np.array([f"{Cn}|{r}" for r in first_rec[keep_ev]])
    if not a.founder_list:      # the event union must equal the master event table's
        CAT = pd.read_csv(f"{SA}/sv_event_catalog.csv", usecols=["key", "n_carriers", "n_called"]).set_index("key")
        cat = CAT.reindex(ev_key)
        assert cat.notna().all().all(), f"{Cn}: anchors missing from sv_event_catalog.csv"
        assert (cat.n_carriers.to_numpy() == ev_ac[keep_ev]).all() and (cat.n_called.to_numpy() == ev_an[keep_ev]).all(), \
            f"{Cn}: event carriers / called differ from sv_event_catalog.csv"
    print(f"[load] {Cn}: {pos.size:,} records, {cols.size:,} SV records -> {n_ev:,} events, {keep_ev.size:,} with "
          f"MAC>={a.mac_floor} ({time.time()-t0:.0f}s)", file=sys.stderr, flush=True)
    apos = ev_pos[keep_ev]; Adose = EvP[:, keep_ev]; Acall = EvC[:, keep_ev]

    for mode in a.modes.split(","):
        t1 = time.time()
        snp_pos, S, Sc, rows, n_shared = btm.candidate_snps(mode, Cn, G, C, pos, cls, founders, a.mac_floor,
                                                            a.snp_min_callrate)
        best, bpos, nwin = btm.best_tags(apos, Adose[rows], Acall[rows], snp_pos, S, Sc,
                                         int(a.min_pair_frac * n_shared), a.window_bp)
        out = btm.out_path(a, "svevent", mode, fsfx)
        np.savez(out, chrom=np.array([Cn] * keep_ev.size), pos=apos, key=ev_key, size=ev_size[keep_ev], ac=ev_ac[keep_ev],
                 an=ev_an[keep_ev], maf=ev_maf[keep_ev], best_r2=best, best_snp_pos=bpos, n_snp_window=nwin,
                 n_alleles=np.bincount(evid, minlength=n_ev)[keep_ev], rep_col=rep[keep_ev])
        fin = np.isfinite(best)
        print(f"[done] svevent/{mode} {Cn}: {keep_ev.size:,} anchors, {fin.sum():,} testable, r2>0.95: "
              f"{100*(best[fin] > 0.95).mean():.1f}% ({time.time()-t1:.0f}s) -> {out}", flush=True)


if __name__ == "__main__":
    main()
