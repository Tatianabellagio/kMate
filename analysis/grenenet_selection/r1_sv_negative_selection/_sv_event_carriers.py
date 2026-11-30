#!/usr/bin/env python
"""ONE founder x event matrix of who carries each passing SV event's MINOR allele, and who is called at it -- the input
of every class burden table (`_sv_burden_class_build.py`), so no build re-derives carriers from the panel.

Events: Truvari events (`arch3_event_map.npz`), carriers = union over the event's alleles, called = called at any of
them; passing = called in >= 90% of founders with >= 2 carriers of the minor allele (checked equal to the catalog's `passes`).
Minor allele among the called founders: the non-Col-0 allele if its frequency is <= 0.5, else Col-0's (so for a
Col-0-minor event the "carriers" are the called founders WITHOUT the SV).
Rows = passing events in `sv_event_catalog.csv` order; columns = founders in `sv_origin_partition_founders.csv` order.
Env: kmate. Compute node. Writes results/sv_adaptive/sv_event_carriers.npz:
  key, kind, minor_nonref [events];  founder [founders];
  minor_{data,indices,indptr}, called_{data,indices,indptr}, shape  (CSR, events x founders, 0/1)
"""
import os, sys
import numpy as np, pandas as pd
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(HERE))
import lib

OUT = lib.SV_ADAPTIVE           # the panel version's SV layer (KMATE_PANEL; arch3: results/sv_adaptive)
SV_BP, CALL_MIN = 50, 0.9
# MIN_MAC (default 2, the passing set): MIN_MAC=1 also keeps private events (minor allele in one founder), call rate still
# >= 90%, for the exploratory private-SV burden test; written to sv_event_carriers_mac1.npz, the default file untouched.
MIN_CAR = int(os.environ.get("MIN_MAC", 2)); TAG = "" if MIN_CAR == 2 else f"_mac{MIN_CAR}"


def main():
    FO = pd.read_csv(f"{OUT}/sv_origin_partition_founders.csv", dtype={"founder": str}); N = len(FO)
    EM = np.load(f"{OUT}/arch3_event_map.npz")
    CAT = pd.read_csv(f"{OUT}/sv_event_catalog.csv", usecols=["key", "passes"]).set_index("key")
    KEYS, MNL, QFL, MNR = [], [], [], []
    for C in lib.CHROMS:
        base = lib.var_pa_prefix(C)
        meta = np.load(f"{base}.meta.npz", allow_pickle=True)
        dl = meta["alt_len"].astype(np.int64) - meta["ref_len"].astype(np.int64)
        vp = sp.load_npz(f"{base}.var_pa.npz").tocsc(); vc = sp.load_npz(f"{base}.var_called.npz").tocsc()
        rec2e = pd.Series(EM[f"{C}_bubble"], index=EM[f"{C}_rec"])
        for kind, m in (("ins", dl > SV_BP), ("del", -dl > SV_BP)):
            cols = np.where(m)[0]; e = rec2e.reindex(cols).to_numpy(); assert not np.isnan(e).any()
            ue, li = np.unique(e.astype(np.int64), return_inverse=True); li = li.ravel()
            M = sp.csr_matrix((np.ones(cols.size), (li, np.arange(cols.size))), shape=(ue.size, cols.size))
            Pf = ((M @ (vp[:, cols] > 0).astype(np.float64).T.tocsr()) > 0).astype(np.float64).tocsr()
            Qf = ((M @ (vc[:, cols] > 0).astype(np.float64).T.tocsr()) > 0).astype(np.float64).tocsr()
            c = np.asarray(Pf.sum(1)).ravel(); k = np.asarray(Qf.sum(1)).ravel()
            ok = (k >= CALL_MIN * N) & (np.minimum(c, k - c) >= MIN_CAR)
            first = np.full(ue.size, -1, np.int64)
            for j in range(cols.size - 1, -1, -1): first[li[j]] = j
            keys = np.array([f"{C}|{r}" for r in cols[first]])
            cat = CAT.reindex(keys)
            if not TAG: assert (cat.loc[c > 0, "passes"].astype(bool).to_numpy() == ok[c > 0]).all(), f"{C} {kind}: pass filter differs from the catalog"
            assert (Pf - Qf).max() <= 0
            mn = c <= k / 2
            Mn = (sp.diags(mn.astype(np.float64)) @ Pf + sp.diags((~mn).astype(np.float64)) @ (Qf - Pf)).tocsr()
            s = np.where(ok)[0]
            KEYS.append(np.column_stack([keys[s], np.full(s.size, kind)])); MNL.append(Mn[s]); QFL.append(Qf[s]); MNR.append(mn[s])
        print(f"[{C}] done", flush=True)
    K = np.vstack(KEYS); Mn = sp.vstack(MNL).tocsr(); Qf = sp.vstack(QFL).tocsr(); mnr = np.concatenate(MNR)
    order = pd.Series(np.arange(len(K)), index=K[:, 0])
    passing = CAT.index[CAT.passes.astype(bool)] if not TAG else CAT.index[CAT.index.isin(order.index)]   # catalog order
    assert set(passing) == set(order.index), "passing events differ from the catalog's"
    o = order.reindex(passing).to_numpy()
    Mn, Qf, K, mnr = Mn[o], Qf[o], K[o], mnr[o]
    assert (Mn - Qf).max() <= 0, "a minor-allele carrier that is not called"
    np.savez_compressed(f"{OUT}/sv_event_carriers{TAG}.npz", key=K[:, 0], kind=K[:, 1], minor_nonref=mnr, founder=FO.founder.to_numpy().astype(str),
                        minor_data=Mn.data.astype(np.int8), minor_indices=Mn.indices, minor_indptr=Mn.indptr,
                        called_data=Qf.data.astype(np.int8), called_indices=Qf.indices, called_indptr=Qf.indptr, shape=np.array(Mn.shape))
    print(f"wrote {OUT}/sv_event_carriers{TAG}.npz: {Mn.shape[0]:,} events x {Mn.shape[1]} founders "
          f"(minor allele = Col-0's for {100 * (~mnr).mean():.1f}%)")


if __name__ == "__main__":
    main()
