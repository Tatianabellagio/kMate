#!/usr/bin/env python
"""Founder x SV-event presence matrix: which founders carry each SV segment.

An SV is a presence/absence polymorphism of a segment. A founder carries the PRESENCE allele of an insertion if it
carries the insertion (the non-Col-0 allele), and of a deletion if it is called there and does not carry the deletion
(the Col-0 allele). Events are the Truvari events of `arch3_event_map.npz`, carriers and calls the union over the
event's alleles, key = the event's first record -- the same construction as `_sv_event_polarity.presence_carriers`,
kept here as whole matrices instead of per-event counts.

Used by the insertion-cargo notebook (section 6.3): each founder's TE-family composition over the SV segments it
carries, against its home temperature.

Writes results/sv_adaptive/sv_founder_presence.npz:
  keys      event keys (rows), as in sv_event_catalog.csv
  founders  founder ids (columns), panel order
  P_*       CSR events x founders, 1 = founder carries the presence allele
  Q_*       CSR events x founders, 1 = founder called at the event
Env: kmate, compute node (~5 min, reads the full var_pa / var_called matrices).
"""
import os, sys
import numpy as np, pandas as pd
import scipy.sparse as sp

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import lib

HERE = os.path.dirname(os.path.abspath(__file__))
SA = f"{HERE}/results/sv_adaptive"


def main():
    EM = np.load(f"{SA}/arch3_event_map.npz")
    want = set(pd.read_csv(f"{SA}/sv_event_catalog.csv", usecols=["key"]).key)
    keys, Ps, Qs, founders = [], [], [], None
    for C in lib.CHROMS:
        base = f"{lib.PROJ}/panel/arch3/{C.lower()}/var_pa_231_arch3_{C.lower()}"
        meta = np.load(f"{base}.meta.npz", allow_pickle=True)
        f_ = [str(x) for x in meta["founders"]]
        assert founders is None or f_ == founders; founders = f_
        dl = meta["alt_len"].astype(np.int64) - meta["ref_len"].astype(np.int64)
        vp = sp.load_npz(f"{base}.var_pa.npz").tocsc(); vc = sp.load_npz(f"{base}.var_called.npz").tocsc()
        rec2e = pd.Series(EM[f"{C}_bubble"], index=EM[f"{C}_rec"])
        for kind, m in (("ins", dl > 50), ("del", -dl > 50)):
            cols = np.where(m)[0]; e = rec2e.reindex(cols).to_numpy()
            ue, li = np.unique(e.astype(np.int64), return_inverse=True); li = li.ravel()
            first = np.full(ue.size, -1, np.int64)
            for j in range(cols.size - 1, -1, -1):
                first[li[j]] = j
            ek = np.array([f"{C}|{r}" for r in cols[first]]); sel = np.flatnonzero(np.isin(ek, list(want)))
            M = sp.csr_matrix((np.ones(cols.size), (li, np.arange(cols.size))), shape=(ue.size, cols.size))[sel]
            Pf = ((M @ (vp[:, cols] > 0).astype(np.float64).T.tocsr()) > 0).astype(np.int8)
            Qf = ((M @ (vc[:, cols] > 0).astype(np.float64).T.tocsr()) > 0).astype(np.int8)
            Pr = Pf if kind == "ins" else (Qf - Pf)                    # carriers of the presence allele
            Pr = sp.csr_matrix(Pr); Pr.eliminate_zeros()
            assert Pr.min() >= 0
            keys.append(ek[sel]); Ps.append(Pr); Qs.append(sp.csr_matrix(Qf))
        print(f"[{C}] done", flush=True)
    K = np.concatenate(keys); P = sp.vstack(Ps).tocsr(); Q = sp.vstack(Qs).tocsr()
    assert len(set(K)) == len(K) == len(want), (len(K), len(want))
    # cross-check against the per-event counts already written by _sv_event_polarity.py
    pol = pd.read_csv(f"{SA}/sv_event_polarity.csv", usecols=["key", "presence_n", "n_called"]).set_index("key").reindex(K)
    assert (np.asarray(P.sum(1)).ravel() == pol.presence_n.to_numpy()).all(), "presence counts disagree with sv_event_polarity.csv"
    assert (np.asarray(Q.sum(1)).ravel() == pol.n_called.to_numpy()).all(), "call counts disagree with sv_event_polarity.csv"
    out = f"{SA}/sv_founder_presence.npz"
    np.savez_compressed(out, keys=K, founders=np.array(founders),
                        P_data=P.data, P_indices=P.indices, P_indptr=P.indptr, P_shape=P.shape,
                        Q_data=Q.data, Q_indices=Q.indices, Q_indptr=Q.indptr, Q_shape=Q.shape)
    print(f"[saved] {out}: {P.shape[0]:,} events x {P.shape[1]} founders; presence entries {P.nnz:,}; "
          f"checked against sv_event_polarity.csv (presence_n, n_called)")


if __name__ == "__main__":
    main()
