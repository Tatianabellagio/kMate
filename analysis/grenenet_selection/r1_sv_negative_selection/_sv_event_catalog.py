#!/usr/bin/env python
"""Catalog of SV EVENTS (`arch3_event_map.npz`, truvari collapse defaults) for the key-results notebook.

One row per insertion / deletion event with >= 1 carrier: position, size, genomic context and gene
(the project's location rule, `lib.locate`, on the event's first record: located by the two reference bases flanking
the variable segment, which both alleles share, written as flank_left / flank_right so later steps read them rather
than re-derive them; gene = the gene whose body or promoter holds the flank that gave the context), carriers (union
over alleles), call rate,
origin label, mean carrier bio1, n alleles merged, and -- for passing events (>= 2
carriers of the minor allele, called in >= 90% of founders; `passes`) -- the frequency in the GrENE-Net population at the start and in
the last generation of each garden (as `_sv_grenenet_sfs.py`). What an event carries (TE content, class) is not
here: see graffite/sv_repeat_class_events.csv and sv_event_gcargo.csv, keyed by the same `key`.

Env: kmate. Writes results/sv_adaptive/sv_event_catalog.csv, sv_event_catalog_p.npy (rows aligned).
"""
import os, sys
import numpy as np, pandas as pd
import scipy.sparse as sp
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import lib

OUT = lib.SV_ADAPTIVE           # the panel version's SV layer (KMATE_PANEL; arch3: results/sv_adaptive)
EF = f"{lib.FITNESS_DIR}/founder_site_dh.npz"


def main():
    FO = pd.read_csv(f"{OUT}/sv_origin_partition_founders.csv", dtype={"founder": str})
    GC = (FO.group == "cold").to_numpy(); GW = (FO.group == "warm").to_numpy(); B1 = FO.bio1.to_numpy(np.float64)
    N = len(FO)
    Z = np.load(EF, allow_pickle=True); assert np.array_equal(Z["founders"].astype(str), FO.founder.to_numpy())
    assert not set(Z["sites"].astype(int).tolist()) & lib.EXCLUDED_SITES, f"{EF} holds an excluded site (lib.EXCLUDED_SITES): rerun ecotype_fitness.py"
    H0 = Z["H0"] / Z["H0"].sum()
    HL = np.clip(Z["H0"][None, :] + Z["DH_rel"], 0, None); HL /= HL.sum(1, keepdims=True)
    Hall = np.vstack([H0[None, :], HL])
    EM = np.load(f"{OUT}/arch3_event_map.npz")
    rows, PP = [], []
    for C in lib.CHROMS:
        base = lib.var_pa_prefix(C)
        meta = np.load(f"{base}.meta.npz", allow_pickle=True)
        pos = meta["pos"].astype(np.int64); rl = meta["ref_len"].astype(np.int64); al = meta["alt_len"].astype(np.int64)
        vp = sp.load_npz(f"{base}.var_pa.npz").tocsc(); vc = sp.load_npz(f"{base}.var_called.npz").tocsc()
        rec, ev = EM[f"{C}_rec"], EM[f"{C}_bubble"]
        ue, li = np.unique(ev, return_inverse=True); li = li.ravel()
        M = sp.csr_matrix((np.ones(rec.size), (li, np.arange(rec.size))), shape=(ue.size, rec.size))
        UP = ((M @ (vp[:, rec] > 0).astype(np.float64).T.tocsr()) > 0).astype(np.float64).tocsr()
        UQ = ((M @ (vc[:, rec] > 0).astype(np.float64).T.tocsr()) > 0).astype(np.float64).tocsr()
        first = np.full(ue.size, -1, np.int64)
        for j in range(rec.size - 1, -1, -1):
            first[li[j]] = j
        fr = rec[first]
        n = np.asarray(UP.sum(1)).ravel(); k = np.asarray(UQ.sum(1)).ravel()
        nc = np.asarray(UP[:, GC].sum(1)).ravel(); nw = np.asarray(UP[:, GW].sum(1)).ravel()
        lo = pos[fr]                                               # the event's position (its first record)
        # location: an SV is a presence/absence polymorphism of a segment, located by the two reference bases just
        # outside its variable segment, which both alleles share (`lib.locate`). EVERY layer those bases touch is kept
        # too, not only the cascade winner, so the precedence rule can be checked on this event set.
        args = (np.full(fr.size, C, dtype=object), pos[fr], rl[fr], al[fr], meta["ref"][fr], meta["alt"][fr])
        LOC = lib.locate(*args)
        LYR = {f"L_{k}": v for k, v in lib.location_layers_touched(*args).items()}
        p = np.asarray(UP @ Hall.T) / np.maximum(np.asarray(UQ @ Hall.T), 1e-12)
        dl = al[fr] - rl[fr]
        rows.append(pd.DataFrame(dict(
            chrom=C, pos=lo, kind=np.where(dl > 0, "ins", "del"), size_bp=np.abs(dl), n_alleles=np.bincount(li),
            n_carriers=n.astype(int), n_called=k.astype(int), n_cold=nc.astype(int), n_warm=nw.astype(int),
            carrier_bio1=np.asarray(UP @ B1).ravel() / np.maximum(n, 1),
            context=LOC.location.to_numpy(), gene=LOC.gene.to_numpy(), key=[f"{C}|{r}" for r in fr],
            flank_left=LOC.lo.to_numpy(), flank_right=LOC.hi.to_numpy(), **LYR)))
        PP.append(p.astype(np.float32))
        print(f"[{C}] {ue.size:,} events", flush=True)
    D = pd.concat(rows, ignore_index=True); P = np.vstack(PP)
    # no sequence content here: TE content and class per event live in graffite/sv_repeat_class_events.csv
    # (_te_classify.py) and sv_event_gcargo.csv (_sv_gcargo_classes.py, which reads this catalog)
    D["origin"] = np.where((D.n_cold > 0) & (D.n_warm > 0), "shared",
                   np.where((D.n_cold >= 2) & (D.n_warm == 0), "cold-specific",
                    np.where((D.n_warm >= 2) & (D.n_cold == 0), "warm-specific", "other")))
    # >= 2 carriers of the MINOR allele among the called founders (2026-10-09; was >= 2 NON-Col-0 carriers, which let 21
    # events with a minor-allele count of 0 or 1 in) and called in >= 90% of founders. n_carriers stays the non-Col-0 count.
    D["passes"] = (np.minimum(D.n_carriers, D.n_called - D.n_carriers) >= 2) & (D.n_called >= 0.9 * N)
    keep = (D.n_carriers >= 1).to_numpy()
    D = D[keep].reset_index(drop=True); P = P[keep]
    D.to_csv(f"{OUT}/sv_event_catalog.csv", index=False); np.save(f"{OUT}/sv_event_catalog_p.npy", P)
    print(pd.crosstab(D[D.passes].kind, D[D.passes].context).to_string())
    print(f"[wrote] {OUT}/sv_event_catalog.csv ({len(D):,} events; {int(D.passes.sum()):,} pass the filter)")


if __name__ == "__main__":
    main()
