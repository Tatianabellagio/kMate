#!/usr/bin/env python
"""Panel missingness on EVENTS (not records), before and after the call-rate / carrier filter.

Units: SNP records and short-indel (|dlen| <= 50) records -- one unit each -- plus SV EVENTS
(`arch3_event_map.npz`, Truvari collapse defaults; |dlen| > 50). For an event, a founder is CALLED if it is
called at ANY member allele and a CARRIER if it carries ANY member (same union rule as
`r1_sv_negative_selection/_build_event_units.py`).

Sets:  all      every unit (before any filter)
       cr90     >= 2 carriers and called in >= 90% of founders  (the established filter of
                `_sv_event_catalog.py` / `_sv_burden_build.py`)
       cr50     >= 2 carriers and called in >= 50% of founders  (the `_cr50` sensitivity variant)
Writes qc/results/panel_missing_events.npz:
  miss_{set}_{class}   per-unit number of founders (of 231) not called         (int16)
  fcalled_{set}        per-founder number of units called                       (int64, 231)
  nunits_{set}         number of units
  founders, is_longread
Env: kmate, compute node.
"""
import os, sys, time
import numpy as np, scipy.sparse as sp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import lib

SETS = {"all": (0, 0.0), "cr90": (2, 0.9), "cr50": (2, 0.5)}
SA = f"{lib.GEA}/r1_sv_negative_selection/results/sv_adaptive"
NF = 231
# long-read = the 78 founders genotyped from their own assemblies (samples of the cactus side of the panel). NOT
# cactus_80_ecotypes.txt: 5772 (Set-1) and 9947 (Ped-0) have assemblies but are PanGenie-genotyped in the panel.
LR = set(l.strip() for l in open(f"{lib.GEA}/r3_persite_gwas/results/sv_snp_ld_v2/longread_founders_78.txt") if l.strip())
assert len(LR) == 78, len(LR)
BM = np.load(f"{SA}/arch3_bubble_map.npz"); EM = np.load(f"{SA}/arch3_event_map.npz")

miss = {(s, c): [] for s in SETS for c in ("SNP", "indel", "SV")}
fcalled = {s: np.zeros(NF, np.int64) for s in SETS}
nunits = {s: {c: 0 for c in ("SNP", "indel", "SV")} for s in SETS}
founders = None


def restrict(z, cols, N):
    """CSR (founders x records) npz -> founders x len(cols) CSR, keeping only the columns in `cols`."""
    remap = np.full(N, -1, np.int64); remap[cols] = np.arange(cols.size)
    ip, ix = z["indptr"], z["indices"]
    rows = np.repeat(np.arange(NF), np.diff(ip))
    m = remap[ix] >= 0
    return sp.csr_matrix((np.ones(int(m.sum()), np.int8), (rows[m], remap[ix[m]])), shape=(NF, cols.size))


def founder_called(zc_ip, zc_ix, keep):
    out = np.zeros(NF, np.int64)
    for r in range(NF):
        out[r] = np.count_nonzero(keep[zc_ix[zc_ip[r]:zc_ip[r + 1]]])
    return out


for C in lib.CHROMS:
    t0 = time.time()
    cl = C.lower(); base = f"{lib.PROJ}/panel/arch3/{cl}/var_pa_231_arch3_{cl}"
    m = np.load(f"{base}.meta.npz", allow_pickle=True)
    if founders is None:
        founders = np.array([str(x) for x in m["founders"]]); is_lr = np.array([f in LR for f in founders])
    rl = m["ref_len"].astype(np.int64); al = m["alt_len"].astype(np.int64); N = rl.size
    snp = (rl == 1) & (al == 1); sv = np.abs(al - rl) > 50; indel = ~snp & ~sv
    zp = np.load(f"{base}.var_pa.npz", allow_pickle=False); zc = np.load(f"{base}.var_called.npz", allow_pickle=False)
    ac = np.bincount(zp["indices"], minlength=N); an = np.bincount(zc["indices"], minlength=N)
    zc_ip, zc_ix = zc["indptr"], zc["indices"]
    # ---- non-SV records: one unit each
    for cls, msk in (("SNP", snp), ("indel", indel)):
        for s, (mc, cr) in SETS.items():
            keep = msk & (ac >= mc) & (an >= cr * NF)
            miss[(s, cls)].append((NF - an[keep]).astype(np.int16)); nunits[s][cls] += int(keep.sum())
    # ---- SV events
    cols = BM[f"{C}_rec"]; ev = EM[f"{C}_bubble"]
    assert np.array_equal(np.sort(cols), np.where(sv)[0]), f"{C}: bubble-map records != |dlen|>50 records"
    n_ev = int(ev.max()) + 1
    M = sp.csr_matrix((np.ones(ev.size, np.int8), (np.arange(ev.size), ev)), shape=(ev.size, n_ev))
    Pm = restrict(zp, cols, N); Cm = restrict(zc, cols, N)
    ev_ac = np.asarray(((Pm @ M) > 0).sum(0)).ravel(); Ucalled = ((Cm @ M) > 0).tocsc()
    ev_an = np.asarray(Ucalled.sum(0)).ravel()
    for s, (mc, cr) in SETS.items():
        keep_e = (ev_ac >= mc) & (ev_an >= cr * NF)
        miss[(s, "SV")].append((NF - ev_an[keep_e]).astype(np.int16)); nunits[s]["SV"] += int(keep_e.sum())
        # per-founder calls of the kept units
        for cls, msk in (("SNP", snp), ("indel", indel)):
            keep = msk & (ac >= mc) & (an >= cr * NF)
            fcalled[s] += founder_called(zc_ip, zc_ix, keep)
        fcalled[s] += np.asarray(Ucalled[:, np.where(keep_e)[0]].sum(1)).ravel().astype(np.int64)
    print(f"[{C}] {N:,} records -> {int(snp.sum()):,} SNP, {int(indel.sum()):,} indel, {n_ev:,} SV events "
          f"({time.time() - t0:.0f}s)", flush=True)

out = dict(founders=founders, is_longread=is_lr)
for (s, c), v in miss.items():
    out[f"miss_{s}_{c}"] = np.concatenate(v)
for s in SETS:
    out[f"fcalled_{s}"] = fcalled[s]; out[f"nunits_{s}"] = np.array([nunits[s][c] for c in ("SNP", "indel", "SV")])
os.makedirs(f"{lib.GEA}/qc/results", exist_ok=True)
np.savez_compressed(f"{lib.GEA}/qc/results/panel_missing_events.npz", **out)
for s in SETS:
    print(s, dict(zip(("SNP", "indel", "SV"), out[f"nunits_{s}"].tolist())))
print("[saved] qc/results/panel_missing_events.npz")
