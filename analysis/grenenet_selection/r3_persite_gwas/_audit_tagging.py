#!/usr/bin/env python
"""Audit of the SV-event / indel tagging r2 (build_tagging_masked.py, build_tagging_events.py) on one chromosome.

Checks:
  1. data assumptions: every carrier is called (var_pa subset of var_called); short-read genotypes and founder overlap
  2. independent recompute: brute-force np.corrcoef r2 on jointly-called founders for sampled anchors, compared with
     the stored best_r2 (both SNP sources, SV events and indels)
  3. comparability of the two SNP sources: candidate SNPs per +-50 kb window; best r2 when the panel candidates are
     subsampled to the short-read window count, and when the panel side uses only the shared founders
  4. where the best panel SNP sits: distance to the anchor, and inside the SV's own span

Panel version: KMATE_PANEL (lib.py); reads the tables of that version (build_tagging_masked.OUTDIR).
Usage (kmate env, compute node):  python _audit_tagging.py --chrom Chr4 --n 300
"""
import argparse, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(HERE))
import build_tagging_masked as btm
import build_tagging_events as bte
import lib

ap = argparse.ArgumentParser(); ap.add_argument("--chrom", default="Chr4"); ap.add_argument("--n", type=int, default=300)
ap.add_argument("--sections", default="12345")
a = ap.parse_args(); Cn = a.chrom; rng = np.random.default_rng(1)
V2 = btm.OUTDIR; W = 50_000


def brute_best(ad, ac_, S, Sc, min_pair):
    """best r2 over candidate rows, plain corrcoef on founders called at both. -1 if none testable."""
    best = -1.0
    for s, sc in zip(S, Sc):
        m = (ac_ > 0) & (sc > 0)
        if m.sum() < min_pair:
            continue
        x, y = ad[m], s[m]
        r2 = 0.0 if (x.std() == 0 or y.std() == 0) else np.corrcoef(x, y)[0, 1] ** 2
        best = max(best, r2)
    return best


G, C, pos, rl, al, founders = btm._load_panel(Cn)
NF = len(founders)
cls, size = btm.classify(rl, al)
print(f"== {Cn}: {pos.size:,} records, {NF} founders")

# ---- 1. data assumptions
bad = int(((G > 0) & (C == 0)).sum())
print(f"[1] carrier but not called (var_pa & ~var_called): {bad:,} cells")
z = np.load(btm.SR_GENO.format(Cl=Cn), allow_pickle=True)
sr_f = [str(x) for x in z["founders"]]; im = {f: i for i, f in enumerate(sr_f)}
shared = [f for f in founders if f in im]
print(f"[1] short-read founders: {len(sr_f)}; shared with panel: {len(shared)} / {NF}; "
      f"panel-only: {sorted(set(founders) - set(shared))[:10]}")
geno = z["geno"]; vals, cnt = np.unique(geno[: min(200000, geno.shape[0])], return_counts=True)
print(f"[1] short-read genotype values (first 200k SNPs): {dict(zip(vals.tolist(), (cnt / cnt.sum()).round(4).tolist()))}")

ac_rec = G.sum(0); an_rec = C.sum(0); mac_rec = np.minimum(ac_rec, an_rec - ac_rec)
snp_idx = np.where((cls == "SNP") & (mac_rec >= 2))[0]
P_pos = pos[snp_idx]; P_S = G[:, snp_idx].T; P_Sc = C[:, snp_idx].T
sr_col = [im[f] for f in shared]; prow = np.array([founders.index(f) for f in shared])
S_S = geno[:, sr_col].astype(np.float32); sr_ac = S_S.sum(1) / 2
kp = np.minimum(sr_ac, len(shared) - sr_ac) >= 2
S_pos = z["snp_pos"].astype(np.int64)[kp]; S_S = S_S[kp]; o = np.argsort(S_pos); S_pos, S_S = S_pos[o], S_S[o]
S_Sc = np.ones_like(S_S)
print(f"[1] candidate SNPs (MAC>=2): panel {len(P_pos):,}, short-read {len(S_pos):,} "
      f"(ratio {len(P_pos)/len(S_pos):.2f})")

# ---- SV event vectors (same construction as build_tagging_events.py)
EM = np.load(f"{bte.SA}/arch3_event_map.npz")
cols = EM[f"{Cn}_rec"]; evid = EM[f"{Cn}_bubble"]; n_ev = int(evid.max()) + 1
# independent of build_tagging_events.py's sparse product: a plain per-event max over member columns
EvP = np.zeros((NF, n_ev), np.float32); EvC = np.zeros((NF, n_ev), np.float32)
np.maximum.at(EvP.T, evid, G[:, cols].T); np.maximum.at(EvC.T, evid, C[:, cols].T)
order = np.lexsort((np.arange(cols.size), -ac_rec[cols], evid))
first = order[np.r_[True, np.diff(evid[order]) != 0]]; rep = cols[first]
ev_ac = EvP.sum(0); ev_an = EvC.sum(0); keep_ev = np.where(np.minimum(ev_ac, ev_an - ev_ac) >= 2)[0]
ev_isdel = rl[rep] > al[rep]

anchors = {}
for kind, fn in (("svevent", None), ("indel", None)):
    zP = np.load(f"{V2}/tagging_{kind}_panel_{Cn}.npz"); zS = np.load(f"{V2}/tagging_{kind}_shortread_{Cn}.npz")
    if kind == "svevent":
        assert np.array_equal(zP["pos"], pos[rep[keep_ev]])
        AD, ACL = EvP[:, keep_ev], EvC[:, keep_ev]; spans = np.where(ev_isdel[keep_ev], size[rep[keep_ev]], 0)
    else:
        idx = np.where((cls == "indel") & (mac_rec >= 2))[0]; assert np.array_equal(zP["pos"], pos[idx])
        AD, ACL = G[:, idx], C[:, idx]; spans = np.where(rl[idx] > al[idx], rl[idx] - al[idx], 0)
    anchors[kind] = (zP, zS, AD, ACL, spans)

# ---- 2. independent recompute
mp_P = int(0.5 * NF); mp_S = int(0.5 * len(shared))
for kind, (zP, zS, AD, ACL, spans) in (anchors.items() if "2" in a.sections else []):
    apos = zP["pos"]; samp = rng.choice(len(apos), min(a.n, len(apos)), replace=False)
    dP, dS = [], []
    for i in samp:
        lo, hi = np.searchsorted(P_pos, apos[i] - W, "left"), np.searchsorted(P_pos, apos[i] + W, "right")
        bp = brute_best(AD[:, i], ACL[:, i], P_S[lo:hi], P_Sc[lo:hi], mp_P)
        lo, hi = np.searchsorted(S_pos, apos[i] - W, "left"), np.searchsorted(S_pos, apos[i] + W, "right")
        bs = brute_best(AD[prow, i], ACL[prow, i], S_S[lo:hi], S_Sc[lo:hi], mp_S)
        sp_, ss_ = zP["best_r2"][i], zS["best_r2"][i]
        dP.append(abs((bp if bp >= 0 else np.nan) - sp_) if not (bp < 0 and np.isnan(sp_)) else 0.0)
        dS.append(abs((bs if bs >= 0 else np.nan) - ss_) if not (bs < 0 and np.isnan(ss_)) else 0.0)
    dP, dS = np.array(dP), np.array(dS)
    print(f"[2] {kind}: brute-force vs stored best r2 over {len(samp)} anchors -- panel max|diff| {np.nanmax(dP):.2e} "
          f"(nan mismatches {np.isnan(dP).sum()}), short-read max|diff| {np.nanmax(dS):.2e} (nan mismatches {np.isnan(dS).sum()})")

# ---- 3. comparability
for kind, (zP, zS, AD, ACL, spans) in (anchors.items() if "3" in a.sections else []):
    nP, nS = zP["n_snp_window"], zS["n_snp_window"]
    print(f"[3] {kind}: candidate SNPs per window, median panel {np.median(nP):.0f} vs short-read {np.median(nS):.0f}")
    apos = zP["pos"]; ok = np.where((nS > 0) & (nP > nS) & np.isfinite(zP["best_r2"]) & np.isfinite(zS["best_r2"]))[0]
    samp = rng.choice(ok, min(a.n, len(ok)), replace=False)
    full, sub, shrd, sr = [], [], [], []
    for i in samp:
        lo, hi = np.searchsorted(P_pos, apos[i] - W, "left"), np.searchsorted(P_pos, apos[i] + W, "right")
        k = rng.choice(np.arange(lo, hi), int(nS[i]), replace=False)          # panel candidates thinned to short-read count
        sub.append(brute_best(AD[:, i], ACL[:, i], P_S[k], P_Sc[k], mp_P))
        shrd.append(brute_best(AD[prow, i], ACL[prow, i], P_S[lo:hi][:, prow], P_Sc[lo:hi][:, prow], mp_S))
        full.append(zP["best_r2"][i]); sr.append(zS["best_r2"][i])
    f = lambda v, t: 100 * (np.array(v) >= t).mean()
    for t in (0.8, 0.95):
        print(f"[3] {kind} r2>={t}: panel {f(full,t):.0f}% | panel, thinned to short-read SNP count {f(sub,t):.0f}% | "
              f"panel, shared founders only {f(shrd,t):.0f}% | short-read {f(sr,t):.0f}%   (n={len(samp)})")

# ---- 4. where the best panel SNP sits
for kind, (zP, zS, AD, ACL, spans) in (anchors.items() if "4" in a.sections else []):
    fin = np.isfinite(zP["best_r2"]) & (zP["best_r2"] >= 0.95)
    d = np.abs(zP["best_snp_pos"] - zP["pos"])[fin]
    inside = ((zP["best_snp_pos"] > zP["pos"]) & (zP["best_snp_pos"] <= zP["pos"] + spans))[fin]
    fs = np.isfinite(zS["best_r2"]) & (zS["best_r2"] >= 0.95); ds = np.abs(zS["best_snp_pos"] - zS["pos"])[fs]
    print(f"[4] {kind}, tags r2>=0.95: panel median distance {np.median(d):.0f} bp, within 1 kb {100*(d<=1000).mean():.0f}%, "
          f"inside the deleted span {100*inside.mean():.1f}% | short-read median {np.median(ds):.0f} bp, within 1 kb {100*(ds<=1000).mean():.0f}%")
    print(f"[4] {kind}: best r2 exactly 1 -- panel {100*(zP['best_r2'][np.isfinite(zP['best_r2'])] >= 0.9999).mean():.0f}%, "
          f"short-read {100*(zS['best_r2'][np.isfinite(zS['best_r2'])] >= 0.9999).mean():.0f}%")

# ---- 5. joint missingness: panel r2 is pairwise-complete (founders called at anchor AND SNP); short-read SNPs are
# fully called, so their r2 uses every founder called at the anchor. Recompute the panel best r2 using only candidate
# SNPs called in >= 98% / 100% of the anchor's called founders (same founder set as the short-read side), and report
# how many founders the stored best panel tag was computed on, relative to the anchor's called count.
def best_with_n(ad, ac_, S, Sc, min_pair):
    best, bn = -1.0, 0
    for s_, sc in zip(S, Sc):
        m = (ac_ > 0) & (sc > 0); n = int(m.sum())
        if n < min_pair: continue
        x, y = ad[m], s_[m]
        r2 = 0.0 if (x.std() == 0 or y.std() == 0) else np.corrcoef(x, y)[0, 1] ** 2
        if r2 > best: best, bn = r2, n
    return best, bn

for kind, (zP, zS, AD, ACL, spans) in (anchors.items() if "5" in a.sections else []):
    apos = zP["pos"]; ok = np.where(np.isfinite(zP["best_r2"]) & np.isfinite(zS["best_r2"]))[0]
    samp = rng.choice(ok, min(a.n, len(ok)), replace=False)
    full, frac_n, f98, f100, sr = [], [], [], [], []
    for i in samp:
        lo, hi = np.searchsorted(P_pos, apos[i] - W, "left"), np.searchsorted(P_pos, apos[i] + W, "right")
        S, Sc = P_S[lo:hi], P_Sc[lo:hi]; cal = ACL[:, i] > 0; n_a = int(cal.sum())
        b, bn = best_with_n(AD[:, i], ACL[:, i], S, Sc, mp_P); full.append(b); frac_n.append(bn / n_a)
        cov = Sc[:, cal].sum(1) / n_a                       # share of the anchor's called founders also called at the SNP
        for thr, out in ((0.98, f98), (1.0, f100)):
            k = cov >= thr - 1e-9
            out.append(brute_best(AD[:, i], ACL[:, i], S[k], Sc[k], mp_P) if k.any() else -1.0)
        sr.append(zS["best_r2"][i])
    frac_n = np.array(frac_n); f = lambda v, t: 100 * (np.array(v) >= t).mean()
    print(f"[5] {kind}: best panel tag computed on median {100*np.median(frac_n):.0f}% of the anchor's called founders "
          f"(<90% for {100*(frac_n < 0.9).mean():.0f}% of anchors)")
    for t in (0.8, 0.95, 0.9999):
        print(f"[5] {kind} r2>={t}: panel {f(full,t):.0f}% | panel, SNPs called in >=98% of anchor-called founders {f(f98,t):.0f}% | "
              f"same, 100% {f(f100,t):.0f}% | short-read {f(sr,t):.0f}%   (n={len(samp)})")
