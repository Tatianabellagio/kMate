#!/usr/bin/env python
"""Sensitivity + runtime of the Truvari-style event collapse for SHORT INDELS (simple ins/del, 1 <= |dlen| <= 50).

Same machinery and grid as `truvari_sweep.py` (SVs), same collapse code (`_build_event_map.truvari_events`) applied inside
(pangenome bubble, type). Bubbles from symbolic IDs (`_build_bubble_map.bubble_of`); records whose ID has no bubble are
their own unit. Per setting: events overall and by size band (1 / 2-5 / 6-20 / 21-50 bp, by the event's first record),
records per event, singleton share, wall time. Default setting: 0.95 / 0.95 / 500 bp / keep=first.

Also writes (default setting): indel_sfs_alleles_vs_events.csv (carrier counts) and truvari_indel_bubble_pos_range.csv.
Usage (kmate env, compute node):  python truvari_sweep_indels.py Chr4
"""
import os, sys, gzip, time
import numpy as np, pandas as pd, scipy.sparse as sp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(HERE))
import lib
import _build_bubble_map as bm
import _build_event_map as em

OUT = em.OUT
GRID = (0.99, 0.95, 0.9, 0.8, 0.7, 0.5)
REFDISTS = (0, 1, 5, 20, 50, 100, 500, 2000)
BANDS = (("1", 1, 1), ("2_5", 2, 5), ("6_20", 6, 20), ("21_50", 21, 50))
ch = sys.argv[1] if len(sys.argv) > 1 else "Chr4"; cl = ch.lower()
os.environ.setdefault("PYTHONHASHSEED", "0")

cols, ids, R = [], [], {}
with gzip.open(f"{bm.PANEL}/{cl}/merged_231_{cl}_final.vcf.gz", "rt") as fh:
    i = 0
    for line in fh:
        if line[0] == "#":
            continue
        f = line.split("\t", 6)
        ref, alt = f[3], f[4]; d = len(alt) - len(ref)
        if 0 < abs(d) <= 50 and (alt.startswith(ref) or ref.startswith(alt)):
            cols.append(i); ids.append(f[2]); R[i] = (int(f[1]), len(ref), len(alt), alt[len(ref):] if d > 0 else ref[len(alt):])
        i += 1
cols = np.array(cols)
bub_of = bm.bubble_of(ch, set(ids))
keys = [bub_of.get(s, "") for s in ids]
code = {k: j for j, k in enumerate(sorted({k for k in keys if k}))}
bub = np.array([code.get(k, -1) for k in keys], np.int64)
bub[bub < 0] = len(code) + np.arange(int((bub < 0).sum()))
vp = sp.load_npz(f"{lib.PROJ}/panel/arch3/{cl}/var_pa_231_arch3_{cl}.var_pa.npz").tocsc()
X = (vp[:, cols] > 0).astype(np.int8).tocsc()
ncar = np.asarray(X.sum(0)).ravel()
dl = np.array([R[c][2] - R[c][1] for c in cols]); isin = dl > 0; size = np.abs(dl)
order = np.argsort(bub, kind="stable")
groups = np.split(order, np.flatnonzero(np.diff(bub[order])) + 1)
n_bub = int(np.unique(bub).size)
print(f"[{ch}] {cols.size:,} simple indel records, {n_bub:,} bubble-or-singleton units", flush=True)

# POS spread inside groups with >= 2 alleles (is --refdist binding?)
rng = []
for g in groups:
    for t in (True, False):
        p = [R[cols[x]][0] for x in g if isin[x] == t]
        if len(p) > 1:
            rng.append((ch, "ins" if t else "del", len(p), max(p) - min(p)))
pd.DataFrame(rng, columns=["chrom", "type", "n_alleles", "pos_range_bp"]).to_csv(f"{OUT}/truvari_indel_bubble_pos_range_{ch}.csv", index=False)


def collapse(pctseq, pctsize, refdist, keep):
    em.PCTSEQ, em.PCTSIZE, em.REFDIST, em.KEEP = pctseq, pctsize, refdist, keep
    ev = np.full(cols.size, -1, np.int64); nxt = 0; t0 = time.time()
    for grp in groups:
        for t in (True, False):
            g = [x for x in grp if isin[x] == t]
            if not g:
                continue
            if len(g) == 1:
                ev[g[0]] = nxt; nxt += 1; continue
            labs = em.truvari_events(g, R, cols, ncar)
            rc = {r: nxt + k for k, r in enumerate(sorted(set(labs)))}
            for a in range(len(g)):
                ev[g[a]] = rc[labs[a]]
            nxt += len(rc)
    secs = time.time() - t0
    M = sp.csr_matrix((np.ones(ev.size, np.int8), (np.arange(ev.size), ev)), shape=(ev.size, nxt))
    evc = np.asarray(((X @ M) > 0).sum(0)).ravel()
    out = dict(n_events=int(nxt), n_ins=int(np.unique(ev[isin]).size), n_del=int(np.unique(ev[~isin]).size),
               frac_events_singleton=float((evc == 1).mean()), median_carriers=float(np.median(evc)),
               max_members=int(np.bincount(ev).max()), seconds=secs)
    first = np.full(nxt, -1); first[ev[::-1]] = np.arange(ev.size)[::-1]          # first record of each event
    for name, lo, hi in BANDS:
        out[f"events_{name}"] = int(((size[first] >= lo) & (size[first] <= hi)).sum())
    return out, ev, evc


settings = [("default", 0.95, 0.95, 500, "first")]
settings += [("grid", s, z, 500, "first") for s in GRID for z in GRID]
settings += [("refdist", 0.95, 0.95, d, "first") for d in REFDISTS]
settings += [("keep", 0.95, 0.95, 500, "common")]
rows = []
for tag, s, z, d, k in settings:
    r, ev, evc = collapse(s, z, d, k)
    r.update(chrom=ch, factor=tag, pctseq=s, pctsize=z, refdist=d, keep=k, n_records=int(cols.size), n_bubbles=n_bub,
             **{f"records_{n}": int(((size >= lo) & (size <= hi)).sum()) for n, lo, hi in BANDS})
    rows.append(r)
    print(f"  {tag:8s} seq={s} size={z} ref={d:<5} keep={k}: {r['n_events']:,} events ({r['seconds']:.1f}s)", flush=True)
    if tag == "default":
        pd.DataFrame(dict(unit=["alleles"] * cols.size + ["events"] * evc.size, chrom=ch,
                          carriers=np.concatenate([ncar, evc]))).to_csv(f"{OUT}/indel_sfs_alleles_vs_events_{ch}.csv", index=False)
pd.DataFrame(rows).to_csv(f"{OUT}/truvari_sweep_indels_{ch}.csv", index=False)
print(f"[wrote] {OUT}/truvari_sweep_indels_{ch}.csv")
