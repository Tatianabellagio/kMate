#!/usr/bin/env python
"""PROBE: would Truvari-style event collapse change anything for SHORT INDELS (1 <= |dlen| <= 50 bp)?

Same machinery as the SV events: recover each indel record's pangenome bubble from the symbolic IDs
(`_build_bubble_map.bubble_of`), then run `_build_event_map.truvari_events` (0.95 / 0.95 / 500 bp, keep=first)
within (bubble, type). Reports collapse overall and by size band, singleton share records vs events, and
the share of indel records that are alone in their bubble+type (cannot merge). Chromosome via argv (default Chr4).
Nothing is written to the panel or event maps. Env: kmate.
"""
import os, sys, gzip, time
import numpy as np, scipy.sparse as sp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(HERE))
import lib
import _build_bubble_map as bm
import _build_event_map as em

ch = sys.argv[1] if len(sys.argv) > 1 else "Chr4"
cl = ch.lower(); PANEL = bm.PANEL
t0 = time.time()
cols, ids, R = [], [], {}
with gzip.open(f"{PANEL}/{cl}/merged_231_{cl}_final.vcf.gz", "rt") as fh:
    i = 0
    for line in fh:
        if line[0] == "#":
            continue
        f = line.split("\t", 6)
        ref, alt = f[3], f[4]
        d = len(alt) - len(ref)
        if 0 < abs(d) <= 50 and (alt.startswith(ref) or ref.startswith(alt)):     # simple ins / del only
            seq = alt[len(ref):] if d > 0 else ref[len(alt):]
            cols.append(i); ids.append(f[2]); R[i] = (int(f[1]), len(ref), len(alt), seq)
        i += 1
cols = np.array(cols)
bub_of = bm.bubble_of(ch, set(ids))
keys = [bub_of.get(s, "") for s in ids]
code = {k: j for j, k in enumerate(sorted({k for k in keys if k}))}
bub = np.array([code.get(k, -1) for k in keys], np.int64)
n_un = int((bub < 0).sum()); bub[bub < 0] = len(code) + np.arange(n_un)       # unmatched: own unit
vp = sp.load_npz(f"{lib.PROJ}/panel/arch3/{cl}/var_pa_231_arch3_{cl}.var_pa.npz").tocsc()
ncar = np.asarray((vp[:, cols] > 0).sum(0)).ravel()
print(f"[{ch}] {cols.size:,} simple indel records, {len(code):,} bubbles ({n_un:,} unmatched), loaded in {time.time()-t0:.0f}s", flush=True)

dl = np.array([R[c][2] - R[c][1] for c in cols]); isin = dl > 0
em.PCTSEQ = em.PCTSIZE = 0.95; em.REFDIST = 500; em.KEEP = "first"
ev = np.full(cols.size, -1, np.int64); nxt = 0; t1 = time.time()
order = np.argsort(bub, kind="stable")
alone = 0
for grp in np.split(order, np.flatnonzero(np.diff(bub[order])) + 1):
    for t in (True, False):
        g = [x for x in grp if isin[x] == t]
        if not g:
            continue
        if len(g) == 1:
            ev[g[0]] = nxt; nxt += 1; alone += 1; continue
        labs = em.truvari_events(g, R, cols, ncar)
        rc = {r: nxt + k for k, r in enumerate(sorted(set(labs)))}
        for a in range(len(g)):
            ev[g[a]] = rc[labs[a]]
        nxt += len(rc)
print(f"collapse took {time.time()-t1:.0f}s: {cols.size:,} records -> {nxt:,} events "
      f"({cols.size/nxt:.3f} records per event; {100*(1-nxt/cols.size):.1f}% of records merged); "
      f"{alone:,} (bubble,type) groups are a single record", flush=True)
size = np.abs(dl)
print("by size band (records -> events, % merged):")
for lo, hi in ((1, 1), (2, 5), (6, 20), (21, 50)):
    m = (size >= lo) & (size <= hi)
    n_e = np.unique(ev[m]).size
    print(f"  {lo:>2}-{hi:<2} bp: {int(m.sum()):>7,} -> {n_e:>7,}  ({100*(1-n_e/max(m.sum(),1)):.1f}% merged)")
M = sp.csr_matrix((np.ones(ev.size, np.int8), (np.arange(ev.size), ev)), shape=(ev.size, nxt))
X = (vp[:, cols] > 0).astype(np.int8)
evc = np.asarray(((X @ M) > 0).sum(0)).ravel()
print(f"singleton share: records {100*(ncar==1).mean():.1f}%  ->  events {100*(evc==1).mean():.1f}%")
print(f"median carriers: records {np.median(ncar):.0f} -> events {np.median(evc):.0f}")
