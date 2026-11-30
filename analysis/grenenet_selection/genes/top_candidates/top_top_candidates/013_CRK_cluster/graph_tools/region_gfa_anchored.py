#!/usr/bin/env python
"""Region GFA with one NAMED, COMPLETE path per assembly contig through the CRK cluster (replaces
region_gfa_with_named_paths.py, which kept only the longest run of steps through the vg-chunk nodes. A multi-node insertion
leaves the chunk, so that version clipped every path at its first insertion).

Anchors: Col-0 nodes in the first and last 1 kb of the TAIR10 walk of crk_A.gfa (vg chunk, Chr4 12,132,990-12,166,531).
Pass 1 streams the full Minigraph-Cactus GFA. For every Chr4 walk it finds the shortest slice that starts at a start-anchor
node and ends at an end-anchor node. If the end anchor comes first (contig in reverse orientation), the slice is reversed
and its orientations are flipped, so every path reads in Col-0 orientation. All nodes inside the slice are kept, including
insertion nodes absent from the chunk. Pass 2 collects S and L lines for the kept nodes. Output crk_anchored.gfa, with P
lines named <sample>#<contig start>. Read-only on the graph. Env kmate (stdlib only)."""
import gzip, os, re
HERE = os.path.dirname(os.path.abspath(__file__))
FULL = "/global/scratch/users/tbellg/pang/pang_1001gplus/pang_all/output/pang_1001gplus_all.gfa.gz"
ln, ref = {}, None
for l in open(f"{HERE}/crk_A.gfa"):
    f = l.rstrip("\n").split("\t")
    if f[0] == "S": ln[f[1]] = len(f[2])
    elif f[0] == "W" and f[1] == "TAIR10" and (ref is None or len(f[6]) > len(ref)): ref = f[6]
step = re.compile(r"([<>])(\d+)")
rs = [n for _, n in step.findall(ref)]
cum, pos = [], 0
for n in rs: cum.append(pos); pos += ln[n]
START = {n for n, c in zip(rs, cum) if c < 1000}; END = {n for n, c in zip(rs, cum) if c > pos - 1000}
print(f"Col-0 walk {pos} bp, {len(rs)} nodes; anchors start {len(START)} end {len(END)}", flush=True)
FLIP = {"+": "-", "-": "+"}
paths, keep, n_w = [], set(), 0
with gzip.open(FULL, "rt") as fh:
    for l in fh:
        if not l.startswith("W\t"): continue
        f = l.rstrip("\n").split("\t")
        if not f[3].endswith("Chr4"): continue
        n_w += 1
        st = [(n, "+" if o == ">" else "-") for o, n in step.findall(f[6])]
        iS = [i for i, (n, _) in enumerate(st) if n in START]; iE = [i for i, (n, _) in enumerate(st) if n in END]
        if not iS or not iE: continue
        # shortest slice between a start and an end anchor (either order)
        best = None
        for a in iS:
            for b in iE:
                if best is None or abs(b - a) < abs(best[1] - best[0]): best = (a, b)
        a, b = best
        sl = st[a:b + 1] if a <= b else [(n, FLIP[o]) for n, o in reversed(st[b:a + 1])]
        paths.append((f"{f[1]}#{f[4]}", sl)); keep |= {n for n, _ in sl}
print(f"Chr4 walks read {n_w}; complete through the region {len(paths)}; samples {len({p.split('#')[0] for p, _ in paths})}; "
      f"nodes {len(keep)} (chunk had {len(ln)})", flush=True)
S, L = [], []
with gzip.open(FULL, "rt") as fh:
    for l in fh:
        if l.startswith("S\t"):
            if l.split("\t", 2)[1] in keep: S.append(l)
        elif l.startswith("L\t"):
            f = l.split("\t", 4)
            if f[1] in keep and f[3] in keep: L.append(l)
print(f"S {len(S)}  L {len(L)}", flush=True)
bp = {l.split("\t")[1]: len(l.split("\t")[2]) for l in S}
with open(f"{HERE}/crk_anchored.gfa", "w") as o:
    o.write("H\tVN:Z:1.0\n"); o.writelines(S); o.writelines(L)
    for name, sl in paths:
        o.write(f"P\t{name}\t{','.join(n + s for n, s in sl)}\t*\n")
lens = sorted(sum(bp.get(n, 0) for n, _ in sl) for _, sl in paths)
print("path lengths bp: min", lens[0], "median", lens[len(lens) // 2], "max", lens[-1])
print("wrote", f"{HERE}/crk_anchored.gfa")
