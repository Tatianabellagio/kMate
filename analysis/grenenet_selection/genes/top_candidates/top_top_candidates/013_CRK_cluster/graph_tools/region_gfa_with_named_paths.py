#!/usr/bin/env python
"""Region GFA with one NAMED path per assembly, for graph tube-map tools (odgi viz, Sequence Tube Map).

vg chunk on the GBZ either drops the haplotypes (default) or keeps them as anonymous 'thread_N' paths (-T), so carriers
cannot be told apart. Here: the region's nodes and edges come from crk_A.gfa (vg chunk, TAIR10#0#Chr4:12,133,000-12,166,500,
context 1); the full Minigraph-Cactus GFA is streamed once and every Chr4 walk (W line; one per sample contig) is cut to
the steps through those nodes, keeping the longest contiguous run per walk. Output crk_named.gfa: S and L from the chunk,
one P line per sample contig named <sample>#<contig start>. Read-only on the graph. Env kmate (stdlib only).
"""
import gzip, os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__))
FULL = "/global/scratch/users/tbellg/pang/pang_1001gplus/pang_all/output/pang_1001gplus_all.gfa.gz"
S, L, nodes = [], [], set()
for l in open(f"{HERE}/crk_A.gfa"):
    if l.startswith("S\t"): S.append(l); nodes.add(l.split("\t")[1])
    elif l.startswith("L\t"): L.append(l)
print(f"region: {len(nodes)} nodes, {len(L)} edges", flush=True)
step = re.compile(r"([<>])(\d+)")
paths, n_w = [], 0
with gzip.open(FULL, "rt") as fh:
    for l in fh:
        if not l.startswith("W\t"): continue
        f = l.rstrip("\n").split("\t")              # W sample hap seqid start end walk
        if f[3] != "Chr4" and not f[3].endswith("Chr4"): continue
        n_w += 1
        best, cur = [], []
        for o, nid in step.findall(f[6]):
            if nid in nodes: cur.append(nid + ("+" if o == ">" else "-"))
            else:
                if len(cur) > len(best): best = cur
                cur = []
        if len(cur) > len(best): best = cur
        if len(best) >= 20:
            paths.append((f"{f[1]}#{f[4]}", best))
print(f"Chr4 walks read {n_w}; walks through the region {len(paths)}; samples {len({p.split('#')[0] for p, _ in paths})}", flush=True)
with open(f"{HERE}/crk_named.gfa", "w") as o:
    o.write("H\tVN:Z:1.0\n"); o.writelines(S); o.writelines(L)
    for name, st in paths:
        o.write(f"P\t{name}\t{','.join(st)}\t*\n")
print("wrote", f"{HERE}/crk_named.gfa")
