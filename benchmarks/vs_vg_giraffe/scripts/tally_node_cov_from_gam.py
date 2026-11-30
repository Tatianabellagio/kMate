#!/usr/bin/env python3
"""Per-node MEAN per-base coverage straight from a GAM's alignments -- a fast drop-in
for `vg pack -d -N` (which on this 5M-node construct graph does a pathological
~2.5h O(graph) scan regardless of -N).

Reads `vg view -aj <gam>` (one JSON alignment per line) on stdin. For each alignment
mapping, the bases it consumes ON that node = sum of edit `from_length` (the node/ref
sequence consumed). Accumulate per node, then divide by node length ->
mean per-base coverage, identical in meaning to what pack -d yields after
vg_cov_sv.py's load_node_cov averages its per-base rows.

Emits a 2-col table `node.id<TAB>coverage` (header names chosen so load_node_cov's
column autodetect -- needs "node"+"id" and "cov" -- picks them up unchanged).

Only nodes in --nodes (the cap10 target list) are kept; --node-lens gives their
lengths (node_id<TAB>len, from the graph GFA S-lines).
"""
import argparse, json, sys
from pathlib import Path


def load_int_map(path, val=int):
    d = {}
    with open(path) as fh:
        for ln in fh:
            f = ln.split()
            if len(f) >= 2:
                d[int(f[0])] = val(f[1])
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nodes", required=True, help="target node list (one id/line)")
    ap.add_argument("--node-lens", required=True, help="node_id<TAB>len (graph GFA)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    targets = set()
    with open(a.nodes) as fh:
        for ln in fh:
            ln = ln.strip()
            if ln:
                targets.add(int(ln))
    node_len = load_int_map(a.node_lens)
    bases = {n: 0 for n in targets}       # aligned bases accumulated per target node

    n_aln = 0
    for ln in sys.stdin:
        if not ln.strip():
            continue
        aln = json.loads(ln)
        n_aln += 1
        path = aln.get("path")
        if not path:
            continue
        for m in path.get("mapping", []):
            nid = int(m["position"]["node_id"])
            if nid not in bases:
                continue
            consumed = 0
            for e in m.get("edit", []):
                consumed += int(e.get("from_length", 0) or 0)
            bases[nid] += consumed

    with open(a.out, "w") as fh:
        fh.write("node.id\tcoverage\n")
        for n in sorted(targets):
            L = node_len.get(n, 0)
            cov = bases[n] / L if L > 0 else 0.0
            fh.write(f"{n}\t{cov:.6f}\n")
    finite = sum(1 for n in targets if node_len.get(n, 0) > 0)
    print(f"[tally] {n_aln:,} alignments | {len(targets):,} target nodes "
          f"({finite:,} with known length) -> {a.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
