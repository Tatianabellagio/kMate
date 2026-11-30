#!/usr/bin/env python3
"""Stage 1 (PAIRED variant) of the raw-pack-coverage vg-SV estimator.

Fixes the ~100% "no-anchor" wall of vg_packcov_stage1_gaf.py. `vg construct -a`
emits, per variant, TWO allele paths sharing one SHA1 hash:
    _alt_<sha1>_0  -> the REF-allele node walk
    _alt_<sha1>_1  -> the ALT-allele node walk
Both traverse the same snarl, so pairing them by hash gives a ref node-set and an
alt node-set DIRECTLY -- no need to anchor the alt path onto the Chr1 reference walk
(the step that failed: construct's _alt_ paths carry no Chr1 nodes). The
boundary-normalized AF in vg_cov_sv.py needs a boundary only when one side is empty;
with both node sets present it uses AF = alt_cov / (alt_cov + ref_cov) directly.

Bridge to panel svidx by ALT SEQUENCE (the _1 path's FASTA seq == panel ALT for the
~34% of SVs vg represents as clean bubbles; the rest are normalized/left-aligned to a
different representation and are unrepresentable here -- a documented vg limitation,
NOT a scoring artifact). Repeated ALT seqs disambiguated greedily by genomic order
(min alt-walk node id ~ position).

Inputs (all in the construct graph's node space = the pack's node space):
  --alt-gaf  : `vg paths -x g.vg -a -A`  -> per _alt_ path: name + NODE WALK (col6)
  --alt-fa   : `vg paths -x g.vg -a -F`  -> per _alt_ path: name + SEQUENCE
  --panel-sv-vcf : panel SV VCF (gives svidx in SV-mask order + ALT sequences)
Emits rec.json {svidx:{ref:[...],alt:[...]}} + node list, consumed by
vg_cov_sv.py `compute-af`.
"""
import argparse, gzip, json, re, sys
from collections import defaultdict
from pathlib import Path

NODE = re.compile(r"\d+")
ALTNAME = re.compile(r"_alt_([0-9a-f]+)_(\d+)")


def opener(p):
    return gzip.open(p, "rt") if str(p).endswith(".gz") else open(p)


def build_panel_altseq(panel_sv_vcf, svlen):
    """ALT-sequence -> ordered list of (svidx, pos). svidx == SV-mask/truth order."""
    by_seq = defaultdict(list)
    idx = 0
    with opener(panel_sv_vcf) as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            f = ln.split("\t")
            pos, ref, alts = int(f[1]), f[3], f[4].split(",")
            for alt in alts:
                if abs(len(alt) - len(ref)) < svlen:
                    continue
                by_seq[alt.upper()].append((idx, pos))
                idx += 1
    print(f"[stage1-paired] panel SV alleles: {idx:,} ({len(by_seq):,} distinct ALT seqs)",
          file=sys.stderr)
    return by_seq, idx


def parse_fasta(fa):
    name, seq, out = None, [], {}
    with opener(fa) as fh:
        for ln in fh:
            ln = ln.rstrip("\n")
            if ln.startswith(">"):
                if name is not None:
                    out[name] = "".join(seq).upper()
                name, seq = ln[1:].split()[0], []
            else:
                seq.append(ln)
    if name is not None:
        out[name] = "".join(seq).upper()
    return out


def parse_gaf_nodes(gaf):
    """name -> ordered node-id list (from GAF path col 6)."""
    out = {}
    with opener(gaf) as fh:
        for ln in fh:
            if ln.startswith("@"):
                continue
            f = ln.split("\t")
            if len(f) < 6:
                continue
            out[f[0]] = [int(x) for x in NODE.findall(f[5])]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--alt-gaf", required=True)
    ap.add_argument("--alt-fa", required=True)
    ap.add_argument("--panel-sv-vcf", required=True)
    ap.add_argument("--svlen", type=int, default=50)
    ap.add_argument("--cap", type=int, default=0,
                    help="if >0, sample at most CAP evenly-spaced nodes per allele "
                         "(ref and alt each). Mean coverage over the sample ~ mean over "
                         "all -> shrinks the `vg pack -d` node list ~10x with negligible "
                         "AF impact. 0 = keep all nodes.")
    ap.add_argument("--out-nodelist", required=True)
    ap.add_argument("--out-json", required=True)
    a = ap.parse_args()

    def sample_nodes(nodes):
        """Evenly-spaced subsample to <= cap nodes, order preserved (dedup-safe)."""
        if a.cap <= 0 or len(nodes) <= a.cap:
            return nodes
        import numpy as np
        idx = np.linspace(0, len(nodes) - 1, a.cap).round().astype(int)
        seen, out = set(), []
        for i in idx:
            n = nodes[i]
            if n not in seen:
                seen.add(n); out.append(n)
        return out

    by_seq, n_sv = build_panel_altseq(a.panel_sv_vcf, a.svlen)
    fa = parse_fasta(a.alt_fa)
    gaf = parse_gaf_nodes(a.alt_gaf)
    print(f"[stage1-paired] {len(fa):,} alt seqs | {len(gaf):,} alt node walks", file=sys.stderr)

    # group node walks by hash -> {allele: nodes}
    byhash = defaultdict(dict)
    for name, nodes in gaf.items():
        m = ALTNAME.match(name)
        if m:
            byhash[m.group(1)][int(m.group(2))] = nodes

    # candidate _1 alt paths whose seq matches a panel SV ALT, grouped by seq so we
    # can greedily disambiguate repeated sequences by genomic order.
    cand = defaultdict(list)   # seq -> list of (order_key, hash)
    for name, seq in fa.items():
        m = ALTNAME.match(name)
        if not m or int(m.group(2)) != 1:
            continue
        if len(seq) < a.svlen or seq not in by_seq:
            continue
        h = m.group(1)
        alt_nodes = byhash.get(h, {}).get(1, [])
        ord_key = min(alt_nodes) if alt_nodes else 1 << 60
        cand[seq].append((ord_key, h))

    rec, nodes_needed = {}, set()
    n_match = n_no_ref = n_collide = 0
    for seq, svlist in by_seq.items():
        paths = sorted(cand.get(seq, []))
        svlist_sorted = sorted(svlist, key=lambda t: t[1])   # by pos
        if len(paths) > 1 or len(svlist_sorted) > 1:
            n_collide += 1
        for (svidx, _pos), (_ord, h) in zip(svlist_sorted, paths):
            alt_nodes = sample_nodes(byhash[h].get(1, []))
            ref_nodes = sample_nodes(byhash[h].get(0, []))
            if not ref_nodes:
                n_no_ref += 1
            rec[int(svidx)] = {"ref": list(map(int, ref_nodes)),
                               "alt": list(map(int, alt_nodes))}
            nodes_needed.update(ref_nodes)
            nodes_needed.update(alt_nodes)
            n_match += 1

    Path(a.out_nodelist).write_text("\n".join(map(str, sorted(nodes_needed))) + "\n")
    Path(a.out_json).write_text(json.dumps(rec))
    print(f"[stage1-paired] matched {n_match:,}/{n_sv:,} panel SVs "
          f"({100*n_match/n_sv:.1f}%); {n_no_ref:,} lack a _0 ref path; "
          f"{n_collide:,} seqs w/ repeats; {len(nodes_needed):,} nodes for pack -d",
          file=sys.stderr)


if __name__ == "__main__":
    main()
