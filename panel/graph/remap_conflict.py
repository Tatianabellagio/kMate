#!/usr/bin/env python3
"""Rewrite INFO/CONFLICT of a sample-subset of the pang_135 graph VCF so it names only the subset's samples.

vg deconstruct writes INFO/CONFLICT = the graph sample names (assembly IDs, e.g. 101003, Abd-0) that traverse a site
with more than one conflicting path. `bcftools reheader -s` renames the sample columns but not this INFO string, and
`bcftools view -s` keeps it as is, so a subset VCF still lists assemblies that are not in it, under graph names.
This filter maps each listed name through --map (graph name -> panel sample name; unmapped names keep their own name),
keeps only names that are sample columns of the VCF read, and removes the tag when none is left. Nothing else in the
record is changed. It does not touch AC/AN/AF/NS: pipe its output through `bcftools +fill-tags -- -t AC,AN,AF,NS`.

Usage: bcftools view in.vcf.gz | python remap_conflict.py --map graph_to_panel.tsv | bcftools +fill-tags ...
  --map  two columns, tab-separated, no header: graph sample name, panel sample name
Stats (records seen, records with CONFLICT before/after, names dropped) go to stderr.
Env: kmate (python 3, standard library only).
"""
import argparse
import sys


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--map", required=True)
    a = ap.parse_args()
    rename = {}
    with open(a.map) as fh:
        for line in fh:
            if line.strip():
                k, v = line.rstrip("\n").split("\t")[:2]
                rename[k] = v

    out = sys.stdout
    samples = None
    n = n_before = n_after = n_dropped = 0
    for line in sys.stdin:
        if line.startswith("#"):
            if line.startswith("#CHROM"):
                samples = set(line.rstrip("\n").split("\t")[9:])
            out.write(line)
            continue
        n += 1
        if "CONFLICT=" not in line:
            out.write(line)
            continue
        p = line.split("\t", 8)
        fields = p[7].split(";")
        new = []
        for f in fields:
            if f.startswith("CONFLICT="):
                n_before += 1
                names = f[9:].split(",")
                kept = [rename.get(x, x) for x in names]
                kept = [x for x in kept if x in samples]
                n_dropped += len(names) - len(kept)
                if kept:
                    n_after += 1
                    new.append("CONFLICT=" + ",".join(kept))
            else:
                new.append(f)
        p[7] = ";".join(new) if new else "."
        out.write("\t".join(p))
    print(f"[remap_conflict] records={n} with_CONFLICT_before={n_before} with_CONFLICT_after={n_after} "
          f"names_dropped={n_dropped} samples={len(samples or [])}", file=sys.stderr)


if __name__ == "__main__":
    main()
