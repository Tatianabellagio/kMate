#!/usr/bin/env python3
"""
Transfer INFO/ID annotation from the annotated catalogue VCF to a genotyped (PanGenie or cactus) VCF -- arch3v2.

Both VCFs come from the same pangenome graph, so each genotyped record has a catalogue record at the same (chrom, pos).
Each genotyped ALT is matched to the catalogue ALT with the same sequence and takes that allele's own ID; REF and
ALTs are written in the catalogue's representation.

Fix against panel/arch3/transfer_id_annotation.py (which built arch3): that version dropped every record whose REF
string differed from the catalogue's. bcftools merge (panel/pangenie_genotyping/scripts/merge_vcfs.sh) trims a base
shared by REF and every ALT, so ~1,500-2,500 large bubbles per chromosome lost all 153 short-read genotypes (e.g.
Chr1:759 catalogue TTT>TGT,TT, merged PanGenie TT>TG,T). Here the trimmed suffix is restored. It also matched IDs to
ALTs by position when ALT strings differed; here they are matched by sequence. A record whose ALTs cannot all be matched
is still dropped and counted.

Why custom: `bcftools annotate -c INFO/ID` mishandles the angle-bracketed graph node IDs.

Usage:
  transfer_id_annotation.py --cactus <annotated catalogue .vcf[.gz]> --pg <genotyped .vcf[.gz]> --out <out.vcf>
"""
import sys
import gzip
import argparse
from collections import defaultdict


def same_alleles_suffix_trimmed(cref, calt, ref, alt):
    """True if REF/ALTs equal the catalogue's REF/ALTs with one shared suffix removed (bcftools merge trims a
    trailing base shared by REF and every ALT)."""
    s = len(cref) - len(ref)
    if s <= 0 or not cref.startswith(ref):
        return False
    tail = cref[-s:]
    A, CA = alt.split(','), calt.split(',')
    return len(A) == len(CA) and all(c.endswith(tail) and c[:-s] == a for c, a in zip(CA, A))


def open_vcf(path):
    if path.endswith('.gz'):
        return gzip.open(path, 'rt')
    return open(path, 'r')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--cactus', required=True, help='cactus annotated VCF (.vcf or .vcf.gz)')
    ap.add_argument('--pg', required=True, help='PG VCF (.vcf or .vcf.gz)')
    ap.add_argument('--out', required=True, help='output VCF (uncompressed)')
    args = ap.parse_args()

    # Build lookup: (chrom, pos) -> (ref, alt_list, id_value)
    print(f'[transfer_id] Reading cactus annotated: {args.cactus}', file=sys.stderr)
    lookup = {}
    n_cactus = 0
    with open_vcf(args.cactus) as f:
        for line in f:
            if line.startswith('#'):
                continue
            parts = line.rstrip('\n').split('\t')
            chrom, pos = parts[0], parts[1]
            ref = parts[3]
            alt = parts[4]  # full ALT string, comma-separated
            # extract INFO/ID
            id_value = None
            for entry in parts[7].split(';'):
                if entry.startswith('ID='):
                    id_value = entry[3:]
                    break
            if id_value is None:
                continue
            lookup[(chrom, pos)] = (ref, alt, id_value)
            n_cactus += 1
    print(f'[transfer_id] Loaded {n_cactus:,} cactus records with INFO/ID', file=sys.stderr)

    # Process PG VCF
    print(f'[transfer_id] Annotating PG: {args.pg}', file=sys.stderr)
    n_pg = 0
    n_matched = 0
    n_no_match = 0
    n_struct_mismatch = 0
    n_suffix_restored = 0
    n_subset = 0
    n_reordered = 0
    header_id_seen = False
    with open_vcf(args.pg) as f, open(args.out, 'w') as out:
        for line in f:
            if line.startswith('##'):
                if line.startswith('##INFO=<ID=ID,'):
                    header_id_seen = True
                out.write(line)
                continue
            if line.startswith('#'):
                # Insert the ID header definition if not already present
                if not header_id_seen:
                    out.write('##INFO=<ID=ID,Number=A,Type=String,Description="Variant IDs per ALT allele.">\n')
                out.write(line)
                continue
            parts = line.rstrip('\n').split('\t')
            chrom, pos = parts[0], parts[1]
            ref = parts[3]
            alt = parts[4]
            n_pg += 1

            key = (chrom, pos)
            if key not in lookup:
                n_no_match += 1
                # DROP record without INFO/ID — convert-to-biallelic.py asserts INFO/ID presence
                continue

            cactus_ref, cactus_alt, cactus_id = lookup[key]
            # Match each PG allele to the catalogue allele with the same sequence. bcftools merge may have trimmed a
            # suffix shared by REF and every ALT (tail), and PG may carry a subset of the catalogue's ALTs (alleles
            # containing N were removed before genotyping); each PG ALT takes the ID of its own catalogue allele.
            tail = cactus_ref[len(ref):] if cactus_ref.startswith(ref) else None
            cat_ids = cactus_id.split(',')
            cat_index = {a: i for i, a in enumerate(cactus_alt.split(','))}
            pg_alts = alt.split(',')
            idx = [cat_index.get(a + tail) for a in pg_alts] if tail is not None else [None]
            if None in idx or len(set(idx)) != len(idx) or len(cat_ids) != len(cat_index):
                n_struct_mismatch += 1
                continue
            if tail:
                n_suffix_restored += 1
            if len(pg_alts) < len(cat_ids):
                n_subset += 1
            elif idx != list(range(len(idx))):
                n_reordered += 1
            parts[3] = cactus_ref
            parts[4] = ','.join(a + tail for a in pg_alts)
            cactus_id = ','.join(cat_ids[i] for i in idx)

            # Insert INFO/ID
            info_parts = parts[7].split(';')
            info_parts = [p for p in info_parts if not p.startswith('ID=')]
            info_parts.append(f'ID={cactus_id}')
            parts[7] = ';'.join(info_parts)
            out.write('\t'.join(parts) + '\n')
            n_matched += 1

    print(f'[transfer_id] PG records processed: {n_pg:,}', file=sys.stderr)
    print(f'[transfer_id] PG records annotated:  {n_matched:,} ({100*n_matched/max(n_pg,1):.1f}%)', file=sys.stderr)
    print(f'[transfer_id] No match in cactus:    {n_no_match:,}', file=sys.stderr)
    print(f'[transfer_id] Structural mismatch:   {n_struct_mismatch:,}', file=sys.stderr)
    print(f'[transfer_id] Suffix-trimmed REF restored: {n_suffix_restored:,}', file=sys.stderr)
    print(f'[transfer_id] ALT subset of catalogue (mapped by sequence): {n_subset:,}', file=sys.stderr)
    print(f'[transfer_id] Same ALTs, different order (mapped by sequence): {n_reordered:,}', file=sys.stderr)


if __name__ == '__main__':
    main()
