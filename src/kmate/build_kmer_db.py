"""`kmate build-kmer-db` — build a Jellyfish k-mer DB from a read pool, once.

Scanning the reads is the expensive step. When the same pool is queried against
several disjoint k-mer sets (one per chromosome), build the DB once here and pass
it to `kmate run --kmer-db <db>`, instead of re-scanning the reads for every
chromosome. Counts are byte-identical to the per-chrom count path (same canonical
hash). See the count-once / query-per-chrom note in kmer_count.build_kmer_db.

With `--kmer-pa-prefix`, only the panel's k-mers are counted (jellyfish --if):
the counts `kmate run` reads are unchanged, but the DB no longer stores every
other k-mer in the reads (mostly sequencing-error singletons), which is most of
the memory and disk of a full count. Such a DB answers only for that panel; use
it with the same `--kmer-pa-prefix` in `kmate run`: the DB's sidecar
`<db>.panel.json` records which k-mers it holds, and `kmate run` refuses a DB
built for another panel or other chromosomes.
"""
from __future__ import annotations
import argparse
import json
import os
import sys
from .kmer_count import build_kmer_db, write_panel_kmer_fasta, panel_db_manifest


def main():
    ap = argparse.ArgumentParser(
        prog="kmate build-kmer-db",
        description="Build a canonical Jellyfish k-mer DB from a read pool (count once, "
                    "then query per chromosome with `kmate run --kmer-db`).")
    ap.add_argument("--reads", required=True, nargs="+",
                    help="FASTQ/FASTA file(s) (plain or .gz), or a single .bam.")
    ap.add_argument("--out", required=True, help="output Jellyfish DB path (e.g. pool.jf)")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--kmer-pa-prefix", default=None,
                    help="count only this panel's k-mers (the prefix given to `kmate run`; "
                         "reads <prefix>_<CHROM>.meta.npz). Strongly recommended: same "
                         "counts, a fraction of the memory.")
    ap.add_argument("--chroms", nargs="+", default=None,
                    help="with --kmer-pa-prefix: chromosomes whose k-mers to count "
                         "(default: every <prefix>_<CHROM>.kmer_pa.npz found).")
    ap.add_argument("--hash-size", default=None,
                    help="initial Jellyfish hash size (auto-grows). Default: sized from "
                         "the panel k-mer count with --kmer-pa-prefix, else 3G. Jellyfish "
                         "allocates it up front (3G takes >15 GB).")
    args = ap.parse_args()
    if args.chroms and not args.kmer_pa_prefix:
        ap.error("--chroms needs --kmer-pa-prefix")
    reads = args.reads if len(args.reads) > 1 else args.reads[0]

    filter_fa = None
    manifest = None
    side = panel_db_manifest(args.out)
    if os.path.exists(side):
        os.remove(side)          # never leave a stale manifest beside a rebuilt DB
    if args.kmer_pa_prefix and args.hash_size:
        print("WARNING: --hash-size is allocated up front even with --kmer-pa-prefix; "
              "omit it to size the hash from the panel.", file=sys.stderr)
    try:
        if args.kmer_pa_prefix:
            filter_fa = args.out + ".panel_kmers.fa"
            manifest = write_panel_kmer_fasta(args.kmer_pa_prefix, filter_fa, args.chroms)
            n = sum(v["n"] for v in manifest.values())
            print(f"Counting only the {n:,} panel k-mers of {sorted(manifest)} "
                  f"under {args.kmer_pa_prefix}")
        db = build_kmer_db(reads, args.out, k=31, threads=args.threads,
                           hash_size=args.hash_size, filter_fa=filter_fa,
                           n_filter=n if manifest else None)
    finally:
        if filter_fa and os.path.exists(filter_fa):
            os.remove(filter_fa)
    if manifest is not None:
        with open(side, "w") as f:
            json.dump({"kmer_pa_prefix": os.path.abspath(args.kmer_pa_prefix),
                       "chroms": manifest}, f, indent=1)
    print(f"Wrote {db}")


if __name__ == "__main__":
    main()
