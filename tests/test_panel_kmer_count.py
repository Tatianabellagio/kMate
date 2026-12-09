"""
Counting only the panel's k-mers (jellyfish --if) gives the counts kMate uses
unchanged, and a panel-only DB refuses queries it was not built for.

  T1 — count_kmers_in_fasta: panel-only == full count, for every panel k-mer
  T2 — build_kmer_db with the panel filter, then query_kmer_db: same counts
  T3 — check_panel_db accepts the matching panel and rejects other k-mers or
       another chromosome; a full-count DB (no manifest) is accepted

Uses the selftest fixture; needs `jellyfish` (kmer-jellyfish) on PATH; seconds.
Run: python tests/test_panel_kmer_count.py
"""
from __future__ import annotations
import json, os, shutil, sys, tempfile
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import numpy as np
from kmate.kmer_count import (count_kmers_in_fasta, build_kmer_db, query_kmer_db,
                              write_panel_kmer_fasta, panel_db_manifest, check_panel_db)

FIX = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src", "kmate", "data", "selftest")
PREFIX = os.path.join(FIX, "kmer_pa")
READS = os.path.join(FIX, "reads.fq.gz")


def _expect_exit(fn):
    try:
        fn()
    except SystemExit:
        return
    raise AssertionError("expected a refusal")


def test_panel_only_counts():
    kmers = list(np.load(PREFIX + "_Chr1.meta.npz", allow_pickle=True)["kmer_index"])
    full = count_kmers_in_fasta(READS, kmers, threads=1, hash_size="1000000", panel_only=False)
    panel = count_kmers_in_fasta(READS, kmers, threads=1, panel_only=True)
    assert panel == full and sum(v > 0 for v in full.values()) > 1000               # T1
    print("  T1 ok")
    d = tempfile.mkdtemp(prefix="pkc_")
    try:
        fa = os.path.join(d, "panel.fa")
        man = write_panel_kmer_fasta(PREFIX, fa)
        db = build_kmer_db(READS, os.path.join(d, "p.jf"), threads=1, filter_fa=fa)
        assert query_kmer_db(db, kmers) == full                                      # T2
        print("  T2 ok")
        with open(panel_db_manifest(db), "w") as f:
            json.dump({"kmer_pa_prefix": PREFIX, "chroms": man}, f)
        check_panel_db(db, "Chr1", kmers)                                            # T3
        _expect_exit(lambda: check_panel_db(db, "Chr1", kmers[:-1]))
        _expect_exit(lambda: check_panel_db(db, "Chr2", kmers))
        db_full = build_kmer_db(READS, os.path.join(d, "f.jf"), threads=1, hash_size="1000000")
        check_panel_db(db_full, "Chr2", kmers)
        print("  T3 ok")
    finally:
        shutil.rmtree(d, ignore_errors=True)


if __name__ == "__main__":
    test_panel_only_counts()
    print("PASS")
