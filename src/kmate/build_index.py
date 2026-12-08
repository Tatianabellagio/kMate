#!/usr/bin/env python -u
"""
Standalone re-implementation of PanGenie-index's kmers.tsv.gz output.

Goal: produce the per-bubble unique-k-mer table that downstream tools
(`src/build_kmer_pa.py`, future hapwater) consume, WITHOUT depending on PanGenie
to build the rest of its 9 GB index.

Validation against PanGenie v4.2.1 on a 2-accession test panel (set_02_rep1,
Chr1:1-2Mb, 3252 variants → 1985 bubbles): 99.4% byte-equivalent (1973/1985
bubbles identical). The remaining 12 bubbles differ only because of a quirk
in PG's `stepwise_unique_kmers` (stepwiseuniquekmercomputer.cpp:9-32) where
`counts[current_kmer] += 1` after the enumeration loop emits a phantom k-mer
with a leading `A` from the uninitialized `jellyfish::mer_dna("")` high bits
when the overhang sequence is exactly k-1 chars. We do NOT reproduce that
bug — our output is semantically more correct.

Reference: Ebler et al. 2022, Nat Genet — "Pangenome-based genome inference
allows efficient and accurate genotyping across a wide spectrum of variant
classes". Algorithm reproduced from `external/pangenie-tools/src/`
under MIT License.

Algorithm (mirrors PanGenie-index):

  1. Parse VCF + reference FASTA.
  2. Cluster variants within (k-1) bp of each other into bubbles. Each bubble's
     "allele" is a haplotype path through the cluster — defined by the unique
     combinations of (allele_idx_at_var1, ..., allele_idx_at_varN) observed
     across founder paths (plus the all-REF path if --add-reference).
  3. Reconstruct each unique allele's sequence: left_flank (k-1 ref bases) +
     allele_v1 + inner_flank_1 (ref between v1 and v2) + ... + allele_vN +
     right_flank (k-1 ref bases). Write to a temp FASTA (path_segments.fasta).
  4. Build a genome-wide canonical-k-mer count via jellyfish on the FASTA.
  5. For each bubble: per-allele canonical k-mers; keep those with
     genomic_count == 1 AND local_count == 1 (unique to one allele within the
     bubble, and not elsewhere in the panel). Round-robin select up to
     --cap-biallelic (default 16) or --cap-multiallelic (default 32) k-mers
     per allele, with per-bubble total cap of max(nr_paths, 301).
  6. Overhang (OPTIONAL — OFF by default; pass --emit-overhang to enable): per
     bubble, for each ±2k flanking region, select up to --overhang-cap (default
     12) unique-genome-wide k-mers. kMate does NOT consume this column (see the
     note at select_overhang_kmers); it is the dominant cost of this script, so
     it is skipped by default.
  7. Write `<prefix>_<chrom>_kmers.tsv.gz` with the same 5-column schema as
     PanGenie-index (column 5 = `nan` when overhang is skipped).

Parameters not in PG:
  --haploid             accept haploid GT (single integer, no `|`). Each sample
                        contributes 1 path instead of 2. Useful for cactus
                        pangenome output.
  --cap-biallelic       per-allele kmer cap in biallelic bubbles (PG: 16)
  --cap-multiallelic    per-allele kmer cap in multi-allelic bubbles (PG: 32)
  --overhang-cap        max kmers per flanking side (PG: 12)
  --no-caps             lift ALL THREE in-bubble caps: per-allele biallelic (16),
                        per-allele multiallelic (32), and the per-bubble total
                        max(nr_paths, 301). Every k-mer that passes the
                        uniqueness filter (genomic_count==1 AND in exactly one
                        allele) is emitted. Does NOT touch --overhang-cap (a
                        separate flanking-region cap). Diagnostic: measures what
                        the caps cost vs PanGenie-parity defaults.
  --no-add-reference    omit the all-REF synthetic path. PG includes it by default.

Validation strategy: byte-compare emitted TSV against PG's on a small panel
(see panel/pangenie_index/archive/test_vs_pangenie.py), and the full-scale
index-parity diff in panel/pangenie_index/scripts/diff_index_vs_pg.py.

Performance (2 Mb Chr1, 1985 bubbles, 4 threads, jellyfish hash 100M):
  PanGenie-index (C++):  ~7 s wall, ~878 MB RSS
  This script (Python):  ~21 s wall, ~846 MB RSS

The dominant bottleneck is Python-level per-kmer iteration in
select_unique_kmers and enumerate_fwd_kmers. Stage 4 therefore runs on
--workers processes in chunks of bubbles, with one `jellyfish query` per chunk
(output identical to the sequential loop). Simulated 2.2 Gbp two-haplotype
panel (10.5 M records, 4.64 M bubbles, benchmarks/build_index_scaling): 20 min
wall on 16 cores (stage 4: 13 min); peak ~49 GB, in the stage-3 jellyfish count.
"""
from __future__ import annotations
import argparse
import gzip
import os
import subprocess
import sys
import tempfile
from collections import OrderedDict, defaultdict
from typing import Iterable, Iterator

import pysam


# ---------------------------------------------------------------------------
# k-mer utilities
# ---------------------------------------------------------------------------

_COMPLEMENT = bytes.maketrans(b"ACGTacgt", b"TGCAtgca")

def revcomp(s: bytes) -> bytes:
    return s.translate(_COMPLEMENT)[::-1]

def canonical(km: bytes) -> bytes:
    rc = revcomp(km)
    return km if km < rc else rc

def enumerate_fwd_kmers(seq: str, k: int) -> Iterator[bytes]:
    """Yield FORWARD k-mers from seq, skipping any window containing non-ACGT.

    PanGenie's `unique_kmers` stores fwd k-mers (built via jellyfish mer_dna
    shift_left, not auto-canonicalized). Canonicalization only happens at the
    moment of querying the genomic jellyfish hash."""
    seq = seq.upper().encode("ascii")
    n = len(seq)
    valid_set = set(b"ACGT")
    last_bad = -1
    for i in range(n):
        if seq[i] not in valid_set:
            last_bad = i
        if i >= k - 1 and last_bad <= i - k:
            yield seq[i - k + 1 : i + 1]


# ---------------------------------------------------------------------------
# VCF + bubble construction
# ---------------------------------------------------------------------------

class Variant:
    __slots__ = ("chrom", "start", "end", "ref", "alts", "paths")
    def __init__(self, chrom, start_0based, ref, alts, paths):
        self.chrom = chrom
        self.start = start_0based
        self.end = start_0based + len(ref)
        self.ref = ref.upper()
        self.alts = [a.upper() for a in alts]
        # paths: list of allele indices, one per haplotype path
        self.paths = paths

    def nr_alleles(self) -> int:
        return 1 + len(self.alts)

    def allele_sequence(self, idx: int) -> str:
        if idx == 0:
            return self.ref
        return self.alts[idx - 1]


def _open_vcf(vcf_path: str):
    """Open VCF for reading; auto-detect .vcf.gz / .bgz (gzip)."""
    if vcf_path.endswith((".gz", ".bgz")):
        return gzip.open(vcf_path, "rt")
    return open(vcf_path, "r")


def parse_vcf_variants(vcf_path: str, ref_fasta: pysam.FastaFile, k: int, haploid: bool, add_reference: bool):
    """Yield Variants from VCF. Validates REF against reference, skips invalid alts.

    Mirrors PanGenie GraphBuilder:
      * skips variants <2k from chrom ends
      * skips variants whose ALTs contain non-ACGT
      * stores paths as (n_samples * ploidy [+ 1 ref]) integer allele indices
    """
    # Map of chrom → length
    chrom_lens = {name: ref_fasta.get_reference_length(name) for name in ref_fasta.references}
    ploidy = 1 if haploid else 2
    n_samples = None
    with _open_vcf(vcf_path) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#"):
                cols = line.rstrip("\n").split("\t")
                n_samples = len(cols) - 9
                if n_samples < 1:
                    raise RuntimeError("VCF has no sample columns")
                continue
            cols = line.rstrip("\n").split("\t")
            chrom = cols[0]
            pos_1based = int(cols[1])
            ref = cols[3].upper()
            alts_field = cols[4]
            # 0-based start (PG semantics)
            start_0 = pos_1based - 1
            end_0 = start_0 + len(ref)

            # validate ALT characters
            valid = True
            for a in alts_field.split(","):
                for c in a.upper():
                    if c not in "ACGT,":
                        valid = False
                        break
                if not valid:
                    break
            if not valid:
                # PG prints a warning here; we mirror that behavior silently
                print(f"  skip variant at {chrom}:{start_0} (non-ACGT ALT)", file=sys.stderr)
                continue

            # chrom-end check (≥2k from start AND ≥2k from end)
            chrom_len = chrom_lens.get(chrom)
            if chrom_len is None:
                continue
            if start_0 < 2 * k or end_0 + 2 * k > chrom_len:
                print(f"  skip variant at {chrom}:{start_0} (too close to chrom end)", file=sys.stderr)
                continue

            # validate REF matches reference. PG itself does not validate REF↔FA;
            # we do, but we tolerate non-ACGT positions (IUPAC codes in FA, or N
            # in VCF where cactus has normalized IUPAC → N). A mismatch in ACGT
            # vs ACGT is still a hard error (real coordinate-system bug).
            ref_obs = ref_fasta.fetch(chrom, start_0, end_0).upper()
            if ref_obs != ref:
                acgt = set("ACGT")
                strict_mismatch = any(
                    (a in acgt) and (b in acgt) and (a != b)
                    for a, b in zip(ref, ref_obs)
                )
                if strict_mismatch or len(ref) != len(ref_obs):
                    raise RuntimeError(
                        f"REF mismatch at {chrom}:{pos_1based}: VCF={ref!r} FA={ref_obs!r}"
                    )

            alts = alts_field.split(",")
            # parse GT field → per-path allele indices
            paths = []
            if add_reference:
                paths.append(0)  # PG adds reference as the first path
            for i in range(9, 9 + n_samples):
                gt = cols[i]
                if haploid:
                    # haploid: gt is a single integer or '.'
                    a = _parse_haploid_allele(gt, alts)
                    paths.append(a)
                else:
                    if "/" in gt:
                        raise RuntimeError(f"Unphased GT at {chrom}:{pos_1based}: {gt}")
                    parts = gt.split("|")
                    if len(parts) != 2:
                        raise RuntimeError(f"GT not diploid at {chrom}:{pos_1based}: {gt}")
                    paths.append(_parse_haploid_allele(parts[0], alts))
                    paths.append(_parse_haploid_allele(parts[1], alts))

            yield Variant(chrom, start_0, ref, alts, paths)


def _parse_haploid_allele(s: str, alts: list[str]) -> int:
    """Return allele index. Missing '.' returns -1 (undefined).
    Caller treats -1 as 'this path passes through an N-allele' (PG behavior:
    adds an N-allele to the variant; we skip such paths for unique-k-mer
    computation since N-containing k-mers are filtered by enumerate_fwd_kmers)."""
    if s == ".":
        return -1
    return int(s)


def cluster_into_bubbles(variants: Iterable[Variant], k: int) -> list[list[Variant]]:
    """Group consecutive Variants whose distance < k-1 into the same bubble.
    Variants must be sorted by (chrom, start). Returns list of bubbles
    (each = list of Variants on the same chrom)."""
    bubbles: list[list[Variant]] = []
    cur: list[Variant] = []
    prev_chrom = None
    prev_end = 0
    for v in variants:
        if (prev_chrom is None) or (prev_chrom != v.chrom) or (v.start - prev_end >= k - 1):
            if cur:
                bubbles.append(cur)
            cur = [v]
        else:
            cur.append(v)
        prev_chrom = v.chrom
        prev_end = v.end
    if cur:
        bubbles.append(cur)
    return bubbles


def enumerate_bubble_alleles(bubble: list[Variant], add_reference: bool):
    """Given a bubble (list of variants whose path-vectors are aligned),
    return:
        unique_alleles: list of tuples (allele_idx_per_variant)
                       Always includes (0,0,...,0) as allele 0 (REF).
        path_to_allele: list[int] mapping each path index → unique-allele index.
    """
    n_paths = len(bubble[0].paths)
    # Sanity check: all variants in bubble must agree on number of paths
    for v in bubble:
        if len(v.paths) != n_paths:
            raise RuntimeError("path-count mismatch within bubble")

    # Build per-path allele combination tuple
    path_to_combo: list[tuple[int, ...]] = []
    for p in range(n_paths):
        combo = tuple(v.paths[p] for v in bubble)
        path_to_combo.append(combo)

    # PG includes (0,0,...,0) by default, even if no path actually has it
    # (it sets path_to_index[ref_path] = {})
    seen = OrderedDict()
    if add_reference:
        seen[tuple(0 for _ in bubble)] = None
    for combo in path_to_combo:
        # Skip combos that touch a missing allele (-1). PG materializes these
        # as a synthetic N-allele which yields zero k-mers anyway; we drop them
        # at enumeration to avoid IndexError in allele_sequence(-1) and to save
        # the wasted FASTA write.
        if -1 in combo:
            continue
        if combo not in seen:
            seen[combo] = None
    unique_alleles = list(seen.keys())

    # path_to_allele kept for parity with prior signature but no longer indexed
    # for missing combos (returns -1 for those). Caller discards it.
    allele_index = {c: i for i, c in enumerate(unique_alleles)}
    path_to_allele = [allele_index.get(c, -1) for c in path_to_combo]
    return unique_alleles, path_to_allele


def build_allele_sequence(
    bubble: list[Variant],
    allele_combo: tuple[int, ...],
    ref_fasta: pysam.FastaFile,
    k: int,
) -> str:
    """Construct the allele sequence: left_flank + variant_seq_1 + inner_flank_1 + ... + right_flank."""
    chrom = bubble[0].chrom
    bubble_start = bubble[0].start
    bubble_end = bubble[-1].end
    # left flank: k-1 bases immediately before bubble start
    left_flank = ref_fasta.fetch(chrom, bubble_start - (k - 1), bubble_start).upper()
    # right flank: k-1 bases immediately after bubble end
    right_flank = ref_fasta.fetch(chrom, bubble_end, bubble_end + (k - 1)).upper()

    parts = [left_flank]
    for i, v in enumerate(bubble):
        parts.append(v.allele_sequence(allele_combo[i]))
        if i < len(bubble) - 1:
            # inner flank between bubble[i].end and bubble[i+1].start
            inner = ref_fasta.fetch(chrom, v.end, bubble[i + 1].start).upper()
            parts.append(inner)
    parts.append(right_flank)
    return "".join(parts)


# ---------------------------------------------------------------------------
# Per-bubble unique-k-mer selection
# ---------------------------------------------------------------------------

def select_unique_kmers(
    bubble_alleles: list[str],
    genomic_kmer_counts,  # callable: list[bytes] -> list[int] (canonical k-mers)
    is_biallelic: bool,
    cap_biallelic: int,
    cap_multiallelic: int,
    k: int,
    no_caps: bool = False,
) -> dict[int, list[bytes]]:
    """Mirror PG's stepwise_unique_kmers + select_kmers logic.

    Returns: { allele_idx → ordered list of canonical k-mers chosen }
    """
    candidates, owners = bubble_candidates(bubble_alleles, k)
    # query jellyfish on the CANONICAL form (jellyfish was built with -C)
    genomic = genomic_kmer_counts([canonical(km) for km in candidates])
    return select_from_counts(candidates, owners, genomic, len(bubble_alleles),
                              is_biallelic, cap_biallelic, cap_multiallelic, no_caps)


def bubble_candidates(bubble_alleles: list[str], k: int) -> tuple[list[bytes], list[int]]:
    """Steps 1-2a of select_unique_kmers: the k-mers that occur exactly once in
    exactly one allele of the bubble, in sorted order, with that allele's index.
    Their genomic counts are looked up separately (one bulk query per chunk of
    bubbles in the parallel path)."""
    # Step 1: for each allele, count FORWARD k-mer occurrences (within-allele).
    # PG enumerates k-mers via jellyfish mer_dna shift_left which does NOT
    # canonicalize. Canonicalization happens only when looking up the genomic
    # count (jellyfish was built with -C). We mirror that exactly.
    occurrences: dict[bytes, list[int]] = defaultdict(list)
    for a_idx, seq in enumerate(bubble_alleles):
        counts: dict[bytes, int] = defaultdict(int)
        for km in enumerate_fwd_kmers(seq, k):
            counts[km] += 1
        # kmer is "unique to this allele" if it appears exactly once in counts;
        # PG keeps k-mers that occur EXACTLY ONCE in the allele AND appear in
        # exactly one allele across the bubble.
        for km, c in counts.items():
            if c == 1:
                occurrences[km].append(a_idx)

    # Step 2: filter to k-mers that (genomic_count == local_count) (i.e. not
    # elsewhere in the panel) AND occur in exactly one allele of this bubble.
    # PG iterates the occurrences map in canonical-k-mer-sorted order
    # (std::map<jellyfish::mer_dna, ...>); we mirror that by sorting keys
    # lexicographically before populating allele_to_kmers, so the per-allele
    # cap picks the same subset of k-mers.
    # k-mers in exactly one allele (local_count 1), looked up together, in order.
    candidates = [km for km in sorted(occurrences.keys()) if len(occurrences[km]) == 1]
    return candidates, [occurrences[km][0] for km in candidates]


def select_from_counts(
    candidates: list[bytes],
    owners: list[int],
    genomic: list[int],
    n_alleles: int,
    is_biallelic: bool,
    cap_biallelic: int,
    cap_multiallelic: int,
    no_caps: bool = False,
) -> dict[int, list[bytes]]:
    """Steps 2b-3 of select_unique_kmers, given each candidate's genomic count."""
    allele_to_kmers: dict[int, list[bytes]] = defaultdict(list)
    for km, a, g in zip(candidates, owners, genomic):
        if g != 1:
            continue   # k-mer occurs elsewhere → skip
        allele_to_kmers[a].append(km)

    # Step 3: round-robin selection up to per-allele cap, with per-bubble total
    max_kmers = cap_biallelic if is_biallelic else cap_multiallelic
    # Per-bubble total cap: max(nr_paths, 301). nr_paths ≈ n_alleles (we don't
    # have the original path count here; use n_alleles which is conservative)
    max_alleles_total = max(n_alleles, 301)
    if no_caps:
        # Lift both the per-allele cap and the per-bubble total. inf works with
        # the while/break conditions below: the loop now terminates only when
        # keep_adding goes False (no unique k-mer left to emit).
        max_kmers = float("inf")
        max_alleles_total = float("inf")

    result: dict[int, list[bytes]] = defaultdict(list)
    nr_selected = 0
    # PG iterates allele_to_kmers in std::map (canonical k-mer-sorted order).
    # We can't reproduce that exactly without jellyfish; for now use insertion
    # order by allele_idx. We'll address strict ordering in validation phase.
    sorted_alleles = sorted(allele_to_kmers.keys())
    keep_adding = True
    while keep_adding and nr_selected < max_alleles_total:
        kmer_added = False
        for a in sorted_alleles:
            if allele_to_kmers[a] and len(result[a]) < max_kmers:
                result[a].append(allele_to_kmers[a].pop(0))
                kmer_added = True
                nr_selected += 1
            if nr_selected >= max_alleles_total:
                break
        keep_adding = kmer_added
    return result


# ---------------------------------------------------------------------------
# Genomic k-mer count via jellyfish
# ---------------------------------------------------------------------------

_NETWORK_FS = {"lustre", "nfs", "nfs4", "gpfs", "beegfs", "cifs", "smb3", "ceph", "fuse.sshfs"}


def _filesystem_type(path: str) -> str | None:
    """Filesystem type of `path` from /proc/mounts (longest matching mount point), or None."""
    try:
        real = os.path.realpath(path)
        best, fstype = "", None
        with open("/proc/mounts") as fh:
            for line in fh:
                parts = line.split()
                if len(parts) >= 3 and (real == parts[1] or real.startswith(parts[1].rstrip("/") + "/")) \
                        and len(parts[1]) > len(best):
                    best, fstype = parts[1], parts[2]
        return fstype
    except OSError:
        return None


class JellyfishCounter:
    """Genome-wide k-mer counts from the `jellyfish` program alone.

    `jellyfish count` builds an on-disk hash of the segment FASTA; one long-lived
    `jellyfish query -i -l` process then loads that hash into its own memory once
    (-l) and answers k-mer queries over a pipe (-i), one count per line, already
    canonicalized (the hash is built with -C). No Python bindings are needed --
    bioconda ships `dna_jellyfish` for Python 3.9-3.12 only -- and no Python dict
    of the genome's k-mers is held.

    Queries are written in chunks of `_CHUNK` and their answers read back before
    the next chunk, so neither pipe buffer can fill and deadlock the two processes.
    """

    _CHUNK = 1000

    def __init__(self, fasta_path: str, k: int, hash_size: int = 100_000_000, threads: int = 4,
                 workdir: str | None = None, start_query: bool = True):
        self.k = k
        self.workdir = workdir or tempfile.mkdtemp(prefix="jf_")
        self.jf_path = os.path.join(self.workdir, "panel.jf")
        self._count(fasta_path, hash_size, threads)
        self._proc = None
        if start_query:
            cmd = ["jellyfish", "query", "-i", "-l", self.jf_path]
            print(f"  [jellyfish] {' '.join(cmd)}", file=sys.stderr)
            self._proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE)

    def _count(self, fasta_path, hash_size, threads):
        cmd = [
            "jellyfish", "count",
            "-m", str(self.k),
            "-s", str(hash_size),
            "-t", str(threads),
            "-C",  # canonical
            "-o", self.jf_path,
            fasta_path,
        ]
        print(f"  [jellyfish] {' '.join(cmd)}", file=sys.stderr)
        subprocess.run(cmd, check=True)

    def get_counts(self, kmers: list[bytes]) -> list[int]:
        """Genome-wide counts for `kmers` (bytes, either orientation), in order."""
        out: list[int] = []
        stdin, stdout = self._proc.stdin, self._proc.stdout
        for s0 in range(0, len(kmers), self._CHUNK):
            chunk = kmers[s0:s0 + self._CHUNK]
            stdin.write(b"\n".join(chunk) + b"\n")
            stdin.flush()
            for _ in chunk:
                line = stdout.readline()
                if not line:
                    raise RuntimeError(f"`jellyfish query` on {self.jf_path} exited "
                                       f"(code {self._proc.poll()}) mid-query")
                out.append(int(line))
        return out

    def get_count(self, kmer: bytes) -> int:
        """Genome-wide count for one k-mer."""
        return self.get_counts([kmer])[0]

    def close(self) -> None:
        if self._proc is not None and self._proc.poll() is None:
            self._proc.stdin.close()
            self._proc.wait()


def jellyfish_counts_bulk(jf_path: str, kmers: list[bytes]) -> list[int]:
    """Genome-wide counts for `kmers` (canonical), in order, from one
    `jellyfish query -i` run over all of them.

    Without -l the hash is memory-mapped, not loaded, so several worker
    processes querying the same file share one copy in the page cache (keep the
    file on node-local disk). One process per call: its start-up is negligible
    against the thousands of bubbles a call covers. The queries go in through a
    temporary file next to the hash, so only stdout is a pipe (no select loop,
    no deadlock)."""
    if not kmers:
        return []
    with tempfile.TemporaryFile(dir=os.path.dirname(jf_path) or None) as q:
        q.write(b"\n".join(kmers) + b"\n")
        q.seek(0)
        p = subprocess.run(["jellyfish", "query", "-i", jf_path], stdin=q,
                           stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if p.returncode != 0:
        raise RuntimeError(f"`jellyfish query` on {jf_path} failed (code {p.returncode}): "
                           f"{p.stderr.decode(errors='replace')[:500]}")
    out = p.stdout.split()
    if len(out) != len(kmers):
        raise RuntimeError(f"`jellyfish query` on {jf_path} answered {len(out)} of "
                           f"{len(kmers)} k-mers")
    return [int(x) for x in out]


# Upper bound on the allele sequence in one stage-4 chunk (see run_stage4_parallel).
CHUNK_MAX_BASES = 2_000_000

# Stage-4 settings in each worker (jellyfish hash, k, caps), set by _s4_init.
_S4: dict = {}


def _s4_init(cfg: dict) -> None:
    _S4.clear()
    _S4.update(cfg)


def _stage4_chunk(payload: list[tuple[str, int, int, list[str], bool]]) -> list[tuple[str, str]]:
    """Stage 4 for one chunk of bubbles, each (chrom, start, end, allele
    sequences, is_biallelic): candidates per bubble, one genomic-count query for
    the whole chunk, then the same selection as select_unique_kmers. Returns
    (chrom, TSV line) per bubble, in order. The chunk travels with the task, so a
    worker holds only its own chunk, never the whole panel."""
    S = _S4
    k = S["k"]
    per_bubble = []
    query: list[bytes] = []
    for _, _, _, allele_seqs, _ in payload:
        cands, owners = bubble_candidates(allele_seqs, k)
        per_bubble.append((cands, owners))
        query.extend(canonical(km) for km in cands)
    genomic = jellyfish_counts_bulk(S["jf_path"], query)
    lines = []
    pos = 0
    for (chrom, bstart, bend, allele_seqs, is_biallelic), (cands, owners) in zip(payload, per_bubble):
        g = genomic[pos:pos + len(cands)]
        pos += len(cands)
        selected = select_from_counts(
            cands, owners, g, len(allele_seqs), is_biallelic,
            S["cap_biallelic"], S["cap_multiallelic"], S["no_caps"])
        flat = []
        for a in sorted(selected.keys()):
            flat.extend(selected[a])
        kmers_str = b",".join(flat).decode("ascii") if flat else "nan"
        lines.append((chrom, f"{chrom}\t{bstart}\t{bend}\t{kmers_str}\tnan\n"))
    return lines


def _fmt_secs(s: float) -> str:
    s = int(s)
    return f"{s // 3600}h{(s % 3600) // 60:02d}m" if s >= 3600 else f"{s // 60}m{s % 60:02d}s"


def run_stage4_parallel(bubbles, alleles, combos, jf_path, out_prefix, k,
                        cap_biallelic, cap_multiallelic, no_caps,
                        workers: int, chunk: int, progress_every: int) -> None:
    """Stage 4 without --emit-overhang: chunks of bubbles over `workers`
    processes, written in bubble order. Output is identical to the sequential
    loop (same selection functions, same order); only the gzip level differs.

    Memory: workers come from a fork server, so they do not inherit this
    process's panel (forked children copy it page by page as refcounts and the
    garbage collector touch it: 16 workers OOM-killed a 60 GB job at 2.2 Gbp).
    Each task carries its own chunk, and at most 2 x workers chunks are in
    flight, so the extra memory is bounded by the chunk size, not the panel.
    A worker that dies raises BrokenProcessPool here instead of hanging."""
    import multiprocessing as mp
    import time
    from collections import deque
    from concurrent.futures import ProcessPoolExecutor
    cfg = dict(jf_path=jf_path, k=k, cap_biallelic=cap_biallelic,
               cap_multiallelic=cap_multiallelic, no_caps=no_caps)
    n = len(bubbles)

    def payloads():
        # A chunk closes at `chunk` bubbles or CHUNK_MAX_BASES of allele sequence,
        # whichever comes first: worker memory follows the chunk's k-mers (~235 B
        # each), and runs of large SV bubbles would otherwise make chunks of GBs.
        cur, bases = [], 0
        for b in range(n):
            cur.append((bubbles[b][0].chrom, bubbles[b][0].start, bubbles[b][-1].end,
                        alleles[b], len(combos[b]) == 2))
            bases += sum(len(a) for a in alleles[b])
            if len(cur) >= chunk or bases >= CHUNK_MAX_BASES:
                yield cur
                cur, bases = [], 0
        if cur:
            yield cur

    header = b"#chromosome\tstart\tend\tunique_kmers\tunique_kmers_overhang\n"
    outs: dict[str, gzip.GzipFile] = {}
    t0 = time.time()
    done, next_report = 0, progress_every

    def write(lines):
        run_chrom, buf = None, []
        for chrom, line in lines + [(None, "")]:
            if chrom != run_chrom:
                if buf:
                    outs[run_chrom].write("".join(buf).encode("ascii"))
                buf = []
                run_chrom = chrom
                if chrom is not None and chrom not in outs:
                    # written under a .partial name, renamed only once every bubble is out
                    f = gzip.open(f"{out_prefix}_{chrom}_kmers.tsv.gz.partial", "wb", compresslevel=6)
                    f.write(header)
                    outs[chrom] = f
            buf.append(line)

    def results():
        if workers <= 1:
            _s4_init(cfg)
            for p in payloads():
                yield _stage4_chunk(p)
            return
        with ProcessPoolExecutor(max_workers=workers, mp_context=mp.get_context("forkserver"),
                                 initializer=_s4_init, initargs=(cfg,)) as ex:
            pending: deque = deque()
            try:
                for p in payloads():
                    pending.append(ex.submit(_stage4_chunk, p))
                    if len(pending) >= 2 * workers:
                        yield pending.popleft().result()
                while pending:
                    yield pending.popleft().result()
            except BaseException:
                for f in pending:
                    f.cancel()
                raise

    try:
        for lines in results():
            write(lines)
            done += len(lines)
            if done >= next_report or done == n:
                el = time.time() - t0
                rate = done / el if el > 0 else 0.0
                eta = (n - done) / rate if rate > 0 else 0.0
                print(f"  {done:,}/{n:,} bubbles ({100 * done / n:.1f}%), "
                      f"{rate:,.0f} bubbles/s, elapsed {_fmt_secs(el)}, ETA {_fmt_secs(eta)}",
                      file=sys.stderr, flush=True)
                next_report = done + progress_every
    finally:
        for f in outs.values():
            f.close()
        if done != n:            # failed or interrupted: leave no partial index behind
            for chrom in outs:
                try:
                    os.remove(f"{out_prefix}_{chrom}_kmers.tsv.gz.partial")
                except OSError:
                    pass
    if done != n:
        raise RuntimeError(f"stage 4 wrote {done:,} of {n:,} bubbles")
    for chrom in outs:
        final = f"{out_prefix}_{chrom}_kmers.tsv.gz"
        os.replace(final + ".partial", final)


# ---------------------------------------------------------------------------
# Overhang flanking-kmer selection
# ---------------------------------------------------------------------------

def select_overhang_kmers(
    bubble_chrom: str,
    bubble_start: int,
    bubble_end: int,
    prev_bubble_end: int,    # 0 if no prev bubble on this chrom
    next_bubble_start: int,  # chrom length if no next bubble on this chrom
    ref_fasta: pysam.FastaFile,
    k: int,
    overhang_size: int,
    overhang_cap: int,
    genomic_kmer_count,
) -> list[bytes]:
    """For each side (left, right) flank, select up to `overhang_cap` k-mers
    unique genome-wide. PG clips the overhang to the adjacent bubble's
    boundary so the same ref region is never counted in two bubbles.

    NOTE (kMate): RETAINED but DISABLED by default. The `unique_kmers_overhang`
    column this produces is used by PanGenie's own genotyper (local coverage
    anchoring), but kMate's K_pa (src/build_kmer_pa.py) reads only the
    within-bubble `unique_kmers` column and ignores this one. It is the dominant
    per-bubble cost, so the driver calls it only when --emit-overhang is passed
    (kept for PanGenie-format parity / the index-vs-PG validation)."""
    # left: max(bubble_start - overhang_size, prev_bubble_end) .. bubble_start
    left_start = max(bubble_start - overhang_size, prev_bubble_end)
    left_seq = ref_fasta.fetch(bubble_chrom, left_start, bubble_start).upper()
    # right: bubble_end .. min(bubble_end + overhang_size, next_bubble_start)
    right_end = min(bubble_end + overhang_size, next_bubble_start)
    right_seq = ref_fasta.fetch(bubble_chrom, bubble_end, right_end).upper()

    out: list[bytes] = []
    for seq in (left_seq, right_seq):
        # PG enumerates fwd k-mers; canonicalize only at jellyfish lookup time.
        counts: dict[bytes, int] = defaultdict(int)
        for km in enumerate_fwd_kmers(seq, k):
            counts[km] += 1
        selected = 0
        for km in sorted(counts.keys()):   # PG uses std::map iteration order
            if selected >= overhang_cap:
                break
            if counts[km] != 1:
                continue
            if genomic_kmer_count(canonical(km)) != 1:
                continue
            out.append(km)
            selected += 1
    return out


# ---------------------------------------------------------------------------
# Orchestration
# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("--vcf", required=True, help="Input VCF (uncompressed)")
    ap.add_argument("--ref", required=True, help="Reference FASTA")
    ap.add_argument("--out", required=True, help="Output prefix")
    ap.add_argument("-k", "--kmer-size", type=int, default=31)
    ap.add_argument("--haploid", action="store_true", help="Accept haploid GTs (e.g. cactus output)")
    ap.add_argument("--no-add-reference", action="store_true", help="Omit synthetic REF path (PG includes by default)")
    ap.add_argument("--cap-biallelic", type=int, default=16)
    ap.add_argument("--cap-multiallelic", type=int, default=32)
    ap.add_argument("--overhang-cap", type=int, default=12)
    ap.add_argument("--emit-overhang", action="store_true",
                    help="also compute the unique_kmers_overhang (flanking) column. "
                         "OFF by default: kMate's build_kmer_pa.py does not use it and "
                         "computing it is the dominant cost of this script. Enable only to "
                         "reproduce PanGenie-format parity / the index-vs-PG validation.")
    ap.add_argument("--no-caps", action="store_true",
                    help="lift the per-allele biallelic/multiallelic caps AND the "
                         "per-bubble total cap (overhang cap unaffected)")
    ap.add_argument("--workers", type=int, default=None,
                    help="processes for the unique-k-mer step (stage 4), which dominates the "
                         "run time on large panels. Default: the CPUs available to this job. "
                         "The output does not depend on it. Ignored with --emit-overhang.")
    ap.add_argument("--chunk-bubbles", type=int, default=2000,
                    help="bubbles per stage-4 work unit (one jellyfish query per unit)")
    ap.add_argument("--progress-every", type=int, default=100_000,
                    help="print stage-4 progress (bubbles/s, ETA) every this many bubbles")
    ap.add_argument("--jellyfish-threads", type=int, default=4)
    ap.add_argument("--jellyfish-hash", type=int, default=100_000_000)
    ap.add_argument("--keep-tempfiles", action="store_true")
    ap.add_argument("--tmp-dir", default=None,
                    help="where to put the temporary files (the segment FASTA and the jellyfish "
                         "hash, ~2x the genome size per assembly set; ~10 GB for 135 Arabidopsis "
                         "assemblies). The hash is memory-mapped and queried at random, so use "
                         "node-local disk: on a network filesystem (Lustre, NFS) this step can "
                         "run many times slower. Default: next to --out (<out>_tmp)")
    args = ap.parse_args()
    if args.chunk_bubbles < 1:
        ap.error("--chunk-bubbles must be at least 1")
    if args.progress_every < 1:
        ap.error("--progress-every must be at least 1")

    add_reference = not args.no_add_reference
    k = args.kmer_size
    overhang_size = 2 * k
    if args.workers is None:
        try:
            args.workers = len(os.sched_getaffinity(0))
        except AttributeError:
            args.workers = os.cpu_count() or 1
    args.workers = max(1, args.workers)
    out_dir = os.path.dirname(args.out)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    import time
    t_run = time.time()
    t_stage = [time.time()]

    def stage(msg):
        now = time.time()
        print(f"{msg}  (previous stage {_fmt_secs(now - t_stage[0])}, "
              f"total {_fmt_secs(now - t_run)})", file=sys.stderr, flush=True)
        t_stage[0] = now

    print(f"[init] vcf={args.vcf} ref={args.ref} k={k} haploid={args.haploid} "
          f"add_ref={add_reference} no_caps={args.no_caps}", file=sys.stderr)

    ref_fasta = pysam.FastaFile(args.ref)

    # 1. parse + cluster
    stage("[stage 1] parsing VCF + building bubbles")
    variants = list(parse_vcf_variants(args.vcf, ref_fasta, k, args.haploid, add_reference))
    print(f"  {len(variants)} variants accepted", file=sys.stderr)
    bubbles = cluster_into_bubbles(variants, k)
    print(f"  {len(bubbles)} bubbles", file=sys.stderr)

    # 2. enumerate alleles + write path_segments.fasta (input to jellyfish)
    stage("[stage 2] enumerating alleles + writing path_segments FASTA")
    if args.tmp_dir:
        os.makedirs(args.tmp_dir, exist_ok=True)
        workdir = tempfile.mkdtemp(prefix="kmate_index_", dir=args.tmp_dir)
    else:
        workdir = args.out + "_tmp"
        os.makedirs(workdir, exist_ok=True)
    fs = _filesystem_type(workdir)
    print(f"  temporary files: {workdir} ({fs or 'unknown filesystem'})", file=sys.stderr)
    if fs in _NETWORK_FS:
        print(f"  WARNING: {workdir} is on a network filesystem ({fs}). The jellyfish hash is "
              f"memory-mapped and queried at random, which can make the unique-k-mer step "
              f"crawl. Pass --tmp-dir on node-local disk.", file=sys.stderr)
    segments_fasta = os.path.join(workdir, "path_segments.fasta")
    # Pre-compute all bubble alleles so we can stream once for jellyfish
    # and once again for unique-kmer selection.
    bubble_alleles_all: list[list[str]] = []     # per bubble: list of allele sequences
    bubble_unique_combos_all: list[list[tuple]] = []  # per bubble: list of allele-combo tuples (in same order)

    with open(segments_fasta, "w") as fa:
        prev_end = {}  # per chrom
        for bidx, bubble in enumerate(bubbles):
            chrom = bubble[0].chrom
            bubble_start = bubble[0].start
            bubble_end = bubble[-1].end
            # write reference unitig from prev_end to bubble_start (inter-bubble)
            if chrom not in prev_end:
                prev_end[chrom] = 0
            ref_unitig = ref_fasta.fetch(chrom, prev_end[chrom], bubble_start).upper()
            fa.write(f">{chrom}_reference_{bubble_start}\n{ref_unitig}\n")
            unique_combos, _ = enumerate_bubble_alleles(bubble, add_reference)
            allele_seqs = []
            for a_idx, combo in enumerate(unique_combos):
                seq = build_allele_sequence(bubble, combo, ref_fasta, k)
                allele_seqs.append(seq)
                fa.write(f">{chrom}_{bubble_start}_{a_idx}\n{seq}\n")
            bubble_alleles_all.append(allele_seqs)
            bubble_unique_combos_all.append(unique_combos)
            prev_end[chrom] = bubble_end
        # tail unitigs per chrom
        for c, end in prev_end.items():
            chrom_len = ref_fasta.get_reference_length(c)
            ref_tail = ref_fasta.fetch(c, end, chrom_len).upper()
            fa.write(f">{c}_reference_end\n{ref_tail}\n")
    print(f"  {segments_fasta}", file=sys.stderr)

    # 3. jellyfish count + a `jellyfish query` process holding the hash in memory
    stage("[stage 3] jellyfish count + open query handle")
    jf = JellyfishCounter(segments_fasta, k, args.jellyfish_hash, args.jellyfish_threads, workdir,
                          start_query=args.emit_overhang)

    # 4. per-bubble unique kmer + overhang → emit TSV per chrom
    if not args.emit_overhang:
        stage(f"[stage 4] selecting unique kmers + writing TSV ({len(bubbles):,} bubbles, "
              f"{args.workers} workers)")
        run_stage4_parallel(bubbles, bubble_alleles_all, bubble_unique_combos_all, jf.jf_path,
                            args.out, k, args.cap_biallelic, args.cap_multiallelic, args.no_caps,
                            args.workers, args.chunk_bubbles, args.progress_every)
        jf.close()
        if not args.keep_tempfiles:
            import shutil
            shutil.rmtree(workdir, ignore_errors=True)
        stage("[done]")
        return

    # --emit-overhang: the original sequential loop (PanGenie-parity validation only)
    stage("[stage 4] selecting unique kmers + overhang + writing TSV (sequential)")
    # one TSV per chrom (matching PG's layout)
    per_chrom_out: dict[str, gzip.GzipFile] = {}
    header = b"#chromosome\tstart\tend\tunique_kmers\tunique_kmers_overhang\n"

    # Precompute per-chrom bubble index for prev/next lookups in overhang clip.
    # Only needed when --emit-overhang (see the overhang note in the loop below).
    chrom_bubble_indices: dict[str, list[int]] = defaultdict(list)
    if args.emit_overhang:
        for bidx, bubble in enumerate(bubbles):
            chrom_bubble_indices[bubble[0].chrom].append(bidx)

    for bidx, bubble in enumerate(bubbles):
        chrom = bubble[0].chrom
        out_fn = f"{args.out}_{chrom}_kmers.tsv.gz"
        if chrom not in per_chrom_out:
            f = gzip.open(out_fn, "wb")
            f.write(header)
            per_chrom_out[chrom] = f
        bstart = bubble[0].start
        bend = bubble[-1].end

        unique_combos = bubble_unique_combos_all[bidx]
        is_biallelic = (len(unique_combos) == 2)
        allele_seqs = bubble_alleles_all[bidx]
        selected = select_unique_kmers(
            allele_seqs, jf.get_counts, is_biallelic,
            args.cap_biallelic, args.cap_multiallelic, k,
            no_caps=args.no_caps,
        )
        # flatten selection (per-allele list of k-mers) into a CSV
        # PG order: iterate allele_to_kmers ascending by allele idx; within
        # each allele, the order is queue-pop (which preserves jellyfish/map
        # canonical-k-mer order from `select_kmers`).
        flat = []
        for a in sorted(selected.keys()):
            flat.extend(selected[a])
        kmers_str = b",".join(flat).decode("ascii") if flat else "nan"

        # --- Overhang (flanking) k-mers: SKIPPED by default. -----------------
        # kMate's K_pa (src/build_kmer_pa.py) reads only column 4 (`unique_kmers`)
        # and discards column 5 (`unique_kmers_overhang`), so computing the column
        # is pure waste for our pipeline — and it is the dominant cost of this
        # script (the per-bubble flanking scan plus the O(n^2) prev/next-bubble
        # lookups it requires). We skip it unless --emit-overhang is given (kept
        # for PanGenie-format parity / the index-vs-PG validation). The `nan`
        # sentinel preserves the 5-column schema and build_kmer_pa's p[4] parse.
        if args.emit_overhang:
            # Determine prev/next bubble bounds ON THIS CHROM for overhang clipping
            bidx_in_chrom = chrom_bubble_indices[chrom]
            pos_in_chrom = bidx_in_chrom.index(bidx)
            if pos_in_chrom == 0:
                prev_bubble_end = 0
            else:
                prev_b = bubbles[bidx_in_chrom[pos_in_chrom - 1]]
                prev_bubble_end = prev_b[-1].end
            if pos_in_chrom == len(bidx_in_chrom) - 1:
                next_bubble_start = ref_fasta.get_reference_length(chrom)
            else:
                next_b = bubbles[bidx_in_chrom[pos_in_chrom + 1]]
                next_bubble_start = next_b[0].start
            overhang_kmers = select_overhang_kmers(
                chrom, bstart, bend, prev_bubble_end, next_bubble_start,
                ref_fasta, k, overhang_size, args.overhang_cap, jf.get_count
            )
            oh_str = b",".join(overhang_kmers).decode("ascii") if overhang_kmers else "nan"
        else:
            oh_str = "nan"

        line = f"{chrom}\t{bstart}\t{bend}\t{kmers_str}\t{oh_str}\n"
        per_chrom_out[chrom].write(line.encode("ascii"))
    for f in per_chrom_out.values():
        f.close()

    jf.close()

    # cleanup
    if not args.keep_tempfiles:
        import shutil
        shutil.rmtree(workdir, ignore_errors=True)

    print("[done]", file=sys.stderr)


if __name__ == "__main__":
    main()
