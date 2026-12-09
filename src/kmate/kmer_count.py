"""
K-mer counter for pool-seq BAMs against a fixed query k-mer set.

Wraps Jellyfish 2.x. Two-step:
  1. jellyfish count: build hash from BAM-derived FASTQ (samtools fastq pipe)
  2. jellyfish query: get counts for each k-mer in the query list

Returns a dict {kmer_str: count}. Reverse complements are handled via
jellyfish's canonical mode (--canonical, -C).

Panel-only counting (default): jellyfish is given the query k-mers as an input
filter (`--if`), so its hash holds only those k-mers instead of every distinct
k-mer in the reads (mostly sequencing-error singletons). The counts of the query
k-mers are identical either way, because kMate never reads any other k-mer; only
memory, the DB size and the time change. The hash is then sized from the number
of query k-mers, and `hash_size` applies only when `panel_only=False`.

Usage:
    counts = count_kmers_in_bam(bam_path, query_kmers, k=31)

For batch use across many samples sharing the same query set, prefer
count_kmers_batch() which reuses the query file.
"""
from __future__ import annotations
import os, sys, subprocess, tempfile, shutil
from pathlib import Path


def _resolve_tool(name: str) -> str:
    """Locate an external binary robustly across cluster/env changes.

    Order: (1) the same env as the running Python interpreter (the driver runs
    under `kmate`, which ships jellyfish + samtools), (2) PATH, (3) bare name
    (let the shell resolve). Replaces the previous hardcoded Carnegie-era paths
    (`envs/pangenie`, `envs/sequencing_pipeline`) that broke after the migration.
    Override with env vars KMATE_JELLYFISH / KMATE_SAMTOOLS if needed.
    """
    env_override = os.environ.get(f"KMATE_{name.upper()}")
    if env_override:
        return env_override
    cand = os.path.join(os.path.dirname(sys.executable), name)
    if os.path.exists(cand):
        return cand
    return shutil.which(name) or name


JELLYFISH = _resolve_tool("jellyfish")
SAMTOOLS = _resolve_tool("samtools")


def _write_query_fasta(kmers: list[str], path: str) -> None:
    """Write k-mers as a FASTA for jellyfish query input."""
    with open(path, "w") as f:
        for i, k in enumerate(kmers):
            f.write(f">k{i}\n{k}\n")


def filtered_hash_size(n_kmers: int) -> str:
    """Jellyfish -s for a panel-only count: room for the n filter k-mers.

    Jellyfish preallocates the whole hash up front (-s 3G alone takes >15 GB
    before reading a base), so the unfiltered production default must not be
    reused here. It grows the hash itself if this is short, so the size is not
    a correctness parameter.
    """
    return str(max(int(n_kmers * 1.25), 1_000_000))


def _count_cmd(k: int, hash_size: str, threads: int, jf_db: str,
               filter_fa: str | None, inputs: str) -> str:
    """`jellyfish count` command line; `--if filter_fa` restricts the hash to
    the k-mers in that FASTA (canonicalised, like every k-mer under -C)."""
    filt = f"--if {filter_fa} " if filter_fa else ""
    return (f"{JELLYFISH} count -m {k} -s {hash_size} -t {threads} -C "
            f"{filt}-o {jf_db} {inputs}")


def _kmer_digest(kmers) -> str:
    """sha1 of one chromosome's panel k-mers, in order (fixed-width unicode
    bytes; ~1 s for 11 M k-mers, so `kmate run` can afford it per chrom)."""
    import hashlib
    import numpy as np
    a = np.ascontiguousarray(np.asarray(kmers, dtype=str))
    if a.size == 0:
        return hashlib.sha1(b"").hexdigest()
    return hashlib.sha1(memoryview(a).cast("B")).hexdigest()


def write_panel_kmer_fasta(kmer_pa_prefix: str, out_fa: str,
                           chroms: list[str] | None = None) -> dict[str, dict]:
    """Write the k-mers of a panel's k-mer matrices as one FASTA (jellyfish --if).

    Reads `kmer_index` from `<prefix>_<chrom>.meta.npz` for each chromosome
    (every `<prefix>_<chrom>.meta.npz` with a matching `.kmer_pa.npz` when
    `chroms` is None), one chromosome at a time so the whole panel is never held
    in memory. Returns {chrom: {"n": k-mers, "sha1": digest}}, the manifest
    `panel_db_manifest` stores next to the DB. Raises if no meta file is found
    or the panel holds no k-mers, so a wrong prefix cannot silently produce an
    empty filter. A glob over a shorter, wrong prefix can still match another
    panel; the manifest check in `kmate run` catches that.
    """
    import glob
    import numpy as np
    if chroms is None:
        pat = glob.escape(kmer_pa_prefix) + "_*.meta.npz"
        metas = sorted(m for m in glob.glob(pat)
                       if os.path.exists(m[:-len(".meta.npz")] + ".kmer_pa.npz"))
        chroms = [m[len(kmer_pa_prefix) + 1:-len(".meta.npz")] for m in metas]
    else:
        metas = [f"{kmer_pa_prefix}_{c}.meta.npz" for c in chroms]
        missing = [m for m in metas if not os.path.exists(m)]
        if missing:
            raise FileNotFoundError(f"missing k-mer matrix meta: {missing}")
    if not metas:
        raise FileNotFoundError(
            f"no {kmer_pa_prefix}_<CHROM>.meta.npz with a matching .kmer_pa.npz")
    manifest: dict[str, dict] = {}
    n = 0
    with open(out_fa, "w") as f:
        for c, m in zip(chroms, metas):
            kmers = np.load(m, allow_pickle=True)["kmer_index"]
            for km in kmers:
                f.write(f">k{n}\n{km}\n")
                n += 1
            manifest[c] = {"n": int(len(kmers)), "sha1": _kmer_digest(kmers)}
    if n == 0:
        raise ValueError(f"panel k-mer matrices under {kmer_pa_prefix} hold no k-mers")
    return manifest


def panel_db_manifest(jf_db: str) -> str:
    """Sidecar of a panel-only DB: which chromosomes' k-mers it holds."""
    return jf_db + ".panel.json"


def check_panel_db(jf_db: str, chrom: str, kmer_index) -> None:
    """Refuse to query a panel-only DB with k-mers it was not built for.

    A DB counted with --if answers 0 for every k-mer outside its filter, so a
    DB built for another panel, or for other chromosomes, would give silent
    zeros (all-NaN output, or a plausible but biased fit when the panels
    overlap). A DB without a manifest was counted over all read k-mers and is
    valid for any panel.
    """
    import json
    side = panel_db_manifest(jf_db)
    if not os.path.exists(side):
        return
    with open(side) as f:
        man = json.load(f)["chroms"]
    if chrom not in man:
        raise SystemExit(f"ERROR: {jf_db} holds only the panel k-mers of "
                         f"{sorted(man)}; rebuild it with {chrom} "
                         f"(kmate build-kmer-db --kmer-pa-prefix ... ).")
    if man[chrom]["n"] != len(kmer_index) or man[chrom]["sha1"] != _kmer_digest(kmer_index):
        raise SystemExit(f"ERROR: {jf_db} was built for different {chrom} panel "
                         f"k-mers than --kmer-pa-prefix holds; rebuild it with "
                         f"this --kmer-pa-prefix.")


def count_kmers_in_bam(
    bam: str,
    query_kmers: list[str],
    k: int = 31,
    threads: int = 4,
    hash_size: str = "100M",
    workdir: str | None = None,
    keep_workdir: bool = False,
    panel_only: bool = True,
) -> dict[str, int]:
    """Count occurrences of each query k-mer in a BAM's reads.

    Args:
        bam:           path to indexed BAM
        query_kmers:   list of k-mer strings (length k)
        k:             k-mer length (default 31, PanGenie default)
        threads:       jellyfish threads
        hash_size:     initial Jellyfish hash size (e.g. "100M" or "1G"); used
                       only when panel_only=False
        panel_only:    count only the query k-mers (jellyfish --if); same counts,
                       a fraction of the memory
        workdir:       optional working dir; if None, uses a tempdir
        keep_workdir:  if True, don't delete the working dir on exit (debug)

    Returns:
        dict {kmer: count}. Counts are sums over forward+reverse complement
        because jellyfish operates in canonical mode.
    """
    assert all(len(s) == k for s in query_kmers), f"all k-mers must have length {k}"
    assert os.path.exists(bam), f"missing BAM: {bam}"

    if workdir is None:
        workdir = tempfile.mkdtemp(prefix="kmer_count_")
    Path(workdir).mkdir(parents=True, exist_ok=True)

    jf_db = os.path.join(workdir, "counts.jf")
    query_fa = os.path.join(workdir, "query.fa")
    _write_query_fasta(query_kmers, query_fa)

    try:
        # 1. Stream BAM reads to jellyfish via samtools fastq.
        #    Use generator process with bash for the pipe; samtools fastq writes
        #    interleaved fastq to stdout, which jellyfish reads from /dev/fd/0.
        filt = query_fa if panel_only else None
        hs = filtered_hash_size(len(query_kmers)) if panel_only else hash_size
        cmd_count = (
            f"{SAMTOOLS} fastq -F 0x900 {bam} 2>/dev/null | "
            + _count_cmd(k, hs, threads, jf_db, filt, "/dev/fd/0")
        )
        rc = subprocess.run(cmd_count, shell=True, executable="/bin/bash",
                             capture_output=True, text=True)
        if rc.returncode != 0:
            raise RuntimeError(f"jellyfish count failed:\n{rc.stderr}")

        # 2. Query each k-mer.
        cmd_query = f"{JELLYFISH} query {jf_db} -s {query_fa}"
        rc = subprocess.run(cmd_query, shell=True, capture_output=True, text=True)
        if rc.returncode != 0:
            raise RuntimeError(f"jellyfish query failed:\n{rc.stderr}")

        # Output format: "<kmer> <count>" per line
        result: dict[str, int] = {}
        for line in rc.stdout.strip().split("\n"):
            if not line: continue
            parts = line.split()
            if len(parts) >= 2:
                result[parts[0]] = int(parts[1])
        # Make sure every query k-mer is in the dict (jellyfish skips zeros sometimes)
        for kmer in query_kmers:
            result.setdefault(kmer, 0)
        return result
    finally:
        if not keep_workdir:
            shutil.rmtree(workdir, ignore_errors=True)


def count_kmers_in_fasta(
    fasta: str | list[str],
    query_kmers: list[str],
    k: int = 31,
    threads: int = 4,
    hash_size: str = "100M",
    panel_only: bool = True,
) -> dict[str, int]:
    """Same as count_kmers_in_bam but takes a FASTA/FASTQ (or list of them) directly.

    Supports gzipped input via jellyfish's `--generator` flag (we use a small
    bash wrapper to zcat-pipe gz files). `hash_size` and `panel_only` as in
    count_kmers_in_bam.
    """
    if isinstance(fasta, str):
        files = [fasta]
    else:
        files = list(fasta)
    has_gz = any(f.endswith(".gz") for f in files)
    with tempfile.TemporaryDirectory() as workdir:
        jf_db = os.path.join(workdir, "counts.jf")
        query_fa = os.path.join(workdir, "query.fa")
        _write_query_fasta(query_kmers, query_fa)
        filt = query_fa if panel_only else None
        hs = filtered_hash_size(len(query_kmers)) if panel_only else hash_size

        files_arg = " ".join(f'"{f}"' for f in files)
        if has_gz:
            # Stream all inputs through zcat (handles plain + gzipped)
            cmd = (f"set -o pipefail; for f in {files_arg}; do "
                   f"  if [[ \"$f\" == *.gz ]]; then zcat \"$f\"; else cat \"$f\"; fi; "
                   f"done | " + _count_cmd(k, hs, threads, jf_db, filt, "/dev/fd/0"))
            rc = subprocess.run(cmd, shell=True, executable="/bin/bash",
                                 capture_output=True, text=True)
        else:
            rc = subprocess.run(
                _count_cmd(k, hs, threads, jf_db, filt, files_arg),
                shell=True, capture_output=True, text=True
            )
        if rc.returncode != 0:
            raise RuntimeError(f"jellyfish count failed:\n{rc.stderr}")
        rc = subprocess.run(
            f"{JELLYFISH} query {jf_db} -s {query_fa}",
            shell=True, capture_output=True, text=True
        )
        if rc.returncode != 0:
            raise RuntimeError(f"jellyfish query failed:\n{rc.stderr}")

        result = {}
        for line in rc.stdout.strip().split("\n"):
            parts = line.split()
            if len(parts) >= 2:
                result[parts[0]] = int(parts[1])
        for kmer in query_kmers:
            result.setdefault(kmer, 0)
        return result


def build_kmer_db(
    reads: str | list[str],
    jf_db: str,
    k: int = 31,
    threads: int = 4,
    hash_size: str | None = None,
    filter_fa: str | None = None,
    n_filter: int | None = None,
) -> str:
    """Build a canonical Jellyfish k-mer-count DB from reads, ONCE.

    Scanning the full read pool is the expensive step (~minutes for a ~5 GB
    pool). When the same reads are queried against several disjoint k-mer sets
    (e.g. one per chromosome), build the DB once with this and query each set
    with `query_kmer_db`, instead of re-scanning the reads N times. The counts
    are byte-identical to what `count_kmers_in_fasta`/`count_kmers_in_bam`
    return, because the hash (canonical, same `-s`) is identical.

    Args:
        reads:      FASTA/FASTQ path or list of them (plain or .gz), or a single
                    .bam (streamed via `samtools fastq -F 0x900`).
        jf_db:      output DB path (persistent; the caller owns/cleans it).
        k:          k-mer length (default 31).
        threads:    jellyfish threads.
        hash_size:  initial Jellyfish hash size (auto-grows). None means "3G"
                    unfiltered, or sized from filter_fa's k-mer count.
        filter_fa:  FASTA of the k-mers to count (write_panel_kmer_fasta); the
                    DB then holds only those, and answers only queries for them.
        n_filter:   number of k-mers in filter_fa, if known (sizes the hash
                    without re-reading the FASTA).

    Returns:
        jf_db (the path written).
    """
    if hash_size is None:
        if filter_fa:
            if n_filter is None:
                with open(filter_fa) as f:
                    n_filter = sum(1 for line in f if line.startswith(">"))
            hash_size = filtered_hash_size(n_filter)
        else:
            hash_size = "3G"
    files = [reads] if isinstance(reads, str) else list(reads)
    if len(files) == 1 and files[0].endswith(".bam"):
        cmd = (
            f"{SAMTOOLS} fastq -F 0x900 {files[0]} 2>/dev/null | "
            + _count_cmd(k, hash_size, threads, jf_db, filter_fa, "/dev/fd/0")
        )
    else:
        # zcat -f transparently handles plain + gzipped inputs.
        files_arg = " ".join(f'"{f}"' for f in files)
        cmd = (
            f"set -o pipefail; zcat -f {files_arg} | "
            + _count_cmd(k, hash_size, threads, jf_db, filter_fa, "/dev/fd/0")
        )
    rc = subprocess.run(cmd, shell=True, executable="/bin/bash",
                        capture_output=True, text=True)
    if rc.returncode != 0:
        raise RuntimeError(f"jellyfish count failed:\n{rc.stderr}")
    return jf_db


def query_kmer_db(jf_db: str, query_kmers: list[str], k: int = 31) -> dict[str, int]:
    """Query a prebuilt Jellyfish DB for each k-mer's canonical count.

    Pairs with `build_kmer_db` for the count-once / query-per-chrom pattern.
    Returns a dict {kmer: count} with every query k-mer present (0 if absent).
    """
    with tempfile.TemporaryDirectory() as workdir:
        query_fa = os.path.join(workdir, "query.fa")
        _write_query_fasta(query_kmers, query_fa)
        rc = subprocess.run(
            f"{JELLYFISH} query {jf_db} -s {query_fa}",
            shell=True, capture_output=True, text=True
        )
        if rc.returncode != 0:
            raise RuntimeError(f"jellyfish query failed:\n{rc.stderr}")
        result: dict[str, int] = {}
        for line in rc.stdout.strip().split("\n"):
            parts = line.split()
            if len(parts) >= 2:
                result[parts[0]] = int(parts[1])
        for kmer in query_kmers:
            result.setdefault(kmer, 0)
        return result


def estimate_coverage(bam: str, genome_size_bp: int = 119_146_348) -> float:
    """Estimate per-base sequencing coverage (λ) from a BAM.

    λ = total mapped read bases / genome size.
    Default genome_size is TAIR10 nuclear (sum of Chr1-5).

    For k-mer-level coverage, multiply by (read_length - k + 1) / read_length.
    """
    cmd = f"{SAMTOOLS} stats -F 0x900 {bam} | grep -E '^SN\\s+(bases mapped|average length)' | head -2"
    rc = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    bases_mapped = None
    for line in rc.stdout.strip().split("\n"):
        if "bases mapped" in line:
            try:
                bases_mapped = int(line.split()[3])
            except (IndexError, ValueError):
                pass
    if bases_mapped is None:
        # fallback: count reads × average length
        cmd2 = f"{SAMTOOLS} view -c -F 0x900 {bam}"
        n_reads = int(subprocess.run(cmd2, shell=True, capture_output=True, text=True).stdout.strip())
        bases_mapped = n_reads * 150  # assumed read length
    return bases_mapped / genome_size_bp
