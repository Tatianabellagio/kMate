"""
build-index's parallel unique-k-mer step (stage 4) gives the same index as the
original sequential loop.

  T1 — --workers 1 and --workers 3 with a tiny --chunk-bubbles (chunks crossing
       chromosomes) write byte-identical TSVs (after decompression)
  T2 — their unique_kmers column equals the sequential loop's (run through
       --emit-overhang, which keeps the original per-bubble code)
  T3 — no `.partial` file is left behind

Needs `jellyfish` (kmer-jellyfish) on PATH; seconds. Run:
python tests/test_build_index_parallel.py
"""
from __future__ import annotations
import glob, gzip, os, random, shutil, subprocess, sys, tempfile

SRC = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src")


def _panel(d: str) -> tuple[str, str]:
    """Three chromosomes, haploid hap1 (REF) / hap2 (ALT); SNPs, indels, records
    closer than k-1 bp (multi-record bubbles) and one repeated segment."""
    rng = random.Random(11)
    chroms = {f"c{i}": [rng.choice("ACGT") for _ in range(6000)] for i in range(3)}
    chroms["c1"][3000:3400] = chroms["c0"][1000:1400]           # repeat across chromosomes
    fa, vcf = os.path.join(d, "ref.fa"), os.path.join(d, "panel.vcf")
    with open(fa, "w") as fh:
        for c, s in chroms.items():
            fh.write(f">{c}\n{''.join(s)}\n")
    subprocess.run(["samtools", "faidx", fa], check=True)
    with open(vcf, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        for c, s in chroms.items():
            fh.write(f"##contig=<ID={c},length={len(s)}>\n")
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\thap1\thap2\n")
        for c, s in chroms.items():
            p = 100
            while p < len(s) - 200:
                r = rng.random()
                if r < 0.7:                                       # SNP
                    ref = s[p]
                    alt = rng.choice([b for b in "ACGT" if b != ref])
                elif r < 0.85:                                    # deletion
                    ln = rng.randint(1, 40)
                    ref, alt = "".join(s[p:p + ln + 1]), s[p]
                else:                                             # insertion
                    ref = s[p]
                    alt = ref + "".join(rng.choice("ACGT") for _ in range(rng.randint(1, 60)))
                fh.write(f"{c}\t{p + 1}\t.\t{ref}\t{alt}\t60\tPASS\t.\tGT\t0\t1\n")
                p += len(ref) + (rng.randint(2, 25) if rng.random() < 0.5 else rng.randint(31, 120))
    return fa, vcf


def _run(fa, vcf, out, *extra):
    env = dict(os.environ, PYTHONPATH=SRC + os.pathsep + os.environ.get("PYTHONPATH", ""))
    subprocess.run([sys.executable, "-m", "kmate.build_index", "--vcf", vcf, "--ref", fa,
                    "--out", out, "-k", "31", "--haploid", "--tmp-dir", out + "_tmp", *extra],
                   check=True, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    files = sorted(glob.glob(out + "_*_kmers.tsv.gz"))
    assert files, f"no index written under {out}"
    return {os.path.basename(f)[len(os.path.basename(out)):]: gzip.open(f, "rt").read() for f in files}


def test_parallel_matches_sequential():
    d = tempfile.mkdtemp(prefix="bi_par_")
    try:
        fa, vcf = _panel(d)
        one = _run(fa, vcf, os.path.join(d, "w1", "ix"), "--workers", "1")
        many = _run(fa, vcf, os.path.join(d, "w3", "ix"), "--workers", "3", "--chunk-bubbles", "7")
        assert one == many and len(one) == 3                                        # T1
        print("  T1 ok")
        seq = _run(fa, vcf, os.path.join(d, "seq", "ix"), "--emit-overhang")
        cols = lambda t: [l.split("\t")[:4] for l in t.splitlines()]
        assert {c: cols(t) for c, t in seq.items()} == {c: cols(t) for c, t in one.items()}   # T2
        assert sum(t.count("\n") for t in one.values()) > 100
        print("  T2 ok")
        assert not glob.glob(os.path.join(d, "*", "*.partial"))                     # T3
        print("  T3 ok")
    finally:
        shutil.rmtree(d, ignore_errors=True)


if __name__ == "__main__":
    test_parallel_matches_sequential()
    print("PASS")
