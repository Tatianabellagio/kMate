#!/usr/bin/env python
"""Write every SV allele to be TE-masked as FASTA, split into chunks of similar total length.

One record per SV record of `graffite/sv_sites.vcf` (227,851; |ALT - REF| >= 50 bp), with GraffiTE's sequence
convention: the longer allele, i.e. the ALT of an insertion and the REF of a deletion, whole (anchor and any replaced
bases included). IDs are `{chrom}_{rec}` as in the sites VCF. All records go through the same RepeatMasker run
(`_submit_te_mask.sh`); there is no separate route for the records GraffiTE itself would skip.

Chunks are filled longest sequence first into the chunk with the least sequence so far, so array tasks take similar
time. Env: basic. Writes results/sv_adaptive/graffite/mask/chunk_NN/indels.fa (24 chunks, the array of _submit_te_mask.sh).
"""
import heapq, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import lib                                  # KMATE_PANEL picks the panel version
G = f"{lib.SV_ADAPTIVE}/graffite"             # the panel version's SV layer (arch3: results/sv_adaptive)
N = 24                                     # = the array size of _submit_te_mask.sh


def main():
    seqs = []
    for line in open(f"{G}/sv_sites.vcf"):
        if line[0] == "#":
            continue
        _, _, i, r, a = line.split("\t", 5)[:5]
        seqs.append((i, a if len(a) > len(r) else r))
    heap = [(0, k, []) for k in range(N)]
    for i, s in sorted(seqs, key=lambda x: -len(x[1])):
        bp, k, members = heapq.heappop(heap)
        members.append((i, s))
        heapq.heappush(heap, (bp + len(s), k, members))
    n = 0
    for bp, k, members in sorted(heap, key=lambda x: x[1]):
        d = f"{G}/mask/chunk_{k:02d}"
        os.makedirs(d, exist_ok=True)
        with open(f"{d}/indels.fa", "w") as o:
            for i, s in members:
                o.write(f">{i}\n{s}\n")
        n += len(members)
        print(f"  chunk_{k:02d}: {len(members):6,d} sequences, {bp / 1e6:6.1f} Mb", flush=True)
    assert n == len(seqs) == len({i for i, _ in seqs}), "duplicate or lost records"
    print(f"{n:,} SV alleles, {sum(len(s) for _, s in seqs) / 1e6:.1f} Mb, in {N} chunks under {G}/mask/")


if __name__ == "__main__":
    main()
