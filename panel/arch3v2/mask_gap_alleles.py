#!/usr/bin/env python3
"""Long-read side, arch3v2: set a long-read founder's REF genotype to missing at every atomic variant of a bubble where
its own assembly allele contains N.

Why. Assemblies are scaffolds; a scaffold gap is written as a run of N (mostly exactly 100), a single N is an ambiguous
base. Where a founder's path through a bubble crosses such a gap, convert-to-biallelic records the founder as carrier
(1) of the atomic variants on its own path and REF (0) for every other atomic variant of the bubble, although its
assembly does not resolve that sequence: the REF calls are unsupported. They become missing ('.'); carrier calls are
kept (atomic variants whose own sequence contains N are dropped later, in the merge step). A REF allele that contains N
(TAIR10 itself has N there) counts as an N allele for the founders that carry it.

Inputs (per chromosome, from the arch3 A3 step, unchanged): the founders' multi-allelic genotypes with INFO/ID
(cactus_78_chr{N}_annotated.vcf: each ALT's atomic IDs, ':'-separated) and the biallelic haploid VCF
(cactus_78_chr{N}_haploid.vcf.gz: one record per atomic ID in the ID column). Same sample names in both.

Option --adjacent-bp W (variant B, under evaluation; default off = variant A, which built arch3v2): also set to missing
the founder's CARRIER genotypes at atomic variants on its own N allele that lie within W bp of one of that allele's
gap atoms (atomic variants whose ALT contains N and REF does not). Next to a scaffold gap a contig can end before the gap, so the
reference bases there are absent from the assembly and decompose as a deletion (or other edit) that may not exist in
the plant. Needs --catalogue (the biallelic catalogue, for atom positions).

Usage: mask_gap_alleles.py --annotated A.vcf --haploid H.vcf.gz --out OUT.vcf (uncompressed) --log LOG.tsv
       [--adjacent-bp W --catalogue chr{N}_135_annotated_biallelic.sorted.vcf.gz]
Env: kmate.
"""
import argparse, gzip, sys
from collections import defaultdict


def opener(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--annotated", required=True); ap.add_argument("--haploid", required=True)
    ap.add_argument("--out", required=True); ap.add_argument("--log", required=True)
    ap.add_argument("--adjacent-bp", type=int, default=None); ap.add_argument("--catalogue")
    a = ap.parse_args()
    assert (a.adjacent_bp is None) == (a.catalogue is None), "--adjacent-bp and --catalogue go together"

    # 1. (atomic ID -> sample columns to mask) from the multi-allelic genotypes
    mask = defaultdict(set); samples = None; n_bub = 0; per_sample = defaultdict(int); paths = []
    with opener(a.annotated) as f:
        for line in f:
            if line.startswith("##"):
                continue
            p = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                samples = p[9:]; continue
            ref, alts = p[3], p[4].split(",")
            n_alleles = ({0} if "N" in ref.upper() else set()) | {i + 1 for i, x in enumerate(alts) if "N" in x.upper()}
            if not n_alleles:
                continue
            gt_i = p[8].split(":").index("GT")
            carriers = [j for j, s in enumerate(p[9:]) if s.split(":")[gt_i] not in (".", "") and int(s.split(":")[gt_i]) in n_alleles]
            if not carriers:
                continue
            ids = next(x[3:] for x in p[7].split(";") if x.startswith("ID="))
            atoms = {v for allele in ids.split(",") for v in allele.split(":")}
            for v in atoms:
                mask[v].update(carriers)
            if a.adjacent_bp is not None:
                for j in carriers:
                    g = int(p[9 + j].split(":")[gt_i])
                    if g > 0:                                   # REF-N alleles have no atoms of their own
                        paths.append((j, ids.split(",")[g - 1].split(":")))
            n_bub += 1
            for j in carriers:
                per_sample[samples[j]] += 1
    sys.stderr.write(f"[gapmask] bubbles with an N allele carried by a founder: {n_bub:,}; atomic variants affected: {len(mask):,}\n")

    # 1b. variant B: carrier atoms within W bp of a gap atom on the same allele (atom positions from the catalogue)
    mask_alt = defaultdict(set)
    if a.adjacent_bp is not None:
        need = {v for _, path in paths for v in path}; pos = {}
        with opener(a.catalogue) as f:
            for line in f:
                if line.startswith("#"):
                    continue
                q = line.split("\t", 8)
                vid = next(x[3:] for x in q[7].split(";") if x.startswith("ID="))
                if vid in need:
                    pos[vid] = (int(q[1]), q[3], q[4])
        assert need <= pos.keys(), f"{len(need - pos.keys())} path atoms missing from the catalogue"
        for j, path in paths:
            # assembly-gap atoms only: ALT contains N, REF does not (an atom whose REF has N is a place where TAIR10 has N)
            gaps = [pos[v] for v in path if "N" in pos[v][2].upper() and "N" not in pos[v][1].upper()]
            spans = [(gp, gp + len(gr) - 1) for gp, gr, _ in gaps]
            for v in path:
                vp, vr, va = pos[v]
                if "N" in vr.upper() or "N" in va.upper():
                    continue                                   # the gap atom itself: dropped from the panel as an N record
                ve = vp + len(vr) - 1
                if any(max(0, gs - ve, vp - ge) <= a.adjacent_bp for gs, ge in spans):
                    mask_alt[v].add(j)
        sys.stderr.write(f"[gapmask] variant B (W = {a.adjacent_bp} bp): carrier cells next to a gap atom: "
                         f"{sum(len(x) for x in mask_alt.values()):,} in {len(mask_alt):,} atomic variants\n")

    # 2. apply to the haploid biallelic VCF: 0 -> '.' for those (variant, founder) cells
    n_ref_masked = n_alt_kept = n_alt_masked = 0; masked_per = defaultdict(int)
    with opener(a.haploid) as f, open(a.out, "w") as out:
        for line in f:
            if line.startswith("##"):
                out.write(line); continue
            if line.startswith("#"):
                hs = line.rstrip("\n").split("\t")[9:]
                assert hs == samples, "sample order differs between the annotated and the haploid VCF"
                out.write('##arch3v2_gapmask=<Description="REF genotypes set to missing where the founder\'s own allele contains N (mask_gap_alleles.py)">\n')
                if a.adjacent_bp is not None:
                    out.write(f'##arch3v2_gapmask_adjacent=<Description="also carrier genotypes within {a.adjacent_bp} bp of the founder\'s own gap atom (variant B)">\n')
                out.write(line); continue
            p = line.rstrip("\n").split("\t")
            cols = mask.get(p[2]); acols = mask_alt.get(p[2], ())
            if cols:
                assert p[8] == "GT", p[8]
                for j in cols:
                    g = p[9 + j]
                    if g == "0":
                        p[9 + j] = "."; n_ref_masked += 1; masked_per[samples[j]] += 1
                    elif g == "1" and j in acols:
                        p[9 + j] = "."; n_alt_masked += 1
                    elif g == "1":
                        n_alt_kept += 1
                line = "\t".join(p) + "\n"
            out.write(line)
    sys.stderr.write(f"[gapmask] REF genotypes set to missing: {n_ref_masked:,}; carrier genotypes kept: {n_alt_kept:,}"
                     + (f"; carrier genotypes set to missing (variant B): {n_alt_masked:,}" if a.adjacent_bp is not None else "") + "\n")
    if a.adjacent_bp is not None:
        assert n_alt_masked == sum(len(x) for x in mask_alt.values()), "variant B: not every adjacent carrier cell was a '1'"
    with open(a.log, "w") as lg:
        lg.write("founder\tgap_bubbles\tref_genotypes_masked\n")
        for s in samples:
            lg.write(f"{s}\t{per_sample.get(s, 0)}\t{masked_per.get(s, 0)}\n")


if __name__ == "__main__":
    main()
