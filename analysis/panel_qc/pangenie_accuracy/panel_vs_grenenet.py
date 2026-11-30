#!/usr/bin/env python
"""The production 231-founder panel (arch3) against the old GrENE-Net phase-1 SNP panel.

Both panels genotype the same 231 accessions. The old one is a short-read SNP call set
(Beagle-imputed, no missing genotypes); the new one merges 78 long-read-assembly founders
(cactus) with 153 short-read PanGenie founders, after production QC (GQ>=20, het->missing,
segregating-only). Three comparisons:

  sites     SNP content: old SNPs found in the new panel (matched on chrom, pos and both
            alleles, either orientation), old-only, new-only. Old-only SNPs are further
            split by whether the SNP exists in the 135-assembly graph catalog at all (then
            it was dropped as monomorphic among the 231) or not (no assembly carries it).
  founders  per-founder genotype agreement at shared SNPs: GC, nRD, missing rate in the
            new panel. Old-panel hets (inbred lines; ~imputation noise) are counted and
            excluded. Split by source (cactus vs PanGenie) -- the cactus founders give the
            floor set by the old panel's own error.
  af        per-SNP founder allele frequency in each panel (unweighted over founders).

Each comparison is made twice: filter=none (every new-panel SNP record) and filter=baseline
(only records the analyses keep: >= 2 carriers, call rate >= 50% of founders). Under the
baseline, old SNPs present in the new panel but removed by the filter are their own category.

Out: panel_vs_grenenet_{sites,founders}.csv, panel_vs_grenenet_af.npz (AF per shared SNP,
     with a `baseline` flag)
env: kmate. Compute node; ~20 min, ~10 GB.
"""
from __future__ import annotations
import json
import os
import subprocess
import sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from loo_qc_stages_grenenet import load_grenenet   # noqa: E402

BCF = "/global/home/users/tbellg/miniforge3/envs/kmate/bin/bcftools"
P = "/global/scratch/projects/fc_moilab/tbellg/kmate"
ARCH3 = f"{P}/panel/arch3"
SNP = "strlen(REF)=1 && strlen(ALT)=1"
FILTERS = ("none", "baseline")   # baseline = what every analysis keeps: >= 2 carriers, call rate >= 50%


def query(args):
    p = subprocess.run([BCF, "query"] + args, capture_output=True, text=True, check=True)
    return p.stdout


def new_snps(c: int):
    """pos, ref, alt, haploid GT matrix (records x 231; 0/1, -1 missing) for SNP records."""
    out = query(["-i", SNP, "-f", "%POS\t%REF\t%ALT\t[%GT]\n",
                 f"{ARCH3}/chr{c}/merged_231_chr{c}_final.vcf.gz"])
    rows = [l.split("\t") for l in out.splitlines()]
    pos = np.array([int(r[0]) for r in rows])
    ref = np.array([r[1] for r in rows]); alt = np.array([r[2] for r in rows])
    gts = [r[3] for r in rows]
    assert all(len(g) == 231 for g in gts), "expected one haploid GT char per founder"
    M = np.frombuffer("".join(gts).encode(), dtype=np.uint8).reshape(len(rows), 231)
    G = np.full(M.shape, -1, dtype=np.int8)
    G[M == ord("0")] = 0; G[M == ord("1")] = 1
    return pos, ref, alt, G


def catalog_snp_keys(c: int) -> set:
    out = query(["-i", SNP, "-f", "%POS:%REF:%ALT\n",
                 f"{ARCH3}/chr{c}/chr{c}_135_annotated_biallelic.sorted.vcf.gz"])
    return set(out.splitlines())


def main():
    fam, A1, A2, GN, key = load_grenenet()
    samples = query(["-l", f"{ARCH3}/chr1/merged_231_chr1_final.vcf.gz"]).split()
    col = {s: i for i, s in enumerate(fam)}
    missing = [s for s in samples if s not in col]
    assert not missing, f"new-panel founders absent from GrENE-Net: {missing}"
    order = np.array([col[s] for s in samples])
    # 5772 / 9947: assemblies dropped, short-read (PanGenie) genotypes used in production
    cactus = set(json.load(open(f"{P}/data/founder_split_cactus_pg.json"))["cactus"]) - {"5772", "9947"}
    is_cactus = np.array([s in cactus for s in samples])
    print(f"{len(samples)} founders: {is_cactus.sum()} cactus, {(~is_cactus).sum()} PanGenie", flush=True)

    site_rows, af = [], {k: [] for k in ("chrom", "pos", "af_old", "af_new", "called_new",
                                          "called_new_pg", "baseline")}
    TALLY = ("n_shared", "n_called", "conc", "nr", "nrd", "old_het")
    tally = {fl: {k: np.zeros(231, dtype=np.int64) for k in TALLY} for fl in FILTERS}
    for c in range(1, 6):
        pos, ref, alt, G = new_snps(c)
        # the analyses' baseline filter on the new panel record: >= 2 carriers, call rate >= 50%
        base = ((G == 1).sum(1) >= 2) & ((G >= 0).sum(1) >= 0.5 * G.shape[1])
        rows = np.array([key[f"Chr{c}"].get(p, -1) for p in pos])
        a1, a2 = np.where(rows >= 0, A1[rows], ""), np.where(rows >= 0, A2[rows], "")
        fwd = (rows >= 0) & (a1 == alt) & (a2 == ref)      # plink A1 = ALT: dose_alt = d1
        rev = (rows >= 0) & (a1 == ref) & (a2 == alt)      # flipped:       dose_alt = 2 - d1
        matched = fwd | rev
        chrom_rows = np.fromiter(key[f"Chr{c}"].values(), dtype=np.int64)
        cat = catalog_snp_keys(c)
        bim_pos = {r: p for p, r in key[f"Chr{c}"].items()}
        for fl in FILTERS:
            sel = np.ones(len(pos), bool) if fl == "none" else base
            shared = matched & sel
            # old SNPs matched by one or more kept new records (a triallelic site can match one alt)
            old_hit = np.zeros(len(A1), dtype=bool); old_hit[rows[shared]] = True
            old_any = np.zeros(len(A1), dtype=bool); old_any[rows[matched]] = True
            old_only = chrom_rows[~old_hit[chrom_rows]]
            filtered_out = old_any[old_only]                # in the new panel, removed by the filter
            rest = old_only[~filtered_out]
            in_cat = sum((f"{bim_pos[r]}:{A2[r]}:{A1[r]}" in cat) or (f"{bim_pos[r]}:{A1[r]}:{A2[r]}" in cat)
                         for r in rest)
            site_rows.append(dict(filter=fl, chrom=f"Chr{c}", old_snps=len(chrom_rows), new_snps=int(sel.sum()),
                                  shared=int(old_hit[chrom_rows].sum()), new_records_shared=int(shared.sum()),
                                  old_only=len(old_only), old_only_filtered_out=int(filtered_out.sum()),
                                  old_only_in_graph=int(in_cat), old_only_not_in_graph=len(rest) - int(in_cat),
                                  new_only=int((sel & ~matched).sum())))
            print(site_rows[-1], flush=True)

            # genotypes at shared SNPs, both panels as ALT dose on the new panel's allele
            d1 = GN[rows[shared]][:, order].astype(np.int16)    # -1 missing
            old = np.where(fwd[shared][:, None], d1, 2 - d1)
            old[d1 < 0] = -1
            new = G[shared].astype(np.int16)
            new2 = np.where(new >= 0, 2 * new, -1)
            both = (new2 >= 0) & (old >= 0) & (old != 1)
            T = tally[fl]
            T["n_shared"] += (old >= 0).sum(0)
            T["n_called"] += ((new2 >= 0) & (old >= 0)).sum(0)
            T["old_het"] += ((new2 >= 0) & (old == 1)).sum(0)
            T["conc"] += (both & (new2 == old)).sum(0)
            nonref = both & ((new2 > 0) | (old > 0))
            T["nr"] += nonref.sum(0)
            T["nrd"] += (nonref & (new2 != old)).sum(0)
            if fl == "none":                                    # AF for every shared SNP, flagged
                af["chrom"].append(np.full(shared.sum(), c, dtype=np.int8)); af["pos"].append(pos[shared])
                with np.errstate(invalid="ignore", divide="ignore"):
                    af["af_old"].append((np.where(old >= 0, old, 0).sum(1) / (2 * (old >= 0).sum(1))).astype(np.float32))
                    af["af_new"].append((np.where(new >= 0, new, 0).sum(1) / (new >= 0).sum(1)).astype(np.float32))
                af["called_new"].append((new >= 0).sum(1).astype(np.int16))
                af["called_new_pg"].append((new[:, ~is_cactus] >= 0).sum(1).astype(np.int16))
                af["baseline"].append(base[shared])

    pd.DataFrame(site_rows).to_csv(f"{HERE}/panel_vs_grenenet_sites.csv", index=False)
    out = []
    for fl in FILTERS:
        F = pd.DataFrame(dict(filter=fl, founder=samples, source=np.where(is_cactus, "cactus", "pangenie"), **tally[fl]))
        F["GC"] = F.conc / (F.n_called - F.old_het)
        F["nRD"] = F.nrd / F.nr
        F["missing_new"] = 1 - F.n_called / F.n_shared
        out.append(F)
    F = pd.concat(out, ignore_index=True)
    F.to_csv(f"{HERE}/panel_vs_grenenet_founders.csv", index=False)
    np.savez_compressed(f"{HERE}/panel_vs_grenenet_af.npz", **{k: np.concatenate(v) for k, v in af.items()})
    print(F.groupby(["filter", "source"])[["GC", "nRD", "missing_new"]].median().round(4).to_string())


if __name__ == "__main__":
    main()
