#!/usr/bin/env python
"""Census of the arch3v2 kMate cohort (common/rerun_arch3v2/): every manifest sample must have its genome-wide <s>.tsv
with exactly 8,536,388 records (+ header; the arch3v2 panel, panel/arch3v2/) and five loadable <s>_ChrN.h_per_chrom.npz,
each one (231,) founder vector summing to 1 in the K_pa founder order -- or all NaN for a sample on the kMate QC
exclusion list (data/qc_lowcov_exclude.txt: dead libraries with no usable k-mers, NaN in arch3 too; lib drops them). Writes census.tsv (one row per sample) and exits
non-zero if any sample fails. Env: kmate. Usage: python census_arch3v2.py"""
import os, sys
import numpy as np, pandas as pd
K = "/global/scratch/projects/fc_moilab/tbellg/kmate"; HERE = os.path.dirname(os.path.abspath(__file__))
N_REC = sum(len(np.load(f"{K}/panel/arch3v2/chr{c}/var_pa_231_arch3v2_chr{c}.meta.npz", allow_pickle=True)["pos"]) for c in range(1, 6))
FOUNDERS = {c: np.load(f"{K}/data/kmer_pa_231_arch3v2_filt2inv/kmer_pa_Chr{c}.meta.npz", allow_pickle=True)["founders"].astype(str)
            for c in range(1, 6)}
QC_EXCL = set(pd.read_csv(f"{K}/data/qc_lowcov_exclude.txt", sep="\t", comment="#", header=None)[0].astype(str))
rows = []
for kind, man in (("seedmix", f"{K}/data/seedmix_manifest_arch3.tsv"), ("evolved", f"{K}/data/sample_manifest_usesample.tsv")):
    for s in pd.read_csv(man, sep="\t").iloc[:, 0].astype(str):
        d = f"{HERE}/{kind}"; problems = []
        tsv = f"{d}/{s}.tsv"
        if not os.path.exists(tsv):
            problems.append("no final tsv")
        else:
            with open(tsv, "rb") as fh:
                n = sum(1 for _ in fh) - 1
            if n != N_REC:
                problems.append(f"{n} records")
        for c in range(1, 6):
            p = f"{d}/{s}_Chr{c}.h_per_chrom.npz"
            try:
                z = np.load(p, allow_pickle=True); h = z[f"Chr{c}"]
                if s in QC_EXCL and h.shape == (231,) and np.isnan(h).all():
                    continue
                if h.shape != (231,) or not np.isclose(h.sum(), 1, atol=1e-6) or \
                        ("founders" in z.files and not np.array_equal(z["founders"].astype(str), FOUNDERS[c])):
                    problems.append(f"Chr{c} h malformed")
            except Exception as e:
                problems.append(f"Chr{c} h unreadable ({type(e).__name__})")
        rows.append(dict(kind=kind, sample=s, ok=not problems, qc_excluded=s in QC_EXCL, problems="; ".join(problems)))
C = pd.DataFrame(rows); C.to_csv(f"{HERE}/census.tsv", sep="\t", index=False)
print(f"records per sample expected: {N_REC:,}")
print(f"QC-excluded samples (h may be all NaN): {int(C.qc_excluded.sum())}")
print(C.groupby("kind").ok.agg(["sum", "size"]).rename(columns={"sum": "ok", "size": "samples"}).to_string())
bad = C[~C.ok]
print(bad.head(30).to_string(index=False) if len(bad) else "all samples complete")
sys.exit(1 if len(bad) else 0)
