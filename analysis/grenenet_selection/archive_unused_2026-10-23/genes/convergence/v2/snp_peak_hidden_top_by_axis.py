#!/usr/bin/env python
"""Top SNP peaks PER CLIMATE AXIS, with the hidden-variant check (snp_peak_hidden_variants.py) beside each.

snp_peaks.csv merges Bonferroni SNP records over all 22 axes into peaks. Here each axis is read on its own: its Bonferroni SNP records
are placed in those peaks, each peak gets that axis's own lead SNP and -log10 p, and the TOP_K peaks per axis (by that p) are kept.
Joined: the peak's best TESTED non-SNP r2 to the lead (did a variant that passed the call-rate floor already explain it?), and its hidden
(below-floor) variants with r2 >= 0.5 to the union lead SNP, strongest first.

Out: results/snp_peak_hidden_variants/top_peaks_by_axis.csv (one row per axis x peak) and top_peaks_by_axis_hidden.csv (+ its hidden
variants, one row each).   env: kmate.
"""
import os
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)); CONV = os.path.dirname(HERE)
GS = os.path.abspath(os.path.join(CONV, "..", ".."))
TILE = f"{GS}/r2_gea_nonsnp/phase1_replication/results/multiaxis/tile_cr50"
OUT = f"{CONV}/results/snp_peak_hidden_variants"
AXES = [f"bio{i}" for i in range(1, 20)] + ["pc1", "pc2", "pc3"]
TOP_K = 5


def main():
    PK = pd.read_csv(f"{OUT}/snp_peaks.csv"); H = pd.read_csv(f"{OUT}/hidden_variants.csv")
    rows = []
    for ax in AXES:
        d = pd.read_csv(f"{TILE}/lfmm_snp_gen9_{ax}.csv", usecols=["chrom", "pos", "MAF", "pval"])
        d = d[d.MAF > 0.05]; bar = -np.log10(0.05 / len(d))
        d = d.assign(nlp=-np.log10(d.pval.clip(lower=1e-300))); s = d[d.nlp > bar]
        if not len(s):
            continue
        for ch, sc in s.groupby("chrom"):
            pc = PK[PK.chrom == ch]
            for p in pc.itertuples():
                q = sc[sc.pos.between(p.start, p.end)]
                if len(q):
                    b = q.loc[q.nlp.idxmax()]
                    rows.append(dict(axis=ax, axis_bar=bar, peak=p.peak, chrom=ch, axis_lead_pos=int(b.pos), axis_lead_nlp=b.nlp,
                                     axis_n_sig_snps=len(q)))
    A = pd.DataFrame(rows)
    A["axis_rank"] = A.groupby("axis").axis_lead_nlp.rank(ascending=False, method="first").astype(int)
    A = A[A.axis_rank <= TOP_K]
    keep = ["peak", "start", "end", "n_sig_snps", "sig_axes", "n_axes", "lead_pos", "lead_nlp", "lead_best_axis", "lead_n_called",
            "lead_multiallelic", "best_tested_nonsnp_r2", "n_hidden_r2_0.5", "n_hidden_r2_0.8", "best_hidden_kind", "best_hidden_pos",
            "best_hidden_size", "best_hidden_r2_lead", "best_hidden_n_called", "best_hidden_gene", "best_hidden_region",
            "best_hidden_old_best_nlp", "best_hidden_old_sig_axes"]
    A = A.merge(PK[[c for c in keep if c in PK.columns]], on="peak", how="left")
    A["axis"] = pd.Categorical(A.axis, AXES, ordered=True)
    A = A.sort_values(["axis", "axis_rank"])
    A.to_csv(f"{OUT}/top_peaks_by_axis.csv", index=False)
    HH = A[["axis", "axis_rank", "peak", "axis_lead_nlp"]].merge(H[H.r2_lead >= 0.5], on="peak").sort_values(
        ["axis", "axis_rank", "r2_lead"], ascending=[True, True, False])
    HH.to_csv(f"{OUT}/top_peaks_by_axis_hidden.csv", index=False)
    print(f"{A.axis.nunique()} axes with SNP hits; {len(A)} axis x peak rows ({A.peak.nunique()} distinct peaks); "
          f"{len(HH)} hidden variants (r2 >= 0.5) on them")


if __name__ == "__main__":
    main()
