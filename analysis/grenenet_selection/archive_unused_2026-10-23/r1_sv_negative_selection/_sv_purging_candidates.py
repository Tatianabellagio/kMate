#!/usr/bin/env python
"""Candidate purged insertions: cold-specific, declining globally in GrENE-Net.

1. Attach the INSERTED-SEQUENCE content class to every tested insertion, from the project's one TE /
   content classification at the event level (`_sv_purging_seqclass.event_content`: record ->
   event_key -> rep_key -> sv_event_gcargo.csv): ev_cls (8 classes), ev_cls5, gene_called, span_te,
   top_family (RepBase, RepeatMasker), te (span_te >= 0.5). Keyed Chr|rec where rec is the full arch3
   panel record index (verified 2000/2000 on pos and size).
2. Candidates = cold-specific insertions called GLOBAL (sign test p < 0.05 over 31 gardens),
   ranked by consistency (fraction of gardens declining) then mean residual. Expect roughly a third
   to be chance hits: restricted indels are called global at ~32% vs ~49% here.
3. Gene function for the overlapping / promoter gene via annotate_genes_tair_uniprot.py.

Env: basic for 1-2; step 3 shells out to the kmate python (needs outbound HTTPS).
Writes results/sv_adaptive/sv_purging_insertions_seqclass.csv, sv_purging_candidates.csv.
"""
import os, sys, subprocess
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import lib
from _sv_purging_seqclass import event_content, record_keys, CLS8

OUT = f"{lib.GEA}/r1_sv_negative_selection/results/sv_adaptive"
ANN = f"{lib.GEA}/r2_gea_nonsnp/phase1_replication/annotate_genes_tair_uniprot.py"
KPY = "/global/home/users/tbellg/miniforge3/envs/kmate/bin/python"


def main():
    A = pd.read_csv(f"{OUT}/sv_purging_annotated.csv")
    I = A[A.cls == "insertion"].copy()
    I["rec"] = record_keys(I); I["key"] = I.chrom + "|" + I.rec.astype(str)
    I = I.merge(event_content(I.key), on="key", how="left")
    assert I.ev_cls.notna().all(), "insertions without a content class"
    I.to_csv(f"{OUT}/sv_purging_insertions_seqclass.csv", index=False)
    print(pd.crosstab(I.origin, I.ev_cls).reindex(columns=CLS8).fillna(0).astype(int).to_string(), "\n")

    C = I[(I.origin == "cold-specific") & I.is_global].sort_values(["frac_neg", "mean_res"],
                                                                   ascending=[False, True])
    print(f"candidates: {len(C)} cold-specific insertions called global (of "
          f"{(I.origin=='cold-specific').sum()})")
    genes = sorted(g for g in C.gene.dropna().unique() if g)
    fn = pd.DataFrame(columns=["gene"])
    if genes:
        tmp = f"{OUT}/_cand_genes.csv"
        pd.DataFrame({"gene": genes}).to_csv(tmp, index=False)
        outg = f"{OUT}/sv_purging_candidate_genes.csv"
        r = subprocess.run([KPY, ANN, "--genes-from", tmp, "--out", outg], capture_output=True, text=True)
        print(r.stdout[-1500:], r.stderr[-1500:])
        if os.path.exists(outg):
            fn = pd.read_csv(outg)
        os.remove(tmp)
    keep = [c for c in ("gene", "name", "protein_name", "uniprot_function", "categories") if c in fn.columns]
    C = C.merge(fn[keep], on="gene", how="left") if "gene" in fn.columns and len(fn) else C
    cols = ["chrom", "pos", "size_bp", "ev_cls", "top_family", "span_te", "gene_called", "context", "gene"] + \
           [c for c in keep if c != "gene"] + ["n_cold", "n_carriers", "p0", "frac_neg", "mean_res", "p_global"]
    C[[c for c in cols if c in C.columns]].to_csv(f"{OUT}/sv_purging_candidates.csv", index=False)
    print(f"[wrote] {OUT}/sv_purging_candidates.csv ({len(C)} rows)")


if __name__ == "__main__":
    main()
