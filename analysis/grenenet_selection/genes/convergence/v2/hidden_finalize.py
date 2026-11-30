#!/usr/bin/env python
"""Re-attach the SNP-peak link to the hidden-variant candidate list built by the v2 pipeline (hidden_pool.py -> step2..step4, V2_DIR).

Unit level: v2_unit_evidence.csv + hidden_links.csv (peak, lead SNP, r2 / D' to it, founders called, assembly-only, pre-floor p).
Gene level: v2_candidate_list.csv + the link of the gene's representative unit (best_unit), and the number of distinct SNP peaks behind
the gene. gea_* columns of these files describe the LINKED SNP PEAK (the hidden variants themselves were never tested).
Out (V2_DIR): hidden_unit_evidence.csv, hidden_candidate_list.csv.   env: kmate.
"""
import os, sys
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)); CONV = os.path.dirname(HERE)
sys.path.insert(0, os.path.abspath(os.path.join(CONV, "..", "..")))
import lib                                                       # noqa: E402
V2 = os.environ.get("V2_DIR", f"{lib.CONV_RESULTS}/snp_peak_hidden_variants/v2_hidden")   # results{lib.VSUF} (KMATE_PANEL)


def main():
    L = pd.read_csv(f"{V2}/hidden_links.csv")
    U = pd.read_csv(f"{V2}/v2_unit_evidence.csv").merge(L, on="unit", how="left")
    U.to_csv(f"{V2}/hidden_unit_evidence.csv", index=False)
    G = pd.read_csv(f"{V2}/v2_candidate_list.csv")
    G = G.merge(L.rename(columns={"unit": "best_unit"}), on="best_unit", how="left")
    G["n_linked_snp_peaks"] = G.gene.map(U.groupby("target_gene").link_peak.nunique()).fillna(0).astype(int)
    G.to_csv(f"{V2}/hidden_candidate_list.csv", index=False)
    print(f"{len(G)} genes, {len(U)} units | wrote {V2}/hidden_candidate_list.csv, hidden_unit_evidence.csv")


if __name__ == "__main__":
    main()
