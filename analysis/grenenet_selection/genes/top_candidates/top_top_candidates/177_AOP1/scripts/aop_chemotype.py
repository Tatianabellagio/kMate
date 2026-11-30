#!/usr/bin/env python
"""GS-AOP chemotype of the founders that Katz et al. 2021 (eLife 10:e67784, Supplementary file 1, sheet D: per-accession
emmeans, umol/mg) measured. Founder (1001G id) -> CS stock number via data/arapheno.csv (pk = 1001G id), fallback on
the accession name. Chemotype = the dominant class of the C3/C4/C5 aliphatic GSLs the AOP step acts on:
alkenyl (Allyl, 3-Butenyl, 2-OH-3-Butenyl, OHPentenyl), hydroxyalkyl (3OHP, 4OHB), methylsulfinyl (3MSO, 4MSO, 5MSO).
Negative emmeans are set to 0. Writes scripts/out/aop_chemotype.csv. Env kmate; run with python -I is not needed
(only the downloaded .xlsx is untrusted data, read as XML)."""
import os, sys
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from xlsx_read import read_xlsx
X = read_xlsx(f"{HERE}/ext/katz2021_supp1.xlsx")["D. GSLs_data emmeans"]
K = pd.DataFrame(X[1:], columns=X[0])
K = K[K.CS.astype(str).str.startswith("CS")].copy()
CLS = {"alkenyl": ["Allyl", "3-Butenyl", "2-OH-3-Butenyl", "OHPentenyl"], "hydroxyalkyl": ["3OHP", "4OHB"],
       "methylsulfinyl": ["3MSO", "4MSO", "5MSO"]}
for c in sum(CLS.values(), []): K[c] = pd.to_numeric(K[c], errors="coerce").clip(lower=0)
for k, cs in CLS.items(): K[k] = K[cs].sum(axis=1)
tot = K[list(CLS)].sum(axis=1)
for k in CLS: K[f"share_{k}"] = K[k] / tot
K["chemotype"] = K[list(CLS)].idxmax(axis=1).where(tot > 0)
K["cs_num"] = K.CS.str[2:].astype(int)
A = pd.read_csv("/global/scratch/projects/fc_moilab/tbellg/kmate/data/arapheno.csv", usecols=["pk", "name", "cs_number"])
G = pd.read_csv(f"{HERE}/out/aop_founder_genotypes.csv")
G = G.merge(A.rename(columns={"pk": "founder", "name": "ap_name"}), on="founder", how="left")
G["cs_num"] = pd.to_numeric(G.cs_number.astype(str).str.extract(r"(\d+)")[0], errors="coerce")
M = G.merge(K[["cs_num", "Name", "chemotype"] + [f"share_{k}" for k in CLS]], on="cs_num", how="left")
nm = M.chemotype.isna() & M.ap_name.notna()                # fallback: the accession name
byname = K.drop_duplicates("Name").set_index(K.drop_duplicates("Name").Name.str.lower())
for i in M.index[nm]:
    n = str(M.at[i, "ap_name"]).lower()
    if n in byname.index:
        for c in ["Name", "chemotype"] + [f"share_{k}" for k in CLS]: M.at[i, c] = byname.at[n, c]
M.to_csv(f"{HERE}/out/aop_chemotype.csv", index=False)
m = M[M.chemotype.notna()]
print(f"founders measured by Katz 2021: {len(m)} of {len(M)}")
print(pd.crosstab(m.status, m.chemotype, margins=True).to_string())
pd.set_option("display.width", 200)
print(m[m.status.isin(["carrier", "other_allele"])][["founder", "ap_name", "status", "chemotype", "share_alkenyl",
      "share_hydroxyalkyl", "share_methylsulfinyl"]].round(2).to_string(index=False))
