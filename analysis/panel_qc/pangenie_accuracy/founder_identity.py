#!/usr/bin/env python
"""Which assembly founders can be used to score PanGenie against their own assembly?

Scoring short-read genotypes against a long-read assembly only measures the genotyper if
the reads and the assembly are the same plant line. Otherwise a labelling or seed-stock
difference is charged to PanGenie. Built from reads_vs_assemblies.py (the founder's reads,
genotyped with its own haplotype in the graph, against every one of the 135 assemblies),
with the GrENE-Net panel as an independent third genotyping for context.

Tiers (first match wins):
  mismatch     the reads do not match their own assembly best -> different individuals
  near_twin    another assembly matches the reads within 1.5x of the own assembly: a
               near-identical accession stays in the graph when the founder is removed,
               so leave-one-out is not leave-one-out for this founder
  elevated     own assembly best, but reads-vs-own discordance > ELEVATED (1.5x the
               typical same-individual level): same accession, not certainly the same
               plant line (GrENE-Net mostly confirms: one side sits ~5-10% off)
  verified     own assembly is the clear best match at the typical same-individual level

The headline accuracy uses `verified` only; `verified + elevated` (everything but the
mismatches and twins) is the sensitivity check -- if the two agree, the threshold does not
matter.

Out: founder_identity.csv. env: kmate, seconds.
"""
import glob
import os
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
PG = "/global/scratch/projects/fc_moilab/tbellg/kmate/panel/pangenie_genotyping/data"
ELEVATED = 0.03          # reads vs own assembly nRD; typical same-individual median is ~0.02
TWIN = 1.5               # best other assembly within this factor of the own assembly

D = pd.concat([pd.read_csv(f, dtype={"ecotype": str, "assembly": str}) for f in glob.glob(f"{HERE}/identity/*.csv")])
own = dict(pd.read_csv(f"{PG}/trueloo_founders.tsv", sep="\t", dtype=str).values)
names = pd.read_csv("/global/scratch/projects/fc_moilab/tbellg/kmate/data/sv_panel_to_accession_id.tsv",
                    sep="\t", dtype=str)
a2name = dict(zip(names.Assembly_ID, names.Accession_name))
GN = pd.read_csv(f"{HERE}/grenenet_concordance_by_group.csv", dtype={"acc": str})
GN = GN[(GN.stage == "gq") & (GN.group == "loo") & (GN["filter"] == "none" if "filter" in GN else True)].set_index("acc").nRD
PV = pd.read_csv(f"{HERE}/panel_vs_grenenet_founders.csv", dtype={"founder": str})
PV = PV[PV["filter"] == "none" if "filter" in PV else True].set_index("founder").nRD   # identity: all sites

rows = []
for e, g in D.groupby("ecotype"):
    selfv = g.loc[g.assembly == own[e], "nRD"].iloc[0]
    other = g[g.assembly != own[e]].sort_values("nRD").iloc[0]
    rank = int((g.nRD < selfv).sum()) + 1
    ratio = other.nRD / selfv
    tier = ("mismatch" if rank > 1 else "near_twin" if ratio < TWIN
            else "elevated" if selfv > ELEVATED else "verified")
    rows.append(dict(ecotype=e, assembly=own[e], reads_vs_own=selfv, rank_of_own=rank,
                     best_other=other.assembly, best_other_name=a2name.get(other.assembly, other.assembly),
                     reads_vs_best_other=other.nRD, ratio=ratio,
                     reads_vs_grenenet=GN.get(e), assembly_vs_grenenet=PV.get(e), tier=tier))
R = pd.DataFrame(rows).sort_values(["tier", "reads_vs_own"])
R.to_csv(f"{HERE}/founder_identity.csv", index=False)
print(R.tier.value_counts().to_string())
print(R[R.tier != "verified"].round(4).to_string(index=False))
