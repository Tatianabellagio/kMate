#!/usr/bin/env python
"""Rename the P lines of crk_anchored.gfa as <group>_<accession name>. Group = the founder's alleles in our event tube map
(sv_tubemap_events_haplotypes.csv), by priority. ins4886 = the +4,886 bp CRK10 insertion (sv1). ins978 = the +978 bp
insertion at the same site. del115 = the -115 bp CRK15 deletion (sv2), without either insertion. none = none of these
(or no call). notfounder = assemblies that are not GrENE-Net founders. Col0 = TAIR10. Assembly -> 1001G ID via
data/sv_panel_to_accession_id.tsv. Writes crk_grouped.gfa and crk_path_order.txt (paths sorted by group). Env kmate."""
import os
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
M = pd.read_csv("/global/scratch/projects/fc_moilab/tbellg/kmate/data/sv_panel_to_accession_id.tsv", sep="\t", dtype=str)
acc = dict(zip(M.Assembly_ID, M.Accession_ID)); nm = dict(zip(M.Assembly_ID, M.Accession_name))
H = pd.read_csv(f"{HERE}/../sv_tubemap_events_haplotypes.csv", dtype={"founders": str})
grp = {}
for r in H.itertuples():
    g = ("ins4886" if "4,88" in r.site_12136880 else "ins978" if "978" in r.site_12136880
         else "del115" if r.site_12155071 == "-115 bp" else "none")
    for f in r.founders.split(): grp[f] = g
print("haplotype rows:", len(H), "| founders grouped:", len(grp))
out, order = [], []
for l in open(f"{HERE}/crk_anchored.gfa"):
    if not l.startswith("P\t"): out.append(l); continue
    f = l.split("\t"); a = f[1].split("#")[0]
    g = "Col0" if a.startswith("TAIR10") else grp.get(acc.get(a, ""), "notfounder")
    name = f"{g}_{nm.get(a, a)}#{f[1].split('#')[1]}".replace(" ", "")
    f[1] = name; out.append("\t".join(f)); order.append((g, name))
rank = {"Col0": 0, "ins4886": 1, "ins978": 2, "del115": 3, "none": 4, "notfounder": 5}
order.sort(key=lambda t: (rank[t[0]], t[1]))
open(f"{HERE}/crk_grouped.gfa", "w").writelines(out)
open(f"{HERE}/crk_path_order.txt", "w").write("\n".join(n for _, n in order) + "\n")
print(pd.Series([g for g, _ in order]).value_counts().to_string())
