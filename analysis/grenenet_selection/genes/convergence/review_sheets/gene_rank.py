#!/usr/bin/env python
"""Rank all gene folders: function score first (literature, 0-5), then an evidence score from the per-variant audit numbers. Prints the table for the chat."""
import glob, os, re
import numpy as np, pandas as pd
H = "/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes/convergence/review_sheets/audit"
os.chdir(H)
R = pd.concat([pd.read_csv(f, sep="\t", dtype=str, quoting=3) for f in sorted(glob.glob("results_batch_*.tsv"))], ignore_index=True)
T = pd.read_csv("gene_audit_table_ordered.csv"); U = pd.read_csv("gene_audit_unitlevel.csv")
assert len(R) == len(T) == 170 and R.name.is_unique and set(R.name) == set(T.name)
secs = ["WHAT IT DOES", "STRESS RELATED?", "CLIMATE ADAPTATION LINK", "WHAT WE SEE IN GrENE-net", "AUDIT FLAGS", "SOURCES"]
bad = [(r.name, s) for r in T.itertuples() for s in secs if s not in open(f"{r.folder}/gene_notes.txt").read()]
inc = [r.name for r in T.itertuples() if re.search(r"INCOMPLETE|NOT SEARCHED|SEARCH NOT RUN", open(f"{r.folder}/gene_notes.txt").read())]
print("folders", len(T), "notes", sum(os.path.exists(f"{f}/gene_notes.txt") for f in T.folder), "missing sections", bad, "incomplete", inc)
D = T.merge(U, on="name", how="left").merge(R[["name", "stress_verdict", "stresses", "function_score", "one_line_function"]], on="name")
D["fs"] = D.function_score.astype(int)
def p(x):
    m = re.search(r"p=([0-9.e-]+)", str(x)); return float(m.group(1)) if m else np.nan
D["nb_p"] = D.best_neighbour.map(p)
D["e_p"] = D.ce_p_emp.fillna(D.expr_p); D["e_fold"] = D.ce_fold.fillna(D.expr_fold)
e = pd.Series(0.0, index=D.index); r = D.u_r.abs(); lo = D.u_r_loo.abs()
e += np.select([r >= .6, r >= .4, r < .2], [2, 1, -1], 0)
e -= ((r >= .2) & (lo < .6 * r)).astype(float)                      # one garden drives it
e += D.u_has_clean.astype(str).eq("True").astype(float)
e += ((D.u_clusters >= 2) | (D.u_n_axes >= 3)).astype(float)
e += D.tier_f.astype(str).str.match(r"F[1-4]_").astype(float) + .5 * D.tier_f.astype(str).str.startswith("F6").astype(float)
e += D.section.astype(str).eq("1_SV").astype(float)
e += ((D.e_p < .05) & ((D.e_fold - 1).abs() > .1)).astype(float)
e += D.snp_blind.astype(str).eq("True").astype(float)
e -= (D.u_carriers < 10).astype(float)
e -= .5 * ((D.nb_p < 1e-3) & ~(D.e_p < .05)).astype(float)         # a nearby gene shows the clearer expression effect
D["ev"] = e
D = D.sort_values(["fs", "ev", "u_nlp"], ascending=False).reset_index(drop=True); D["pos"] = D.index + 1
D["tierS"] = D.tier.map({"top_top": "TT", "top_top_nested": "TT", "top_top_secondary": "TT2", "top": "T", "ranked": "R", "unranked": "U"})
D["sz"] = np.where(D.section.astype(str).eq("1_SV"), "SV" + D.unit_size.fillna(0).astype(int).astype(str), D.unit_size.fillna(0).astype(int).astype(str) + "bp")
D["reg"] = D.tier_f.astype(str).str.extract(r"^F\d_(\w+)")[0].fillna("?").str.replace("CDS_disruptive", "CDS").str.replace("CDS_inframe", "CDS")
D.to_csv("gene_ranking.csv", index=False)
print(D.fs.value_counts().sort_index(ascending=False).to_dict(), "ev range", D.ev.min(), D.ev.max())
for x in D.itertuples():
    ex = "" if not (x.e_p < .05) else f"exp{x.e_fold:.2f}"
    print(f"{x.pos}|{x.symbol}|{x.gene}|{x.tierS}|{x.fs}|{x.ev:.1f}|{x.sz} {x.reg}|{x.u_axis}|{x.u_nlp:.1f}|r{x.u_r:+.2f}|c{x.u_carriers:.0f}|{ex}|{str(x.stresses)[:24]}|{str(x.one_line_function)[:72]}")
