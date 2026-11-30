#!/usr/bin/env python
"""Flag table: long-read deletion and insertion calls next to an assembly gap that may be assembly artefacts.

Decision (2026-10-20): arch3v2 keeps these calls (no extra mask; about a hundred calls genome-wide are contradicted by
the founder's own reads, too few to matter for burden). Any GEA or candidate hit on one of these records must be checked: the
deletion may be reference sequence the assembly simply did not reach before a scaffold gap.

Rows: every DELETION or INSERTION carrier call (length-changing atom) of a long-read founder within 50 bp of one of its
own assembly-gap atoms (ALT contains N), any bubble, from results/site_reads.csv (gap_adjacent_check.py), joined to the
arch3v2 panel record by pos:ref>alt (each atomic variant is one panel record; chrom names the per-chromosome panel).
One row per (record, flagged founder): a record carried by several gap founders has several rows, and their verdicts
can differ. kind: anchored (REF and ALT share the first base, the other allele is that base alone) or complex.
reads_verdict: what the founder's own short reads say (carrier = supported; non-carrier = contradicted; other =
undecided). n_carriers / n_called: the record's carriers and genotyped founders in arch3v2 (of 231), to judge how much
the flagged founder weighs in its frequency (-1 when the record is not in arch3v2). in_arch3v2 = the record is in the
arch3v2 final panel (False = dropped as monomorphic once the gap mask turned its only REF calls missing). Counts are per
row (founder call), not per record.
Output: results/gap_adjacent_indel_flags.tsv. Env: kmate. Usage: python flag_table.py
"""
import os
import numpy as np, pandas as pd

K = "/global/scratch/projects/fc_moilab/tbellg/kmate"
HERE = os.path.dirname(os.path.abspath(__file__))
D = pd.read_csv(f"{HERE}/results/site_reads.csv", dtype={"founder": str}, keep_default_na=False)
import scipy.sparse as sp
D = D[(D.group == "candidate") & D.type.isin(["DEL", "INS"])].copy()
D["kind"] = np.where([(len(r) == 1 or len(a) == 1) and r[0] == a[0] for r, a in zip(D.ref, D.alt)], "anchored", "complex")
D["key"] = D.pos.astype(str) + ":" + D.ref + ">" + D.alt
D["reads_verdict"] = np.where(D.verdict.isin(["carrier", "carrier (one-sided)"]), "carrier (supported)",
                     np.where(D.verdict.isin(["non-carrier", "non-carrier (one-sided)"]), "non-carrier (contradicted)",
                              "undecided: " + D.verdict))
out = []
for c, g in D.groupby("chrom"):
    pre = f"{K}/panel/arch3v2/chr{c}/var_pa_231_arch3v2_chr{c}"
    m = np.load(f"{pre}.meta.npz", allow_pickle=True)
    keys = pd.Index([f"{p}:{r}>{a}" for p, r, a in zip(m["pos"].tolist(), m["ref"].tolist(), m["alt"].tolist())])
    P = sp.load_npz(f"{pre}.var_pa.npz").tocsc(); C = sp.load_npz(f"{pre}.var_called.npz").tocsc()
    i = keys.get_indexer(g.key); ok = i >= 0
    ncar = np.asarray(P.sum(0)).ravel(); ncal = np.asarray((C > 0).sum(0)).ravel()
    out.append(g.assign(chrom=f"Chr{c}", in_arch3v2=ok, n_carriers=np.where(ok, ncar[np.maximum(i, 0)], -1),
                        n_called=np.where(ok, ncal[np.maximum(i, 0)], -1)))
T = pd.concat(out)
for col in ("dist", "gap_nrun", "reads_with", "reads_without"):
    T[col] = pd.to_numeric(T[col], errors="coerce").astype("Int64")
T = T[["chrom", "pos", "ref", "alt", "key", "type", "kind", "size", "founder", "dist", "same_allele", "gap_nrun",
       "lr_carriers_other", "n_carriers", "n_called", "reads_with", "reads_without", "reads_verdict", "in_arch3v2"]
      ].sort_values(["chrom", "pos", "founder"])
T.to_csv(f"{HERE}/results/gap_adjacent_indel_flags.tsv", sep="\t", index=False)
print(f"{len(T)} flagged calls ({T.key.nunique()} records, {T[T.in_arch3v2].key.nunique()} in arch3v2)")
print(T.groupby(["type", "kind", "reads_verdict"]).size().unstack(fill_value=0).to_string())
