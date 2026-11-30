#!/usr/bin/env python
"""v2 layer -- does carrying the unit change its target gene's expression? (carrier vs non-carrier, 1001 Transcriptomes)

The gene-level test of carrier_expression_test.py, on UNITS, with its helpers (one expression rule, one test):
  carriers / non-carriers  founders carrying ANY member allele of the unit (exact union from var_pa, v2/units.py -- no VCF
                   size-tolerance guess) / founders called at the unit (any member) that do not carry it
  expression       the target gene's CPM per accession (`CT.expression` = `lib.expression`: batch-corrected, length-normalised
                   CPM, 0 kept, replicates averaged); the lineage-control genes on the same scale (`CT.control_matrix()`)
  gene level       Mann-Whitney on CPM (`CT.mw`), carriers vs called non-carriers, accessions at 0 CPM kept (`CT.detected`);
                   median CPM per group (med_raw_car / med_raw_ref, the column names of carrier_expression_test.csv),
                   fold = (median + 1) ratio, fraction at 0 CPM; mean_car / mean_ref = mean log2(CPM + 1), diff = their difference
  lineage control  the SAME split tested on the control genes; p_emp = (#control p <= p_gene + 1) / (#control + 1)
                   (carriers share ancestry, and ancestry shifts expression genome-wide; only a difference that beats the
                   control is attributable)
Tested units: every unit with a functional handle (v2_functional_units.csv in V2_DIR).
Output: V2_DIR/v2_layer_expression.csv (default results{lib.VSUF}/candidate_list_v2_events_cr50/, KMATE_PANEL), read by step4_merge_evidence.py.
env: kmate. Compute node.
"""
import os, sys
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); CONV = os.path.dirname(HERE)
sys.path.insert(0, HERE); sys.path.insert(0, CONV)
import units as UN                                              # noqa: E402
import carrier_expression_test as CT                            # noqa: E402  (expression helpers; 1001T, panel-independent)
lib = UN.lib
V2 = os.environ.get("V2_DIR", os.path.join(CONV, f"results{lib.VSUF}", "candidate_list_v2_events_cr50"))   # the panel version's (KMATE_PANEL); V2_DIR: another pool


def main():
    F = pd.read_csv(f"{V2}/v2_functional_units.csv")[["unit", "target_gene", "vclass", "ftier"]].drop_duplicates()
    print(f"{len(F):,} (unit, target gene) pairs; loading expression ...", flush=True)
    X = CT.expression(F.target_gene.dropna().unique())          # accession (int) x gene CPM
    ctl = CT.control_matrix()
    print(f"expression: {X.shape[1]} genes x {X.shape[0]} accessions; control {ctl.shape[1]} genes", flush=True)

    founders, car, cal = UN.carrier_matrix(F.unit.values)
    fid = np.array([int(x) if str(x).isdigit() else -1 for x in founders])
    rows = []
    for j, r in enumerate(F.itertuples()):
        out = dict(unit=r.unit, gene=r.target_gene, n_carriers_panel=int(car[:, j].sum()), n_called_noncarrier_panel=int((cal[:, j] & ~car[:, j]).sum()))
        if r.target_gene not in X.columns:
            out["status"] = "gene not in 1001T"; rows.append(out); continue
        cset = set(fid[car[:, j]]); rset = set(fid[cal[:, j] & ~car[:, j]])
        rg = CT.detected(X[r.target_gene])
        cc = [a for a in rg.index if a in cset and np.isfinite(rg[a])]
        rr = [a for a in rg.index if a in rset and np.isfinite(rg[a])]
        yc, yr = rg.reindex(cc), rg.reindex(rr)
        out.update(n_car_expr=len(cc), n_ref_expr=len(rr), med_raw_car=yc.median(), med_raw_ref=yr.median(),
                   frac_car_zero=float((yc == 0).mean()) if cc else np.nan, frac_ref_zero=float((yr == 0).mean()) if rr else np.nan,
                   fold=(yc.median() + 1) / (yr.median() + 1) if cc and rr else np.nan,
                   mean_car=np.log2(yc + 1).mean(), mean_ref=np.log2(yr + 1).mean())
        out["diff"] = out["mean_car"] - out["mean_ref"]
        out["p_gene"] = CT.mw(yc.values, yr.values)
        if len(cc) >= CT.MIN_N and len(rr) >= CT.MIN_N:
            pc = np.array([CT.mw(ctl[c].reindex(cc).values, ctl[c].reindex(rr).values) for c in ctl.columns]); pc = pc[np.isfinite(pc)]
            out["ctl_frac_p05"] = float((pc < 0.05).mean())
            if np.isfinite(out["p_gene"]):
                out["p_emp"] = float((np.sum(pc <= out["p_gene"]) + 1) / (len(pc) + 1))
        out["status"] = "tested" if np.isfinite(out.get("p_gene", np.nan)) else f"too few carriers with expression ({len(cc)})"
        rows.append(out)
        if (j + 1) % 300 == 0:
            print(f"  {j + 1:,}/{len(F):,}", flush=True)
    D = pd.DataFrame(rows)
    D.to_csv(f"{V2}/v2_layer_expression.csv", index=False)
    print(D.status.str.replace(r" \(.*", "", regex=True).value_counts().to_string())
    t = D[D.status == "tested"]
    print(f"\ntested {len(t):,} | p_emp <= 0.05: {int((t.p_emp <= 0.05).sum())} | fold < 0.5 (carriers lower): {int((t.fold < 0.5).sum())}")
    print(f"wrote {V2}/v2_layer_expression.csv")


if __name__ == "__main__":
    main()
