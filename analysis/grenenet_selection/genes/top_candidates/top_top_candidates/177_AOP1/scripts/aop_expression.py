#!/usr/bin/env python
"""1001T expression of AOP2 / AOP3 / AOP1 (and neighbours), GS-AOP event carriers vs called non-carriers.

Same test as genes/convergence/carrier_expression_test.py (imported read-only): Mann-Whitney on CPM with zeros kept
(`CT.expression`, the project's one expression rule), lineage control = the same carrier split on the 300 control
genes, p_emp = share of control genes differing at least as strongly. Carriers = the event (any of the 8 member records, scripts/out/aop_founder_genotypes.csv); the
+23,562 bp allele (Ler-1, 6180) is reported on its own and counted with the non-carriers, as the event does.
Caveat: 1001T reads were mapped to TAIR10, where AOP2 / AOP3 / AOP1 are 96-99% identical to the extra copies, so a
carrier's reads from an extra copy land on whichever Col-0 paralog they match best.
Writes scripts/out/aop_expression.csv. Env kmate.
"""
import os, sys
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", "convergence")))
import carrier_expression_test as CT                       # expression(), mw(), control_matrix() -- read only
GENES = {"AT4G03040": "AT4G03040", "AT4G03050": "AOP3", "AT4G03060": "AOP2", "AT4G03063": "AT4G03063",
         "AT4G03070": "AOP1", "AT4G03080": "BSL1"}
X = CT.expression(list(GENES))                            # accession (int) x gene CPM: the project's one expression rule
missing = [g for g in GENES if g not in X.columns]
G = pd.read_csv(f"{HERE}/out/aop_founder_genotypes.csv")
car = set(G.founder[G.status == "carrier"]); oth = set(G.founder[G.status == "other_allele"])
ref = set(G.founder[G.status.isin(["ref", "other_allele"])])
ctl = CT.control_matrix()
out = []
for g, sym in GENES.items():
    if g not in X.columns: out.append(dict(gene=g, sym=sym, status="not in 1001T matrix")); continue
    r = X[g]; cc = [a for a in r.index if a in car and np.isfinite(r[a])]; rr = [a for a in r.index if a in ref and np.isfinite(r[a])]
    p = CT.mw(r.reindex(cc).values, r.reindex(rr).values)
    pc = np.array([CT.mw(ctl[c].reindex(cc).values, ctl[c].reindex(rr).values) for c in ctl.columns]); pc = pc[np.isfinite(pc)]
    oo = [a for a in r.index if a in oth and np.isfinite(r[a])]
    out.append(dict(gene=g, sym=sym, n_car=len(cc), n_ref=len(rr), med_cpm_car=r.reindex(cc).median(),
                    med_cpm_ref=r.reindex(rr).median(), frac_zero_car=(r.reindex(cc) == 0).mean(),
                    frac_zero_ref=(r.reindex(rr) == 0).mean(), p_mw=p,
                    p_lineage=(np.sum(pc <= p) + 1) / (len(pc) + 1) if np.isfinite(p) else np.nan,
                    other_allele_cpm=";".join(f"{a}:{r[a]:.1f}" for a in oo)))
D = pd.DataFrame(out); D.to_csv(f"{HERE}/out/aop_expression.csv", index=False)
pd.set_option("display.width", 200); print(D.round(4).to_string(index=False))
print("carriers with expression:", sorted(set(X.index) & car))
