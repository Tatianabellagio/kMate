#!/usr/bin/env python
"""Which other alleles / SVs at the GS-AOP locus sit on the event's haplotype: every panel record with |ALT-REF| >= 50
within +-30 kb of Chr4:1,353,800; per record, carriers, the overlap with the 24 event carriers and with the +23,562 bp
'other allele' founders, and r2 with the event (founders called at both). Writes scripts/out/aop_nearby_svs.csv."""
import os, numpy as np, pandas as pd, pysam
HERE = os.path.dirname(os.path.abspath(__file__))
VCF = "/global/scratch/projects/fc_moilab/tbellg/kmate/panel/arch3/chr4/merged_231_chr4_final.vcf.gz"
G = pd.read_csv(f"{HERE}/out/aop_founder_genotypes.csv")
S = [str(s) for s in G.founder]
ev = dict(zip(G.founder.astype(str), np.where(G.status == "carrier", 1.0, np.where(G.status == "no_call", np.nan, 0.0))))
oth = set(G.founder.astype(str)[G.status == "other_allele"])
vf = pysam.VariantFile(VCF); rows = []
for r in vf.fetch("Chr4", 1353800 - 30000, 1353800 + 30000):
    for ai, a in enumerate(r.alts or (), 1):
        d = len(a) - len(r.ref)
        if abs(d) < 50 and max(len(a), len(r.ref)) < 50: continue
        g = {}
        for s in S:
            gt = (r.samples[s].get("GT") or (None,))[0]
            g[s] = np.nan if gt is None else float(gt == ai)
        car = {s for s, v in g.items() if v == 1}
        x = np.array([g[s] for s in S]); y = np.array([ev[s] for s in S]); ok = np.isfinite(x) & np.isfinite(y)
        r2 = np.corrcoef(x[ok], y[ok])[0, 1] ** 2 if ok.sum() > 5 and x[ok].std() > 0 and y[ok].std() > 0 else np.nan
        rows.append(dict(pos=r.pos, ref_len=len(r.ref), alt_len=len(a), size=d, n_car=len(car),
                         car_in_event=len(car & {s for s, v in ev.items() if v == 1}), car_other_allele=len(car & oth), r2_event=r2))
D = pd.DataFrame(rows); D.to_csv(f"{HERE}/out/aop_nearby_svs.csv", index=False)
pd.set_option("display.width", 200)
print(D[(D.n_car > 0) & ((D.r2_event > 0.3) | (D.car_other_allele > 0) | (D.pos == 1353800))].round(3).to_string(index=False))
