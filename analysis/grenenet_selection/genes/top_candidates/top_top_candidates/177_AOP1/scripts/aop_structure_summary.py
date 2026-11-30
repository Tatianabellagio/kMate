#!/usr/bin/env python
"""Summarise aop_locus_structure.py per assembly: gene order / orientation / copy number, the Col-0 copies kept,
which gene the AOP2 promoter drives, and the reading frame of every AOP copy; then by genotype and chemotype.

Orientation is relative to the Col-0 copy of each gene ('+' = as in Col-0). Promoter: the Col-0 AOP2 5' flank
(Chr4 1,353,855-1,355,666, between AOP2's 5' end and AT4G03063) mapped onto each locus; the gene it drives is the
AOP copy whose 5' end lies within 500 bp of the promoter, oriented to be transcribed from it.
Writes scripts/out/aop_structure_per_asm.csv. Env kmate.
"""
import os, subprocess, glob
import numpy as np, pandas as pd, pysam
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = f"{HERE}/out"
MM2 = "/global/home/users/tbellg/miniforge3/envs/kmate/bin/minimap2"
COL = "/global/scratch/users/tbellg/pang/pang_1001gplus/20260209_Exposito-Alonso/chr_only/TAIR10.chr.iupacN.fa"
PLEN = {"AOP2": 432, "AOP3": 411, "AOP1": 322}
PROM = ("Chr4", 1353855, 1355666)                       # AOP2 is on the minus strand: its promoter lies to the right

with pysam.FastaFile(COL) as f: prom = f.fetch(PROM[0], PROM[1] - 1, PROM[2])
pf = f"{OUT}/aop2_promoter.fa"; open(pf, "w").write(f">AOP2prom\n{prom}\n")

C = pd.read_csv(f"{OUT}/aop_copies.csv"); M = pd.read_csv(f"{OUT}/aop_orfs.csv"); R = pd.read_csv(f"{OUT}/aop_regions.csv")
G = pd.read_csv(f"{OUT}/aop_chemotype.csv")
M["gene"] = M.prot.str.split("_").str[0]
rows = []
for a, d in C.groupby("asm"):
    full = d[d.qcov >= 0.8].sort_values("start")
    order = " ".join(f"{g}{s}" for g, s in zip(full.gene, full.strand))
    # the Col-0-position copies: the first AOP3 after AT4G03040 and the last AOP1 before BSL1, in Col orientation
    n = {g: int((full.gene == g).sum()) for g in ("AOP3", "AOP2", "AOP1", "AT4G03063")}
    # reading frames, per AOP copy: best miniprot alignment overlapping it
    orf = []
    for _, c in full[full.gene.isin(PLEN)].iterrows():
        m = M[(M.asm.astype(str) == str(a)) & (M.te >= c.start) & (M.ts <= c.end)]
        if not len(m): orf.append(f"{c.gene}{c.strand}@{c.start}:no-aln"); continue
        own = m[m.gene == c.gene]; b = (own if len(own) else m).sort_values("identity", ascending=False).iloc[0]
        cov = (b.qe - b.qs + 1) / PLEN[b.gene]
        state = "intact" if (b.frameshift == 0 and b.stop == 0 and cov >= 0.95) else \
                f"fs{b.frameshift}_stop{b.stop}_cov{cov:.2f}"
        orf.append(f"{c.gene}{c.strand}@{c.start}:{state}:{b.gene}{b.identity:.3f}")
    # which gene the AOP2 promoter drives
    lf = f"{OUT}/fa/{a}.locus.fa"; drv = ""
    if os.path.exists(lf):
        r = subprocess.run([MM2, "-x", "asm20", "-N", "5", "--secondary=yes", lf, pf], capture_output=True, text=True)
        hits = [l.split("\t") for l in r.stdout.splitlines()]
        hits = [h for h in hits if (int(h[3]) - int(h[2])) >= 0.5 * int(h[1])]
        out = []
        for h in hits:
            st, ts, te = h[4], int(h[7]) + 1, int(h[8])
            # promoter '+' (as in Col-0) fires leftwards in locus coordinates (AOP2 is minus): the driven gene ends
            # just left of ts and is oriented like AOP2 ('+' for AOP2, '-' for the plus-strand AOP3 / AOP1)
            if st == "+": cand = full[(abs(full.end - ts) <= 500)]
            else:         cand = full[(abs(full.start - te) <= 500)]
            want = {"AOP2": "+" if st == "+" else "-", "AOP3": "-" if st == "+" else "+", "AOP1": "-" if st == "+" else "+"}
            cand = cand[pd.Series([want.get(g) == s for g, s in zip(cand.gene, cand.strand)], index=cand.index, dtype=bool)]
            out.append(f"{'/'.join(cand.gene) or 'none'}@{ts}")
        drv = ";".join(out) or "promoter not found"
    rows.append(dict(asm=a, order=order, n_AOP3=n["AOP3"], n_AOP2=n["AOP2"], n_AOP1=n["AOP1"],
                     aop2_promoter_drives=drv, orfs=" | ".join(orf)))
S = pd.DataFrame(rows)
S["asm"] = S.asm.astype(str); G["asm"] = G.asm.astype("Int64").astype(str).replace("<NA>", "")
S = S.merge(G[["asm", "founder", "ap_name", "status", "chemotype"]], on="asm", how="left")
S.loc[S.asm == "TAIR10", ["ap_name", "status", "chemotype"]] = ["Col-0 (TAIR10)", "reference genome", "methylsulfinyl"]
S = S.merge(R[["asm", "length"]].astype({"asm": str}), on="asm", how="left")
S.to_csv(f"{OUT}/aop_structure_per_asm.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 120)
print(S.groupby(["status", "order"]).size().rename("n").reset_index().sort_values(["status", "n"], ascending=[True, False]).to_string(index=False))
