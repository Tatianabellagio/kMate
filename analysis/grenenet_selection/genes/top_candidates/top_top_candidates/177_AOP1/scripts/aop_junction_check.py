#!/usr/bin/env python
"""Audit of the structural claims, per carrier-type assembly (and Ler-1):
  windows   the assembly locus cut into 1 kb windows, each mapped to the Col-0 locus (best hit): Col-0 coordinate and
            orientation, so the block's composition is read off directly, not from one chained alignment
  junctions where Col-0 homology stops on each side of the block: (a) the carriers' own AOP2 at its 5' end, measured
            against the Col-0 AOP2 start codon (Chr4 1,353,853-1,353,855, minus strand); (b) the Col-0 AOP2 upstream
            region at the block's right end, and which Col-0 gene sequence it joins
Coordinates: 'locus' = position in the cut locus (Col-0 locus starts at Chr4 1,328,000 = locus 1).
Writes scripts/out/aop_windows.csv and aop_junctions.csv. Env kmate."""
import os, subprocess, glob
import pandas as pd, pysam
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = f"{HERE}/out"
MM2 = "/global/home/users/tbellg/miniforge3/envs/kmate/bin/minimap2"
COLFA = f"{OUT}/fa/TAIR10.locus.fa"; OFF = 1328000 - 1
ATG = 1353855                                            # first base of the AOP2 start codon (minus strand)
S = pd.read_csv(f"{OUT}/aop_structure_per_asm.csv", dtype={"asm": str})
car = S[S.order.str.contains("AOP1- AT4G03063- AOP3\\+ AOP2- AOP3-", regex=True)]

def mapq(seqs, preset="asm20"):
    q = f"{OUT}/_q.fa"; open(q, "w").write("".join(f">{n}\n{s}\n" for n, s in seqs))
    r = subprocess.run([MM2, "-x", preset, "-c", "--secondary=no", COLFA, q], capture_output=True, text=True, check=True)
    best = {}
    for l in r.stdout.splitlines():
        f = l.split("\t"); n = f[0]; nm = int(f[9])
        if n not in best or nm > best[n][-1]: best[n] = (int(f[2]), int(f[3]), f[4], int(f[7]) + 1 + OFF, int(f[8]) + OFF, int(f[9]) / int(f[10]), nm)
    return best

W, J = [], []
for _, s in car.iterrows():
    seq = pysam.FastaFile(f"{OUT}/fa/{s.asm}.locus.fa").fetch(s.asm)
    for st in range(20000, min(len(seq), 52000), 1000):
        w = seq[st:st + 1000]; b = mapq([("w", w)]).get("w")
        W.append(dict(asm=s.asm, name=s.ap_name, locus_from=st + 1, col_from=b[3] if b else None, col_to=b[4] if b else None,
                      strand=b[2] if b else None, ident=round(b[5], 3) if b else None))
    # (a) own AOP2 5' end: map 3 kb ending at the block start in 50 bp steps outwards -> last base with Col-0 AOP2 homology
    C = pd.read_csv(f"{OUT}/aop_copies.csv", dtype={"asm": str}); C = C[(C.asm == s.asm) & (C.qcov >= 0.8)].sort_values("start")
    own2 = C[(C.gene == "AOP2") & (C.strand == "+")].iloc[0]
    seg = seq[own2.start - 1: own2.end + 400]               # own AOP2 plus 400 bp past its 5' end (into the block)
    b = mapq([("a", seg)], "asm5")["a"]
    # Col-0 is minus strand here: the 5'-most Col base the carrier still matches is the alignment's Col end (col_to)
    J.append(dict(asm=s.asm, name=s.ap_name, side="own AOP2 5' end", col_last=b[4], bp_short_of_ATG=ATG - b[4],
                  codons_lost=round((ATG - b[4]) / 3, 1), qcov_into_block=b[1] - (own2.end - own2.start + 1), ident=round(b[5], 4)))
    # (b) the Col-0 AOP2 upstream region at the block's right end, and what lies just left of it
    up = pysam.FastaFile(COLFA).fetch("TAIR10")[ATG - OFF: 1355666 - OFF]        # Col-0 1,353,856-1,355,666
    q = f"{OUT}/_up.fa"; open(q, "w").write(f">up\n{up}\n")
    r = subprocess.run([MM2, "-x", "asm5", "-c", "-N", "5", "--secondary=yes", f"{OUT}/fa/{s.asm}.locus.fa", q], capture_output=True, text=True)
    for l in r.stdout.splitlines():
        f = l.split("\t"); qs, qe, ts, te = int(f[2]), int(f[3]), int(f[7]), int(f[8])
        left = seq[max(0, ts - 300): ts] if f[4] == "+" else seq[te: te + 300]          # the 300 bp the region abuts
        bl = mapq([("l", left)], "asm20").get("l")
        J.append(dict(asm=s.asm, name=s.ap_name, side=f"AOP2 upstream region copy at locus {ts + 1}-{te} ({f[4]})",
                      col_last=None, bp_short_of_ATG=qs if f[4] == "+" else None,
                      abuts_col=f"{bl[3]}-{bl[4]} ({bl[2]})" if bl else "no Col-0 hit", ident=round(int(f[9]) / int(f[10]), 4)))
pd.DataFrame(W).to_csv(f"{OUT}/aop_windows.csv", index=False); pd.DataFrame(J).to_csv(f"{OUT}/aop_junctions.csv", index=False)
pd.set_option("display.width", 220); pd.set_option("display.max_colwidth", 80)
print(pd.DataFrame(J).to_string(index=False))
w = pd.DataFrame(W); print(w[w.asm == car.asm.iloc[0]].to_string(index=False))
