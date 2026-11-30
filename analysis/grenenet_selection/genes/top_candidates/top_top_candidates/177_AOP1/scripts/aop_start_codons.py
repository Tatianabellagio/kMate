#!/usr/bin/env python
"""Start-codon audit: for every AOP2 / AOP3 copy (aop_copies.csv, >= 80% of the gene) in every assembly, the first
residues the genome encodes where miniprot aligns the reference protein's N-terminus (Cvi AOP2 Q945B5 for AOP2 copies,
Col-0 AOP3 Q9ZTA1 for AOP3 copies). miniprot's 'aligned from aa 1' is NOT proof of a start codon: it aligned Ra-0's
inserted AOP2 from aa 1 with R in place of M. Here the copy has a start only if the genome residue at query position 1
is M. Writes scripts/out/aop_start_codons.csv. Env kmate + miniprot (novelseq)."""
import os, re, subprocess
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = f"{HERE}/out"
MP = "/global/home/users/tbellg/miniforge3/envs/novelseq/bin/miniprot"
REF = {"AOP2": "AOP2V_ARATH", "AOP3": "AOP3C_ARATH"}
prot = {}; cur = None
for l in open(f"{HERE}/ref/aop_proteins_uniprot.fa"):
    if l.startswith(">"): cur = l.split("|")[2].split()[0]; prot[cur] = ""
    else: prot[cur] += l.strip()
for g, k in REF.items(): open(f"{OUT}/_{g}.fa", "w").write(f">{g}\n{prot[k]}\n")
C = pd.read_csv(f"{OUT}/aop_copies.csv", dtype={"asm": str}); C = C[(C.qcov >= 0.8) & C.gene.isin(REF)]
S = pd.read_csv(f"{OUT}/aop_structure_per_asm.csv", dtype={"asm": str})
S["cls"] = S.order.map(lambda o: "carrier-type" if "AOP1- AT4G03063- AOP3+ AOP2- AOP3-" in o else ("Col-type" if o == "AT4G03040+ AOP3+ AOP2+ AT4G03063+ AOP1+ BSL1+" else "other"))
rows = []
for a in C.asm.unique():
    for g in REF:
        r = subprocess.run([MP, "--aln", "-p", "0.2", "--outs", "0.2", "-N", "20", f"{OUT}/fa/{a}.locus.fa", f"{OUT}/_{g}.fa"],
                           capture_output=True, text=True, check=True)
        alns, cur = [], None
        for l in r.stdout.splitlines():
            if not l.startswith("##"):
                f = l.split("\t"); cur = dict(qs=int(f[2]), ts=int(f[7]) + 1, te=int(f[8]), ata=None, aqa=None); alns.append(cur)
            elif cur is not None and l.startswith("##ATA") and cur["ata"] is None: cur["ata"] = l.split("\t")[1]
            elif cur is not None and l.startswith("##AQA") and cur["aqa"] is None: cur["aqa"] = l.split("\t")[1]
        for _, c in C[(C.asm == a) & (C.gene == g)].iterrows():
            m = [x for x in alns if x["te"] >= c.start and x["ts"] <= c.end]
            if not m: rows.append(dict(asm=a, gene=g, copy_start=c.start, strand=c.strand, first_aa="no alignment")); continue
            x = max(m, key=lambda x: min(x["te"], c.end) - max(x["ts"], c.start))
            gen = re.sub(r"[^A-Z*]", "", x["ata"] or "")[:12]; ref = re.sub(r"[^A-Z*-]", "", x["aqa"] or "")[:12]
            rows.append(dict(asm=a, gene=g, copy_start=c.start, strand=c.strand, aln_from_aa=x["qs"] + 1,
                             genome_Nterm=gen, ref_Nterm=ref, has_start=(x["qs"] == 0 and gen[:1] == "M")))
D = pd.DataFrame(rows).merge(S[["asm", "ap_name", "status", "cls"]], on="asm", how="left")
D.to_csv(f"{OUT}/aop_start_codons.csv", index=False)
pd.set_option("display.width", 200)
print(D.groupby(["cls", "gene", "strand", "has_start"]).size().rename("n").to_string())
print(D[(D.cls == "carrier-type")].groupby(["gene", "strand", "genome_Nterm"]).size().rename("n").to_string())
print(D[(D.cls == "Col-type") & (D.gene == "AOP2") & ~D.has_start.astype(bool)][["asm", "ap_name", "genome_Nterm", "ref_Nterm"]].to_string(index=False))
