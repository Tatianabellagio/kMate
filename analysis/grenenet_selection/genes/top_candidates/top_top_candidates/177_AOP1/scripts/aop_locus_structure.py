#!/usr/bin/env python
"""GS-AOP locus structure in every long-read assembly vs Col-0 (177_AOP1 only; reads, never writes, shared data).

For each assembly (and TAIR10 itself as a control):
  1. anchor the locus with two Col-0 flanks (Chr4 1,328,000-1,338,000 and 1,366,000-1,376,000) mapped to the
     assembly's Chr4, and cut the assembly sequence between them
  2. copies: the Col-0 genomic sequence of AT4G03040, AOP3, AOP2 (pseudogene), AT4G03063, AOP1 and BSL1 mapped onto
     that sequence (minimap2 asm20, all chains), hits covering >= 80% of the gene kept
  3. reading frames: AOP2 (Cvi, Q945B5 -- functional), AOP3 (Col, Q9ZTA1) and AOP1 (Col, Q9ZTA3) proteins aligned
     with miniprot (spliced, frameshift-aware); per locus the protein that aligns best, with its frameshifts and
     in-frame stops
  4. a whole-region PAF (Col-0 locus vs the assembly's) for dot plots

Writes scripts/out/: aop_regions.csv, aop_copies.csv, aop_orfs.csv, paf/<asm>.region.paf, fa/<asm>.locus.fa.
Env kmate (pysam, minimap2); miniprot from env novelseq. Run with sbatch.
"""
import os, re, glob, subprocess, tempfile
import pandas as pd, pysam

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = f"{HERE}/out"; FA = f"{OUT}/fa"; PAF = f"{OUT}/paf"
for d in (OUT, FA, PAF): os.makedirs(d, exist_ok=True)
ASM_DIR = "/global/scratch/users/tbellg/pang/pang_1001gplus/20260209_Exposito-Alonso/chr_only"
COL = f"{ASM_DIR}/TAIR10.chr.iupacN.fa"
MM2 = "/global/home/users/tbellg/miniforge3/envs/kmate/bin/minimap2"
MP = "/global/home/users/tbellg/miniforge3/envs/novelseq/bin/miniprot"
PROT = f"{HERE}/ref/aop_proteins_uniprot.fa"
T = str(os.environ.get("SLURM_CPUS_PER_TASK", 4))

LOCUS = ("Chr4", 1328000, 1376000)                       # Col-0 coordinates, 1-based inclusive
FLANK_L = ("Chr4", 1328000, 1338000); FLANK_R = ("Chr4", 1366000, 1376000)
GENES = {"AT4G03040": (1341083, 1343140, "+"), "AOP3": (1344182, 1346501, "+"), "AOP2": (1351980, 1353854, "-"),
         "AT4G03063": (1355667, 1356018, "+"), "AOP1": (1358432, 1359698, "+"), "BSL1": (1359655, 1365475, "-")}
PROTS = {"Q945B5": "AOP2", "Q9ZTA1": "AOP3", "Q9ZTA3": "AOP1"}  # the reference protein per gene

col = pysam.FastaFile(COL)
def col_seq(c, s, e): return col.fetch(c, s - 1, e)
def write_fa(path, recs):
    with open(path, "w") as f:
        for n, s in recs: f.write(f">{n}\n{s}\n")

tmp = tempfile.mkdtemp(dir=OUT)
write_fa(f"{tmp}/flanks.fa", [("L", col_seq(*FLANK_L)), ("R", col_seq(*FLANK_R))])
write_fa(f"{tmp}/genes.fa", [(g, col_seq("Chr4", s, e)) for g, (s, e, _) in GENES.items()])
write_fa(f"{FA}/TAIR10.locus.fa", [("TAIR10", col_seq(*LOCUS))])
prot = {}
for rec in pysam.FastxFile(PROT):
    acc = rec.name.split("|")[1]
    if acc in PROTS: prot[acc] = rec.sequence
write_fa(f"{tmp}/prot.fa", [(f"{PROTS[a]}_{a}", s) for a, s in prot.items()])

def paf(ref, qry, preset="asm20", extra=()):
    r = subprocess.run([MM2, "-x", preset, "-c", "-t", T, *extra, ref, qry], capture_output=True, text=True, check=True)
    cols = ["q", "qlen", "qs", "qe", "strand", "t", "tlen", "ts", "te", "nmatch", "alen", "mapq"]
    rows = [l.split("\t")[:12] + [l.rstrip("\n")] for l in r.stdout.splitlines()]
    D = pd.DataFrame(rows, columns=cols + ["line"])
    for c in ("qlen", "qs", "qe", "tlen", "ts", "te", "nmatch", "alen", "mapq"): D[c] = D[c].astype(int)
    D["tp"] = D.line.str.extract(r"tp:A:(\w)")
    return D

def region(asm):
    """the assembly's locus: between the left and right Col-0 flank hits on Chr4"""
    if asm == "TAIR10": return "Chr4", LOCUS[1], LOCUS[2], "+", ""
    fa = f"{ASM_DIR}/{asm}.chr.fa"
    sub = f"{tmp}/{asm}.chr4.fa"
    with pysam.FastaFile(fa) as f:
        if "Chr4" not in f.references: return None
        write_fa(sub, [("Chr4", f.fetch("Chr4"))])
    D = paf(sub, f"{tmp}/flanks.fa")
    D = D[(D.tp == "P") & (D.t == "Chr4")]
    best = {q: g.sort_values("nmatch", ascending=False).iloc[0] for q, g in D.groupby("q")}
    if set(best) != {"L", "R"}: return None
    L, R = best["L"], best["R"]
    if L.strand != R.strand: return None
    if L.strand == "+": s, e = L.ts + 1 + (LOCUS[1] - FLANK_L[1]) - L.qs, R.te + (LOCUS[2] - FLANK_R[2]) + (R.qlen - R.qe)
    else:              s, e = R.ts + 1 - (R.qlen - R.qe), L.te + (L.qs)      # minus: locus reverse-complemented
    note = f"L {L.nmatch}/{L.qlen} R {R.nmatch}/{R.qlen}"
    return "Chr4", int(s), int(e), L.strand, note

def revcomp(s): return s[::-1].translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))

def miniprot(locus_fa):
    r = subprocess.run([MP, "-t", T, "--gff", "-p", "0.2", "--outs", "0.2", "-N", "30", locus_fa, f"{tmp}/prot.fa"], capture_output=True, text=True, check=True)
    rows = []
    for l in r.stdout.splitlines():
        if l.startswith("#") or "\tmRNA\t" not in l: continue
        f = l.split("\t"); a = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
        tgt = a.get("Target", "").split()
        rows.append(dict(prot=tgt[0], ts=int(f[3]), te=int(f[4]), strand=f[6], identity=float(a.get("Identity", 0)),
                         positive=float(a.get("Positive", 0)), qs=int(tgt[1]), qe=int(tgt[2]),
                         frameshift=int(a.get("Frameshift", 0)), stop=int(a.get("StopCodon", 0)), rank=int(a.get("Rank", 1))))
    return pd.DataFrame(rows)

asms = os.environ["AOP_ASMS"].split(",") if os.environ.get("AOP_ASMS") else ["TAIR10"] + sorted(os.path.basename(f).split(".")[0] for f in glob.glob(f"{ASM_DIR}/*.chr.fa") if "TAIR10" not in f)
REG, COP, ORF = [], [], []
for a in asms:
    try:
        rg = region(a)
    except Exception as ex:
        print(a, "region failed:", ex); continue
    if rg is None:
        print(a, "no anchored locus"); REG.append(dict(asm=a, ok=False)); continue
    c, s, e, st, note = rg
    if a == "TAIR10": seq = col_seq(c, s, e)
    else:
        with pysam.FastaFile(f"{ASM_DIR}/{a}.chr.fa") as f: seq = f.fetch(c, s - 1, e)
        if st == "-": seq = revcomp(seq)
    lf = f"{FA}/{a}.locus.fa"; write_fa(lf, [(a, seq)])
    REG.append(dict(asm=a, ok=True, chrom=c, start=s, end=e, strand=st, length=len(seq), anchors=note))
    # copies of the Col-0 genes
    G = paf(lf, f"{tmp}/genes.fa", extra=("-N", "50", "-p", "0.3", "--secondary=yes"))
    for _, h in G.iterrows():
        cov = (h.qe - h.qs) / h.qlen
        if cov < 0.3: continue                           # partial copies kept; qcov says how much of the gene
        COP.append(dict(asm=a, gene=h.q, start=h.ts + 1, end=h.te, strand=h.strand, qcov=round(cov, 3),
                        identity=round(h.nmatch / h.alen, 4), tp=h.tp))
    # reading frames
    M = miniprot(lf)
    if len(M):
        M["asm"] = a; ORF.append(M)
    # whole region vs Col-0, for dot plots
    with open(f"{PAF}/{a}.region.paf", "w") as o:
        subprocess.run([MM2, "-x", "asm20", "-c", "-t", T, "-N", "50", "-p", "0.3", "--secondary=yes",
                        f"{FA}/TAIR10.locus.fa", lf], stdout=o, stderr=subprocess.DEVNULL, check=True)
    print(a, c, s, e, st, len(seq), note, flush=True)

pd.DataFrame(REG).to_csv(f"{OUT}/aop_regions.csv", index=False)
C = pd.DataFrame(COP)
# a copy = one placement; drop secondary chains that overlap a stronger hit of the same gene by > 50%
keep = []
for (a, g), d in C.sort_values("identity", ascending=False).groupby(["asm", "gene"], sort=False):
    taken = []
    for _, r in d.iterrows():
        if any(min(r.end, e) - max(r.start, s) > 0.5 * (r.end - r.start) for s, e in taken): continue
        taken.append((r.start, r.end)); keep.append(r)
pd.DataFrame(keep).sort_values(["asm", "start"]).to_csv(f"{OUT}/aop_copies.csv", index=False)
pd.concat(ORF).to_csv(f"{OUT}/aop_orfs.csv", index=False)
print("done", len(REG), "assemblies")
