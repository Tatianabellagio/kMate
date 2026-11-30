#!/usr/bin/env python
"""Gene content of each insertion, read from the annotation of an assembly that carries it.

An insertion is absent from TAIR10, so it has no reference coordinates and the TAIR10 GFF cannot say what
it contains. The 1001G+ assemblies the pangenome was built from come with gene annotations of their own
(pang_1001gplus/20260209_Exposito-Alonso/), made the same way for every assembly:
  12_annotation_liftoff_TAIR10_sc0.90   TAIR10 protein-coding genes lifted onto each assembly (Liftoff
                                        1.6.3, -copies -sc 0.90 -polish -cds): extra copies get ID
                                        <AGI>_<n>, Name=<AGI>; per gene coverage, sequence_ID, valid_ORFs,
                                        extra_copy_number; per mRNA matches_ref_protein. No TE genes.
  13_annotation_helixer_v0.3.5          ab initio gene models predicted on each assembly (Helixer); these
                                        include TE ORFs
Only these are used, so every call comes from one annotation method (Lian 2024's EVM / Araport11 sets
are deliberately not mixed in).

Route, per insertion event (representative record, as everywhere in this arm):
 1. carrier. A founder that carries the record AND is one of the 78 founders genotyped straight from an
    assembly (all 78 are 1001G+ assemblies). Founder -> assembly ID is inferred by matching genotype
    columns of the cactus_78 VCF (ecotype IDs) against the 135-assembly graph VCF (assembly IDs) on Chr1;
    every match is exact and it reproduces trueloo_founders.tsv for the 73 founders listed there. Cached
    to founder_assembly_map.tsv. Up to N_CARRIERS (3) carriers per event -- the first, middle and last
    carrying founder in founder order -- each placed and annotated independently
    (insertion_asm_genes_long_<chrom>.csv), so the agreement between carriers measures how much a call
    depends on the one assembly it was read from. The per-event table (insertion_asm_genes_<chrom>.csv)
    takes the first carrier, in that order, that places it.
 2. locate. Query = FLANK bp of TAIR10 left of the record + the ALT allele + FLANK bp right of the REF;
    minimap2 -x asm20 -c against that assembly's chromosomes. Kept: a hit on the same chromosome that
    aligns the WHOLE ALT and >= MIN_FLANK bp of at least one flank contiguously with it, so it is anchored
    at the insertion's own site, not at another copy of the same repeat (preferring both flanks, then the
    longest; `flanks` records which). One flank is allowed because the carrier often has other variation
    right next to the insertion, so its other flank differs from TAIR10. The ALT's interval is projected through
    the CIGAR, and the assembly sequence there is compared with the ALT. A placement whose interval
    length differs from the ALT by more than 10% is rejected (`fail` = "length"): for short insertions in
    repeats the aligner can join the two flanks directly and leave the ALT as an unaligned gap, i.e. the
    carrier does not hold that sequence at that spot. minimap2 reports up to 5 secondary hits; when a
    second qualifying hit elsewhere (any chromosome) is anchored by as many flanks and has >= 98% of the
    best hit's matching bases, the placement is ambiguous (a segmental duplicate) and is rejected.
 3. read the annotation inside that interval, at the level of CODING SEQUENCE, not gene span (a gene
    whose intron or UTR holds the insertion spans it without being carried by it):
      carried gene  a gene with >= 50% of its CDS inside the interval; whole copy when >= 90%
      host gene     a gene whose span contains the interval but which is not carried (the insertion sits
                    in its intron / UTR in the carrier)
    Liftoff genes carry the TAIR10 identity. Per carried gene: copies of that AGI in the carrier genome
    (all Liftoff copies, genome-wide). 1 copy = the carrier's only copy lies in the insertion, i.e. the
    gene sits at a different locus in the carrier than in Col-0 (movement, or Col-0's copy is the one
    that moved); >= 2 = an additional copy (duplication). Plus Liftoff's valid_ORFs / matches_ref_protein
    for whether the copy is intact.
    Each carried TAIR10 gene is then related to the insertion's own site (`lo_relation`), from the
    gene's TAIR10 locus and its copy count in the carrier:
      allelic        the reference sequence the record replaces (REF after the anchor base) holds >= 50%
                     of the Col-0 gene's CDS: the ALT is the carrier's version of the same gene at the same
                     place (replacement records) -- not a copy and not a gain. A pure insertion (REF = the
                     anchor base) can never be allelic: Col-0's copy is still there, so a carried copy of
                     the gene it lands in is a local_dup
      local_dup      the Col-0 gene lies within LOCAL bp of the site (or overlaps it without being
                     replaced): tandem / array expansion
      dispersed_dup  further away, and the carrier has >= 2 copies: an additional, dispersed copy
      relocated      further away, and the carrier's only copy is this one: the gene sits elsewhere in
                     the carrier than in Col-0
      organellar     a chloroplast (ATCG) or mitochondrial (ATMG) gene: Liftoff's reference included the
                     organelle genomes, so these are organelle DNA integrated into the nucleus (NUPT/NUMT)
    Helixer genes carried with no CDS overlap with any Liftoff CDS are gene models absent from the
    TAIR10 annotation; reported next to the insertion's TE fraction, because Helixer also predicts TE
    ORFs. Not interpreted here.

POLARITY. "Insertion" means present in the carrier, absent from Col-0. A gene inside one may be a gain in
the carrier OR a loss in Col-0 (no outgroup in this project). The calls describe sequence content only.

Env: basic (+ minimap2 from the kmate env). Usage: python _insertion_asm_genes.py Chr4 [Chr5 ...]
Writes results/sv_adaptive/asm_genes/insertion_asm_genes_<chrom>.csv (per event) and
insertion_asm_genes_long_<chrom>.csv (per event x carrier).
"""
import gzip, os, re, subprocess, sys
from collections import defaultdict
import numpy as np, pandas as pd, scipy.sparse as sp, pysam

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import lib

SA = lib.SV_ADAPTIVE                                # the panel version's SV layer (KMATE_PANEL; arch3: results/sv_adaptive)
OUT = f"{SA}/asm_genes"
ASM_MAP_DIR = f"{lib.SV_ADAPTIVE_SHARED}/asm_genes"   # founder_assembly_map.tsv: panel-independent, one copy
PANEL = f"{lib.PROJ}/panel"
ASM = "/global/scratch/users/tbellg/pang/pang_1001gplus/20260209_Exposito-Alonso"
REF = f"{ASM}/chr_only/TAIR10.chr.iupacN.fa"
MM2 = "/global/home/users/tbellg/miniforge3/envs/kmate/bin/minimap2"
BCF = "/global/home/users/tbellg/miniforge3/envs/kmate/bin/bcftools"
FLANK, MIN_FLANK, MAX_LEN_DEV, AMBIG = 500, 200, 0.10, 0.98
CARRIED, WHOLE, LOCAL = 0.50, 0.90, 10_000
THREADS = int(os.environ.get("KMATE_THREADS", "4"))
N_CARRIERS = int(os.environ.get("N_CARRIERS", "3"))


def founder_assembly_map():
    f = f"{ASM_MAP_DIR}/founder_assembly_map.tsv"
    if os.path.exists(f):
        return pd.read_csv(f, sep="\t", dtype=str)
    d = f"{PANEL}/arch3/chr1"
    def gts(vcf, n=30000):
        s = subprocess.run(f"{BCF} query -l {vcf}", shell=True, capture_output=True, text=True).stdout.split()
        rows = subprocess.run(f"{BCF} query -f '%CHROM:%POS:%REF[\\t%GT]\\n' {vcf} | head -{n}", shell=True,
                              capture_output=True, text=True).stdout.splitlines()
        t = pd.DataFrame([r.split("\t") for r in rows]).drop_duplicates(0).set_index(0)
        t.columns = s
        return t
    a, c = gts(f"{d}/chr1_135_annotated.sorted.vcf.gz"), gts(f"{d}/cactus_78_chr1.vcf.gz")
    k = a.index.intersection(c.index); a, c = a.loc[k], c.loc[k]
    rows = []
    for s in c.columns:
        m = (a.values == c[[s]].values).mean(0); j = int(m.argmax())
        rows.append((s, a.columns[j], m[j], np.sort(m)[-2]))
    R = pd.DataFrame(rows, columns=["ecotype", "assembly", "match", "second_best"])
    assert (R.match > 0.999).all() and R.assembly.is_unique, R.sort_values("match").head()
    T = pd.read_csv(f"{PANEL}/pangenie_genotyping/data/trueloo_founders.tsv", sep="\t", dtype=str)
    x = R.merge(T, on="ecotype")
    assert (x.assembly == x.assembly_id).all()
    os.makedirs(ASM_MAP_DIR, exist_ok=True); R.to_csv(f, sep="\t", index=False)
    return R


def _union(iv):
    if not iv:
        return []
    iv = sorted(iv); out = [list(iv[0])]
    for s, e in iv[1:]:
        if s <= out[-1][1] + 1: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return out


def read_gff(path):
    """Genes with their CDS union (all isoforms). Liftoff: name = AGI, any_ref_protein from the mRNAs."""
    op = gzip.open if path.endswith(".gz") else open
    genes, parent, cds, refprot = {}, {}, defaultdict(list), defaultdict(bool)
    with op(path, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            a = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            if f[2] == "gene":
                genes[a["ID"]] = dict(chrom=f[0], start=int(f[3]), end=int(f[4]), gid=a["ID"],
                                      name=a.get("Name", a["ID"]), valid_orfs=a.get("valid_ORFs", ""),
                                      seq_id=a.get("sequence_ID", ""), extra_copy=a.get("extra_copy_number", ""))
            elif f[2] == "mRNA":
                parent[a["ID"]] = a["Parent"]
                if a.get("matches_ref_protein") == "True":
                    refprot[a["Parent"]] = True
            elif f[2] == "CDS":
                pa = a["Parent"].split(",")[0]            # Liftoff: Parent=<mRNA>,<mRNA>-Protein
                cds[parent.get(pa, pa)].append((int(f[3]), int(f[4])))
    G = pd.DataFrame(genes.values())
    assert G.gid.isin(set(cds)).mean() > 0.9, f"{path}: CDS linked to only {G.gid.isin(set(cds)).mean():.1%} of genes"
    G["cds"] = G.gid.map(lambda g: _union(cds.get(g, [])))
    G["cds_bp"] = G.cds.map(lambda iv: sum(e - s + 1 for s, e in iv))
    G["ref_protein"] = G.gid.map(lambda g: refprot.get(g, False))
    return G[G.cds_bp > 0]


def cds_inside(iv, lo, hi):
    return sum(max(0, min(e, hi) - max(s, lo) + 1) for s, e in iv)


def project(cigar, tstart, qstart, q0, q1):
    """Target interval [ts, te) of query [q0, q1) through a minimap2 CIGAR (coords of the strand the CIGAR walks)."""
    t, q = tstart, qstart; ts = te = None
    for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
        n = int(n)
        if op in "M=X":
            if ts is None and q + n > q0: ts = t + max(0, q0 - q)
            if q + n >= q1: te = t + (q1 - q); break
            t += n; q += n
        elif op == "I":
            if ts is None and q + n > q0: ts = t
            if q + n >= q1: te = t; break
            q += n
        elif op in "DN":
            t += n
    return ts, te


def place(ch, asm, g, seqs, ref):
    """Map flank+ALT+flank queries of one carrier assembly; return one placement row per event."""
    qf = f"{OUT}/_q_{ch}_{asm}.fa"; meta = {}
    with open(qf, "w") as o:
        for k in g.key:
            p, r, a = seqs[k]
            left = ref.fetch(ch, max(0, p - 1 - FLANK), p - 1).upper()
            right = ref.fetch(ch, p - 1 + len(r), p - 1 + len(r) + FLANK).upper()
            o.write(f">{k}\n{left}{a}{right}\n"); meta[k] = (len(left), len(left) + len(a), len(left) + len(a) + len(right))
    res = subprocess.run([MM2, "-x", "asm20", "-c", "-N", "5", "-t", str(THREADS),
                          f"{ASM}/chr_only/{asm}.chr.fa", qf], capture_output=True, text=True, check=True).stdout
    os.remove(qf)
    hits = defaultdict(list)
    for line in res.splitlines():
        f = line.split("\t")
        k = f[0]; qlen, qs, qe = int(f[1]), int(f[2]), int(f[3])
        a0, a1, _ = meta[k]
        lf = qs <= a0 - min(MIN_FLANK, a0); rf = qe >= a1 + min(MIN_FLANK, qlen - a1)
        if qs > a0 or qe < a1 or not (lf or rf):     # whole ALT aligned, and >= 1 flank anchored to it
            continue
        cg = next((x[5:] for x in f[12:] if x.startswith("cg:Z:")), None)
        if cg:
            hits[k].append(((lf + rf, int(f[9])), f[4], int(f[7]), qs, qe, qlen, cg, int(f[11]), f[5]))
    best, ambiguous = {}, set()
    for k, hs in hits.items():
        hs.sort(key=lambda h: h[0], reverse=True)
        b = hs[0]
        # another qualifying hit elsewhere (any chromosome) anchored as well and nearly as good -> ambiguous
        for h in hs[1:]:
            far = h[8] != b[8] or abs(h[2] - b[2]) > meta[k][1] - meta[k][0]
            if far and h[0][0] == b[0][0] and h[0][1] >= AMBIG * b[0][1]:
                ambiguous.add(k); break
        if b[8] == ch and k not in ambiguous:
            best[k] = b[:8]
    fa = pysam.FastaFile(f"{ASM}/chr_only/{asm}.chr.fa")
    rows = []
    for k in g.key:
        b = best.get(k); a0, a1, _ = meta[k]
        if b is None:
            fail = "ambiguous" if k in ambiguous else ("other chromosome" if k in hits else "no anchored hit")
            rows.append(dict(key=k, asm=asm, mapped=False, fail=fail)); continue
        _, strand, ts, qs, qe, qlen, cg, mapq = b
        score = b[0]; fl = "both" if score[0] == 2 else "one"
        if strand == "-":                  # the CIGAR walks the reverse complement of the query
            a0, a1, qs = qlen - a1, qlen - a0, qlen - qe
        s0, s1 = project(cg, ts, qs, a0, a1)
        if s0 is None or s1 is None:
            rows.append(dict(key=k, asm=asm, mapped=False, fail="projection")); continue
        aseq = fa.fetch(ch, s0, s1).upper(); alt = seqs[k][2].upper()
        if strand == "-":
            aseq = aseq[::-1].translate(str.maketrans("ACGTN", "TGCAN"))
        ratio = (s1 - s0) / len(alt)
        rows.append(dict(key=k, asm=asm, mapped=abs(ratio - 1) <= MAX_LEN_DEV, strand=strand, mapq=mapq, flanks=fl,
                         a_start=s0 + 1, a_end=s1, alt_len=len(alt), len_ratio=ratio, exact=aseq == alt,
                         fail="" if abs(ratio - 1) <= MAX_LEN_DEV else "length"))
    return rows


def tair10_genes():
    """TAIR10 gene -> (chrom, start, end, CDS union over isoforms)."""
    g = pd.read_csv(lib.TAIR10_GENES_TE, sep="\t", header=None, comment="#", usecols=[0, 2, 3, 4, 8],
                    names=["chrom", "feat", "start", "end", "attr"])
    c = g[g.feat == "CDS"].copy()
    c["gene"] = c.attr.str.extract(r"Parent=([^;,]+)")[0].str.replace(r"\.\d+$", "", regex=True)
    cds = {gid: _union(list(zip(d.start, d.end))) for gid, d in c.groupby("gene")}
    g = g[g.feat == "gene"]
    return {i: (ch, s, e, cds.get(i, [])) for i, ch, s, e in
            zip(g.attr.str.extract(r"ID=([^;]+)")[0], g.chrom, g.start, g.end)}


def relation(gene, ncp, ch, pos, ref_len, T):
    if re.match(r"AT[CM]G", gene):
        return "organellar"
    c, s, e, cds = T.get(gene, (None, 0, 0, []))
    if c == ch:
        r0, r1 = pos + 1, pos + ref_len - 1                 # reference bases the record replaces (after the anchor)
        tot = sum(b - a + 1 for a, b in cds)
        if ref_len > 1 and tot and cds_inside(cds, r0, r1) / tot >= CARRIED:
            return "allelic"                                # the replaced Col-0 sequence holds this gene's CDS
        d = max(0, s - (pos + ref_len - 1), pos - e)
        if d <= LOCAL: return "local_dup"
    return "dispersed_dup" if ncp >= 2 else "relocated"


def annotate(ch, asm, g):
    """Carried / host genes in each placed interval of one assembly."""
    LG = read_gff(f"{ASM}/12_annotation_liftoff_TAIR10_sc0.90/{asm}.TAIR10.genes.gff")
    HG = read_gff(f"{ASM}/13_annotation_helixer_v0.3.5/{asm}_helixer.gff3.gz")
    ncopy = LG.name.value_counts()                                  # copies of each AGI, genome-wide
    LGc = LG[LG.chrom == ch]; HGc = HG[HG.chrom == ch]
    lcds = sorted(iv for ivs in LGc.cds for iv in ivs)
    ls_ = np.array([s for s, _ in lcds]); le_ = np.array([e for _, e in lcds])
    def calls(G, lo, hi):
        m = G[(G.start <= hi) & (G.end >= lo)].copy()
        m["cds_in"] = [cds_inside(iv, lo, hi) / bp for iv, bp in zip(m.cds, m.cds_bp)]
        car = m[m.cds_in >= CARRIED]
        host = m[(m.cds_in < CARRIED) & (m.start <= lo) & (m.end >= hi)]
        return car, host
    rows = []
    for r in g.itertuples():
        lo, hi = r.a_start, r.a_end
        L, Lh = calls(LGc, lo, hi); H, Hh = calls(HGc, lo, hi)
        if len(H):                                                   # Helixer genes with no Liftoff CDS overlap
            nov = [not any(((ls_ <= e) & (le_ >= s)).any() for s, e in iv) for iv in H.cds]
            Hn = H[nov]
        else:
            Hn = H
        Lw = L[L.cds_in >= WHOLE]
        rel = [relation(n, int(ncopy[n]), ch, r.pos, r.ref_len, T10) for n in L.name]
        rows.append(dict(
            key=r.key, asm=asm,
            lo_genes=";".join(L.name), n_lo=len(L), n_lo_whole=len(Lw), lo_whole_genes=";".join(Lw.name),
            lo_copies_in_asm=";".join(str(int(ncopy[n])) for n in L.name), lo_relation=";".join(rel),
            n_lo_gain=sum(x in ("local_dup", "dispersed_dup", "relocated") for x in rel),
            n_lo_organellar=sum(x == "organellar" for x in rel),
            lo_valid_orfs=";".join(L.valid_orfs), lo_ref_protein=";".join(L.ref_protein.astype(str)),
            lo_seq_id=";".join(L.seq_id), lo_cds_in=";".join(f"{x:.2f}" for x in L.cds_in),
            lo_host=";".join(Lh.name),
            he_genes=";".join(H.gid), n_he=len(H), n_he_whole=int((H.cds_in >= WHOLE).sum()),
            he_novel=";".join(Hn.gid), n_he_novel=len(Hn),
            he_novel_cds_bp=int(sum(cds_inside(iv, lo, hi) for iv in Hn.cds)) if len(Hn) else 0,
            he_host=";".join(Hh.gid)))
    return rows


def main(chroms):
    os.makedirs(OUT, exist_ok=True)
    FA = founder_assembly_map(); f2a = dict(zip(FA.ecotype, FA.assembly))
    C = pd.read_csv(f"{SA}/sv_event_catalog.csv")
    C = C[(C.kind == "ins") & C.chrom.isin(chroms)].copy()
    C["rec"] = C.key.str.split("|").str[1].astype(int)
    ref = pysam.FastaFile(REF)
    global T10
    T10 = tair10_genes()
    want = set(C.key.str.replace("|", "_", regex=False)); seqs = {}
    for line in open(f"{SA}/graffite/sv_sites.vcf"):
        if line[0] == "#":
            continue
        c, p, i, r, a = line.split("\t", 5)[:5]
        if i in want:
            seqs[i.replace("_", "|", 1)] = (int(p), r, a)
    for ch in chroms:
        d = C[C.chrom == ch]
        cl = ch.lower(); mt = np.load(f"{lib.var_pa_prefix(ch)}.meta.npz", allow_pickle=True)
        fo = np.array([str(x) for x in mt["founders"]]); idx = np.flatnonzero(np.isin(fo, list(f2a)))
        Mx = (sp.load_npz(f"{lib.var_pa_prefix(ch)}.var_pa.npz").tocsr()[idx][:, d.rec.to_numpy()] > 0).toarray()
        pairs = []
        for j, k in enumerate(d.key):
            cj = np.flatnonzero(Mx[:, j])
            pick = sorted({0, len(cj) // 2, len(cj) - 1})[:N_CARRIERS] if len(cj) else []
            pairs += [(k, f2a[fo[idx[cj[i]]]], r) for r, i in enumerate(pick)]
        PR = pd.DataFrame(pairs, columns=["key", "asm", "carrier_rank"]).merge(d[["key", "pos"]], on="key")
        d = d.assign(n_asm_carriers=Mx.sum(0))
        print(f"{ch}: {len(d):,} insertion events, {PR.key.nunique():,} with an assembly carrier; "
              f"{len(PR):,} event x carrier pairs", flush=True)
        rows, ann = [], []
        for asm, g in PR.groupby("asm"):
            pr = place(ch, asm, g, seqs, ref); rows += pr
            ok = pd.DataFrame(pr); ok = ok[ok.mapped == True]
            if len(ok):
                ok = ok.merge(g[["key", "pos"]], on="key")
                ok["ref_len"] = ok.key.map(lambda k: len(seqs[k][1]))
            if len(ok):
                ann += annotate(ch, asm, ok)
            print(f"  {asm}: {len(g):,} events, {len(ok):,} placed", flush=True)
        P = pd.DataFrame(rows).merge(PR[["key", "asm", "carrier_rank"]], on=["key", "asm"]); A = pd.DataFrame(ann)
        LONG = d[["key", "chrom", "pos", "size_bp", "n_carriers", "passes", "context", "n_asm_carriers"]] \
            .merge(P, on="key").merge(A, on=["key", "asm"], how="left")
        LONG.to_csv(f"{OUT}/insertion_asm_genes_long_{ch}.csv", index=False)      # one row per event x carrier
        # per event: the first carrier (rank order) that places it, so the wide table keeps one call per event
        first = LONG[LONG.mapped == True].sort_values("carrier_rank").drop_duplicates("key")
        unp = LONG[~LONG.key.isin(first.key)].sort_values("carrier_rank").drop_duplicates("key")
        W = pd.concat([first, unp]).merge(LONG.groupby("key").agg(
            n_carriers_tried=("asm", "size"), n_carriers_placed=("mapped", lambda s: int((s == True).sum()))), on="key")
        keep = [c for c in W.columns if c not in ("chrom", "pos", "size_bp", "n_carriers", "passes", "context",
                                                   "n_asm_carriers")]
        out = d[["key", "chrom", "pos", "size_bp", "n_carriers", "passes", "context", "n_asm_carriers"]] \
            .merge(W[keep], on="key", how="left")
        out.to_csv(f"{OUT}/insertion_asm_genes_{ch}.csv", index=False)
        m = out.mapped == True; wc = out.asm.notna().sum()
        print(f"\n{ch}: placed {int(m.sum()):,} of {wc:,} with a carrier ({100 * m.sum() / max(wc, 1):.1f}%); "
              f"exact ALT match {100 * out.exact[m].mean():.1f}%; length within 5% {100 * (abs(out.len_ratio[m] - 1) <= .05).mean():.1f}%")
        print(f"  carrying a Liftoff TAIR10 gene (>= 50% of its CDS): {int((out.n_lo > 0).sum()):,}; whole CDS: "
              f"{int((out.n_lo_whole > 0).sum()):,}; a copy beyond the allelic version (n_lo_gain > 0): "
              f"{int((out.n_lo_gain > 0).sum()):,}; Helixer gene: {int((out.n_he > 0).sum()):,}; "
              f"Helixer gene with no Liftoff CDS overlap: {int((out.n_he_novel > 0).sum()):,}", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:] or ["Chr4"])
