#!/usr/bin/env python
"""Benchmark of A. thaliana TE libraries -- inputs. Which library classifies our SV sequences best?

Every library is run with the classification's protocol (RepeatMasker -s, low-complexity masking on, GraffiTE
container; `_submit_bench_te_libs.sh`) on the same queries, and scored by `_bench_te_libs_eval.py`.

Libraries (telib/bench/<name>.lib, RepeatMasker `>name#Class/Superfamily` headers):
  tair10_longest   the longest annotated Col-0 copy of each of the 320 TAIR10 TE families (our TAIR10 library)
  repbase          RepBase 31.09 athrep.ref, 1,136 A. thaliana consensus sequences
  combined         tair10_longest + repbase (the library the classification uses)
  kang_full        Kang et al. 2023 panEDTA library, 780 sequences (32 assemblies, seeded with RepBase)
  kang_denovo      its 276 EDTA de novo families only
  splitreader      the 269 family sequences of Baduel et al. 2021 / SPLITREADER (TE_all_Athaliana.fasta,
                   FAMILY@FAMILY entries; the 300-bp copy ends are not a library and are left out)
  tair10_copies    all 31,189 annotated TAIR10 TE copies (the per-copy FASTA), as a copy-level library
  repbase_app      RepBase athrep.ref + the A. thaliana APPENDIX (appendix/athapp.ref: 202 entries, 110 identical
                   to main entries -> dropped, 60 alternative versions of main entries -> kept as <name>_app, 32 names
                   found only there, e.g. ATHILA, SADHU, ATSINE1/3/4, TAT1_ATH, Cassandra)
  combined_app     tair10_longest + repbase_app

Queries (results/sv_adaptive/te_lib_bench/queries/):
  Chr1..Chr5.fa    the 18,418 passing SV events (representative record; ALT of an insertion, REF of a deletion) --
                   the same sequences as kang_lib_test/<chrom>/query.fa
  cds.fa           NEGATIVE CONTROL: spliced CDS (first isoform) of 3,000 random Col-0 protein-coding genes whose
                   span overlaps no annotated TAIR10 TE. A library that masks these as TE is over-calling.

Env: basic. Writes the libraries and queries; prints sequence counts.
"""
import os, re, shutil, sys
import numpy as np, pandas as pd, pysam

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import lib

T = "/global/scratch/projects/fc_moilab/tbellg/kmate/telib"
B = f"{T}/bench"
Q = f"{HERE}/results/sv_adaptive/te_lib_bench/queries"
REF = "/global/scratch/users/tbellg/pang/pang_1001gplus/20260209_Exposito-Alonso/chr_only/TAIR10.chr.iupacN.fa"


def copy_lib(src, dst, fix=None):
    n = 0
    with open(src) as fh, open(dst, "w") as o:
        for line in fh:
            if line[0] == ">":
                n += 1
                if fix: line = fix(line)
            o.write(line)
    return n


def main():
    os.makedirs(B, exist_ok=True); os.makedirs(Q, exist_ok=True)
    n = {}
    n["tair10_longest"] = copy_lib("/global/scratch/projects/fc_moilab/tbellg/kmate/tmp_annot/rmlib/tair10_te_fam.lib", f"{B}/tair10_longest.lib")
    n["repbase"] = copy_lib(f"{T}/repbase_athrep.rm.lib", f"{B}/repbase.lib")
    n["combined"] = copy_lib(f"{T}/combined_tair10_repbase.rm.lib", f"{B}/combined.lib")
    n["kang_full"] = copy_lib(f"{T}/kang2023/panEDTA.TElib.fasta", f"{B}/kang_full.lib")
    n["kang_denovo"] = copy_lib(f"{T}/kang2023/kang_denovo.lib", f"{B}/kang_denovo.lib")
    n["splitreader"] = copy_lib(f"{T}/baduel2021/splitreader_families.lib", f"{B}/splitreader.lib")
    n["tair10_copies"] = copy_lib("/global/scratch/projects/fc_moilab/tbellg/kmate/tmp_annot/tair10_te.fa", f"{B}/tair10_copies.lib",
                                  fix=lambda l: re.sub(r"\([+-]\)\s*$", "", l.rstrip()) + "\n")
    # RepBase main + appendix, RepBase class field -> RepeatMasker class (the mapping of repbase_athrep.rm.lib)
    CM = {"Copia": "LTR/Copia", "Gypsy": "LTR/Gypsy", "DNA transposon": "DNA", "EnSpm/CACTA": "DNA/CMC-EnSpm",
          "Harbinger": "DNA/PIF-Harbinger", "Helitron": "RC/Helitron", "L1": "LINE/L1", "LTR Retrotransposon": "LTR",
          "Mariner/Tc1": "DNA/TcMar", "MuDR": "DNA/MULE-MuDR", "Non-LTR Retrotransposon": "LINE", "SAT": "Satellite",
          "SINE": "SINE", "SINE2/tRNA": "SINE/tRNA", "Satellite": "Satellite", "hAT": "DNA/hAT", "tRNA": "SINE/tRNA"}
    def rb(p):
        D = {}; cur = None
        for line in open(p):
            if line[0] == ">":
                f = line[1:].rstrip("\n").split("\t"); cur = f[0]; D[cur] = [f[1] if len(f) > 1 else "", []]
            else:
                D[cur][1].append(line.strip())
        return {k: (c, "".join(v)) for k, (c, v) in D.items()}
    RB = f"{T}/repbase/RepBase31.09.fasta"
    main_, app = rb(f"{RB}/athrep.ref"), rb(f"{RB}/appendix/athapp.ref")
    seen = {v[1].upper() for v in main_.values()}; extra = []
    for k, (c, sq) in app.items():
        if sq.upper() in seen: continue
        seen.add(sq.upper()); extra.append((k + "_app" if k in main_ else k, CM.get(c, "Unknown"), sq))
    xt = "".join(f">{k}#{c}\n{sq}\n" for k, c, sq in extra)
    for name, base in (("repbase_app", f"{B}/repbase.lib"), ("combined_app", f"{B}/combined.lib")):
        with open(f"{B}/{name}.lib", "w") as o:
            o.write(open(base).read() + xt)
        n[name] = sum(1 for l in open(f"{B}/{name}.lib") if l[0] == ">")
    print(f"  RepBase appendix: {len(app)} entries, {len(extra)} kept (not identical to a main entry)")
    for k, v in n.items():
        print(f"  library {k:15s} {v:6,d} sequences")
    # SV queries: the passing-event sequences already prepared for the Kang test
    for c in lib.CHROMS:
        shutil.copy(f"{HERE}/results/sv_adaptive/kang_lib_test/{c}/query.fa", f"{Q}/{c}.fa")
    # negative control: CDS of protein-coding genes away from any annotated TE
    g = pd.read_csv(lib.TAIR10_GENES_TE, sep="\t", header=None, comment="#", usecols=[0, 2, 3, 4, 6, 8],
                    names=["chrom", "feat", "start", "end", "strand", "attr"])
    g = g[g.chrom.isin(lib.CHROMS)]
    te = g[g.feat.isin(["transposable_element", "transposon_fragment", "transposable_element_gene"])]
    genes = g[g.feat == "gene"].assign(gid=lambda d: d.attr.str.extract(r"ID=([^;]+)")[0])
    cds = g[g.feat == "CDS"].assign(tx=lambda d: d.attr.str.extract(r"Parent=([^;,]+)")[0])
    cds = cds[cds.tx.str.endswith(".1")]; cds["gid"] = cds.tx.str.replace(r"\.1$", "", regex=True)
    ok = []
    for ch, d in genes[genes.gid.isin(set(cds.gid))].groupby("chrom"):
        t = te[te.chrom == ch].sort_values("start"); ts = t.start.to_numpy(); tend = np.maximum.accumulate(t.end.to_numpy())
        for r in d.itertuples():
            j = np.searchsorted(ts, r.end, side="right")
            if not (j > 0 and tend[j - 1] >= r.start):
                ok.append(r.gid)
    pick = set(np.random.default_rng(1).choice(sorted(ok), 3000, replace=False))
    fa = pysam.FastaFile(REF); comp = str.maketrans("ACGTN", "TGCAN")
    with open(f"{Q}/cds.fa", "w") as o:
        for gid, d in cds[cds.gid.isin(pick)].groupby("gid"):
            d = d.sort_values("start")
            s = "".join(fa.fetch(r.chrom, r.start - 1, r.end) for r in d.itertuples()).upper()
            if d.strand.iloc[0] == "-":
                s = s[::-1].translate(comp)
            o.write(f">{gid}\n{s}\n")
    print(f"  queries: 5 chromosome files of passing SV events; cds.fa with {len(pick):,} TE-free protein-coding genes "
          f"(of {len(ok):,} eligible)")


if __name__ == "__main__":
    main()
