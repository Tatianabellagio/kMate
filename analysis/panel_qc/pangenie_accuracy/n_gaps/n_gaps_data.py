#!/usr/bin/env python
"""Tables for notebooks/panel_description/pangenie_n_gaps_flc.ipynb: assembly gaps (N) in the pangenome, what they do to
the panel, FLC as the worked example, and what including the affected bubbles would cost in precision.

Two defects of the panel build are measured (2026-10-19, tested on Chr5 in scratch, see test_pipeline/README.md):
  fix 1  panel/arch3/transfer_id_annotation.py drops every PanGenie record whose REF differs from the catalogue's; for
         2,482 (Chr1) to 2,497 (Chr5) bubbles the only difference is a base shared by REF and every ALT that bcftools
         merge trimmed -> those bubbles lose all 153 short-read genotypes.
  fix 2  PanGenie skips any bubble with an allele containing N (assembly scaffold gaps); masking the N alleles lets it
         genotype them.

Precision is scored against the long-read founders' own assemblies (true leave-one-out PanGenie calls, production QC:
GQ < 20 -> missing, het -> missing), in arch3 atomic space with the catalogue / truth cache of score_loo_arch3.py.
N-aware truth: where a founder's own assembly allele in a bubble contains N (an ALT with a scaffold gap / ambiguous base,
or the REF where TAIR10 itself has N and the founder carries REF), its truth for every atomic variant of that bubble is
unknown: the decomposition would otherwise call it REF for every variant not on its gap path.

Subcommands (env kmate, compute node; run.sh runs them in order):
  inventory   N alleles / bubbles / panel records with N, Chr1-5; long-read genotype cells that are REF only because the
              founder's allele has a gap                                         -> results/n_*.csv, lr_gap_cells.csv
  flc         the FLC bubble's alleles, the panel records at FLC in production / fix 1 / fix 1+2, TE family, read check
              -> results/flc_*.csv
  loo_chr5    6 founders, Chr5, true LOO, without / with the N mask: precision, recall by region, GQ grid, naive vs
              N-aware truth                                                       -> results/loo_nmask_*.csv
  panels      Chr5 panels production / fix 1 / fix 1 + 2: records, short-read calls, filter passes -> results/chr5_panels.csv
  loo_trimmed CHROM   73 founders, genome-wide true LOO (existing calls): precision in the fix-1 bubbles vs the rest
              -> results/loo_trimmed_chr{C}.csv
"""
import os, re, sys, glob, pickle, subprocess, collections
import numpy as np, pandas as pd, scipy.sparse as sp

K_ = "/global/scratch/projects/fc_moilab/tbellg/kmate"
sys.path.insert(0, f"{K_}/analysis/panel_qc/pangenie_accuracy")
import score_loo_arch3 as S                                                   # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__)); OUT = f"{HERE}/results"
BCF = S.BCF; ARCH3 = S.ARCH3
PANG_VCF = "/global/scratch/users/tbellg/pang/pang_1001gplus/pang_all/output/pang_1001gplus_all.vcf.gz"   # PanGenie's input
PG_INDEX_LOG = f"{K_}/panel/pangenie_genotyping/logs/pg_index_58475.err"   # the production pang_135 index build
ASM2ACC = f"{K_}/data/sv_panel_to_accession_id.tsv"
LONG_READ = f"{K_}/analysis/grenenet_selection/r3_persite_gwas/results/sv_snp_ld_v2/longread_founders_78.txt"
TAIR10_GFF = "/global/home/users/tbellg/ara_key_files/TAIR10_GFF3_genes_transposons.gff"
TRUELOO = f"{K_}/panel/pangenie_genotyping/data/trueloo_genotyped"
TRUELOO_FOUNDERS = f"{K_}/panel/pangenie_genotyping/data/trueloo_founders.tsv"
# Chr5 test outputs (scratch; scripts in test_pipeline/)
SCR = "/global/scratch/users/tbellg/claude_scratch"
PANELS5 = {"production": f"{ARCH3}/chr5/var_pa_231_arch3_chr5",
           "fix 1": f"{SCR}/panel_fix_chr5/fix/var_pa_231_arch3_chr5",
           "fix 1 + 2": f"{SCR}/panel_fix2_chr5/fix2/var_pa_231_arch3_chr5"}
LOO5 = f"{SCR}/loo_nmask_chr5"                     # gt/<eco>_{unmasked,masked}.vcf.gz, founders.tsv
FLC_TE = f"{SCR}/flc_te"                           # hits.tsv (blastn vs telib), hits_<founder>.txt, kmers_*.txt
FLC = dict(chrom="Chr5", gene=(3_173_497, 3_179_448), window=(3_163_497, 3_189_448), bubble=3_163_568)
GQS = [20, 30, 50, 100, 150, 200, 500, 10000]
os.makedirs(OUT, exist_ok=True)


# ---- shared helpers --------------------------------------------------------------------------------------------------
def stream(args):
    yield from S.stream(args)


def asm_to_acc():
    t = pd.read_csv(ASM2ACC, sep="\t", dtype=str)
    return dict(zip(t.Assembly_ID, t.Accession_ID))


def n_skipped_positions(c):
    """1-based POS of the bubbles PanGenie's index build skipped because an allele contains undefined bases."""
    pat = re.compile(rf"skip variant at Chr{c}:(\d+) since alleles contain undefined nucleotides")
    return {int(m.group(1)) + 1 for m in pat.finditer(open(PG_INDEX_LOG).read())}


def trimmed_positions(c):
    """POS of the bubbles whose REF in the merged PanGenie VCF differs from the catalogue's (bcftools merge trimmed a
    suffix shared by REF and every ALT; the only REF difference there is, checked on Chr1 and Chr5)."""
    cat = {int(p): S.crc(r) for p, r in stream(["-f", "%POS\t%REF\n", f"{ARCH3}/chr{c}/chr{c}_135_annotated.sorted.vcf.gz"])}
    out = set()
    for p, r in stream(["-f", "%POS\t%REF\n", f"{ARCH3}/chr{c}/pg_153_chr{c}.vcf.gz"]):
        assert int(p) in cat, f"PanGenie record Chr{c}:{p} not in the catalogue"
        if cat[int(p)] != S.crc(r):
            out.add(int(p))
    return out


def load_cache(c):
    with open(f"{S.CACHE}/chr{c}.pkl", "rb") as fh:
        return pickle.load(fh)


def bubble_atoms(K, positions):
    """atomic-variant mask of the catalogue bubbles at the given POS (every allele's path)."""
    m = np.zeros(len(K["cls"]), bool); found = set()
    for (pos, _), alts in K["amap"].items():
        if pos in positions:
            found.add(pos)
            for v in alts.values():
                m[v] = True
    return m, found


def gap_unknown(c, K, samples):
    """{accession: atomic mask whose truth is unknown}: bubbles where that founder's assembly allele contains N, plus
    bubbles whose REF contains N (every founder). Also returns per-bubble N info for the inventory."""
    a2a = asm_to_acc(); unk = {s: np.zeros(len(K["cls"]), bool) for s in samples}; rows = []
    hdr = subprocess.run([BCF, "query", "-l", PANG_VCF], capture_output=True, text=True, check=True).stdout.split()
    for f in stream(["-r", f"Chr{c}", "-f", "%POS\t%REF\t%ALT\t[%GT\t]\n", PANG_VCF]):
        pos, ref, alt, gts = int(f[0]), f[1], f[2], f[3:-1]
        alts = alt.split(",")
        nalt = [i + 1 for i, a in enumerate(alts) if "N" in a.upper()]
        refn = "N" in ref.upper()
        if not nalt and not refn:
            continue
        rec = K["amap"].get((pos, S.crc(ref)))
        atoms = np.unique(np.concatenate(list(rec.values()))) if rec else np.zeros(0, np.int32)
        n_alleles = set(nalt) | ({0} if refn else set())      # allele indices whose sequence contains N
        carriers = [h for h, g in zip(hdr, gts) if g != "." and int(g) in n_alleles]
        for h in carriers:
            acc = a2a.get(h)
            if acc in unk:
                unk[acc][atoms] = True
        runs = [len(x) for i in nalt for x in re.findall("N+", alts[i - 1].upper())]
        rows.append(dict(chrom=c, pos=pos, ref_len=len(ref), n_alts=len(alts), n_alts_with_N=len(nalt), ref_has_N=refn,
                         max_allele_len=max(len(a) for a in alts + [ref]), n_atomic=len(atoms), in_catalogue=rec is not None,
                         n_runs=len(runs), runs_100=sum(r == 100 for r in runs), runs_1=sum(r == 1 for r in runs),
                         runs_other=sum(r not in (1, 100) for r in runs),
                         assemblies_with_N=";".join(carriers), founders_with_N=";".join(a2a[h] for h in carriers if a2a.get(h) in samples)))
    return unk, pd.DataFrame(rows)


def prod_dose(c, vcf, K):
    """per atomic variant: production-QC dose (2 carrier, 0 REF, -1 missing / het / GQ<20, -9 not genotyped), raw GQ."""
    raw, gq, unmatched = S.pg_doses(c, vcf, K["amap"], len(K["cls"]))
    het = np.where(raw == 1, -1, raw)
    return np.where((gq < S.GQ_MIN) & (het >= 0), -1, het), gq, unmatched


def panel_baseline(K, c, prefix):
    """atomic mask: the variant is a record of the panel at prefix with >= 2 carriers and call rate >= 50%."""
    cat = [f"{p}:{r}>{a}" for p, r, a in stream(["-f", "%POS\t%REF\t%ALT\n", f"{ARCH3}/chr{c}/chr{c}_135_annotated_biallelic.sorted.vcf.gz"])]
    assert len(cat) == len(K["cls"])
    m = np.load(f"{prefix}.meta.npz", allow_pickle=True)
    P = sp.load_npz(f"{prefix}.var_pa.npz").tocsc(); C = sp.load_npz(f"{prefix}.var_called.npz").tocsc()
    keys = pd.Index([f"{p}:{r}>{a}" for p, r, a in zip(m["pos"].tolist(), m["ref"].tolist(), m["alt"].tolist())])
    assert keys.is_unique
    col = keys.get_indexer(pd.Index(cat)); ok = col >= 0
    ncar = np.asarray(P.sum(0)).ravel(); ncal = np.asarray((C > 0).sum(0)).ravel()
    return ok & np.where(ok, ncar[col] >= 2, False) & np.where(ok, ncal[col] >= 0.5 * S.N_FOUNDERS, False)


def tally(t, d, gq, mask, cls, **keys):
    """TP / FP / truth carriers / no-call per size class; t = truth (-1 unknown), d = production dose."""
    rows = []
    for k, name in enumerate(S.CLS):
        m = mask & (cls == k) & (t >= 0)
        for g in GQS:
            call = (d == 2) & (gq >= g)
            rows.append(dict(**keys, size_class=name, gq_min=g, truth=int((m & (t == 1)).sum()), tp=int((m & (t == 1) & call).sum()),
                             fp=int((m & (t == 0) & call).sum()), called_ref=int((m & (t == 1) & (d == 0)).sum()),
                             no_call=int((m & (t == 1) & (d == -1)).sum()), not_genotyped=int((m & (t == 1) & (d == -9)).sum())))
    return rows


# ---- subcommands -----------------------------------------------------------------------------------------------------
def inventory():
    """N alleles per chromosome; panel records with N; long-read genotype cells that are REF only because of a gap."""
    lr = set(open(LONG_READ).read().split()); bub, rec, cells, sizes_panel = [], [], [], []
    for c in range(1, 6):
        K = load_cache(c)
        unk, B = gap_unknown(c, K, K["samples"])
        skipped = n_skipped_positions(c); trimmed = trimmed_positions(c)
        B["pangenie_skipped"] = B.pos.isin(skipped); bub.append(B)
        # size of every bubble, to compare the N bubbles with the rest
        sizes = pd.DataFrame([dict(chrom=c, pos=int(p), max_allele_len=max(len(r), *(len(a) for a in a_.split(","))),
                                   n_alts=a_.count(",") + 1) for p, r, a_ in stream(["-f", "%POS\t%REF\t%ALT\n", f"{ARCH3}/chr{c}/chr{c}_135_annotated.sorted.vcf.gz"])])
        sizes["group"] = np.where(sizes.pos.isin(skipped), "N bubble (PanGenie skipped)", np.where(sizes.pos.isin(trimmed), "fix-1 bubble", "other"))
        sizes.to_csv(f"{OUT}/bubble_sizes_chr{c}.csv.gz", index=False)
        # panel records whose REF/ALT contains N
        pre = f"{ARCH3}/chr{c}/var_pa_231_arch3_chr{c}"
        m = np.load(f"{pre}.meta.npz", allow_pickle=True); P = sp.load_npz(f"{pre}.var_pa.npz").tocsc()
        C = sp.load_npz(f"{pre}.var_called.npz").tocsc()
        ref, alt = m["ref"].tolist(), m["alt"].tolist()
        i = np.array([j for j in range(len(ref)) if "N" in ref[j].upper() or "N" in alt[j].upper()], dtype=int)
        car = np.asarray(P[:, i].sum(0)).ravel(); cal = np.asarray((C[:, i] > 0).sum(0)).ravel()
        rec.append(pd.DataFrame(dict(chrom=c, pos=m["pos"][i], ref_len=m["ref_len"][i], alt_len=m["alt_len"][i],
                                     n_carriers=car, n_called=cal, gap100=[bool(re.search("N{100}", ref[j].upper() + "|" + alt[j].upper())) for j in i])))
        # long-read cells REF-by-construction: founder's allele has a gap, panel says called & REF at a bubble variant
        cat = [f"{p}:{r}>{a}" for p, r, a in stream(["-f", "%POS\t%REF\t%ALT\n", f"{ARCH3}/chr{c}/chr{c}_135_annotated_biallelic.sorted.vcf.gz"])]
        keys = pd.Index([f"{p}:{r}>{a}" for p, r, a in zip(m["pos"].tolist(), ref, alt)])
        col = keys.get_indexer(pd.Index(cat))
        fo = m["founders"].astype(str); fidx = {f: j for j, f in enumerate(fo)}
        Cr, Pr = C.tocsr(), P.tocsr()
        for s, mask in unk.items():
            cols = col[mask & (col >= 0)]
            if not len(cols):
                continue
            j = fidx[s]; called = np.asarray(Cr[j, cols].todense()).ravel() > 0; alt1 = np.asarray(Pr[j, cols].todense()).ravel() > 0
            cells.append(dict(chrom=c, founder=s, long_read=s in lr, panel_records_in_own_gap_bubbles=len(cols),
                              called_ref=int((called & ~alt1).sum()), called_alt=int((called & alt1).sum()), missing=int((~called).sum())))
        sizes_panel.append(dict(chrom=c, panel_records=len(m["pos"])))
        print(f"Chr{c}: {len(B)} N bubbles ({B.pangenie_skipped.sum()} skipped by PanGenie of {len(skipped)} logged), "
              f"{len(i)} panel records with N", flush=True)
    pd.concat(bub).to_csv(f"{OUT}/n_bubbles.csv", index=False)
    pd.concat(rec).to_csv(f"{OUT}/n_panel_records.csv", index=False)
    pd.DataFrame(cells).to_csv(f"{OUT}/lr_gap_cells.csv", index=False)
    pd.DataFrame(sizes_panel).to_csv(f"{OUT}/panel_records_per_chrom.csv", index=False)


def flc():
    c = 5; K = load_cache(c); a2a = asm_to_acc(); lr = set(open(LONG_READ).read().split())
    # 1. the FLC bubble: one row per assembly
    hdr = subprocess.run([BCF, "query", "-l", PANG_VCF], capture_output=True, text=True, check=True).stdout.split()
    p = FLC["bubble"]
    f = next(x for x in stream(["-r", f"Chr5:{p}-{p}", "-f", "%POS\t%REF\t%ALT\t[%GT\t]\n", PANG_VCF]) if int(x[0]) == p)
    ref, alts, gts = f[1], f[2].split(","), f[3:-1]
    rows = []
    for h, g in zip(hdr, gts):
        a = None if g == "." else (ref if g == "0" else alts[int(g) - 1])
        runs = [(m_.start(), len(m_.group())) for m_ in re.finditer("N+", a.upper())] if a else []
        acc = a2a.get(h)
        rows.append(dict(assembly=h, accession=acc, grenenet_long_read=acc in lr, allele=g, allele_len=len(a) if a else np.nan,
                         n_runs=len(runs), n_run_starts=";".join(str(s) for s, _ in runs), n_run_lengths=";".join(str(l_) for _, l_ in runs)))
    pd.DataFrame(rows).to_csv(f"{OUT}/flc_bubble_alleles.csv", index=False)
    print(f"FLC bubble Chr5:{p}: REF {len(ref):,} bp, {len(alts)} ALTs, {sum(r['n_runs'] > 0 for r in rows)} assemblies with N", flush=True)
    # 2. panel records at FLC +- 10 kb, three panels
    names = pd.read_csv(f"{K_}/data/arapheno.csv", usecols=["pk", "name"], dtype=str).set_index("pk").name.to_dict()
    hits = pd.read_csv(f"{FLC_TE}/hits.tsv", sep="\t", header=None, names="q s pid len qs qe ev bit".split())
    te = hits.sort_values("bit", ascending=False).drop_duplicates("q").assign(pos=lambda d: d.q.str.split("_").str[0].astype(int),
                                                                              length=lambda d: d.q.str.split("_").str[2].astype(int))
    te["te_family"] = te.s.str.split("#").str[0].str.replace(r"_AT\dTE\d+$", "", regex=True) + " (" + te.s.str.split("#").str[1] + ")"
    out = []
    for panel, pre in PANELS5.items():
        m = np.load(f"{pre}.meta.npz", allow_pickle=True); fo = m["founders"].astype(str); short = np.array([x not in lr for x in fo])
        P = sp.load_npz(f"{pre}.var_pa.npz").tocsc(); C = sp.load_npz(f"{pre}.var_called.npz").tocsc()
        pos = m["pos"]; w = np.flatnonzero((pos >= FLC["window"][0]) & (pos <= FLC["window"][1]))
        for i in w:
            col_c = C[:, i].toarray().ravel() > 0; col_p = P[:, i].toarray().ravel() > 0
            out.append(dict(panel=panel, pos=int(pos[i]), ref_len=int(m["ref_len"][i]), alt_len=int(m["alt_len"][i]),
                            in_gene=FLC["gene"][0] <= pos[i] <= FLC["gene"][1],
                            short_called=int((col_c & short).sum()), long_called=int((col_c & ~short).sum()),
                            short_carriers=";".join(f"{x} {names.get(x, '')}" for x in fo[col_p & short]),
                            long_carriers=";".join(f"{x} {names.get(x, '')}" for x in fo[col_p & ~short])))
    R = pd.DataFrame(out); R["length"] = R[["ref_len", "alt_len"]].max(axis=1)
    te = te.drop_duplicates(["pos", "length"])         # two records can share position and length (two INS alleles)
    R = R.merge(te[["pos", "length", "te_family"]], on=["pos", "length"], how="left", validate="many_to_one")
    R.to_csv(f"{OUT}/flc_records.csv", index=False)
    # 3. FLC exons
    ex = [l.split("\t") for l in open(TAIR10_GFF) if "Parent=AT5G10140.1" in l and "\texon\t" in l]
    pd.DataFrame([dict(start=int(x[3]), end=int(x[4])) for x in ex]).sort_values("start").to_csv(f"{OUT}/flc_exons.csv", index=False)
    # 4. read check at the two MuDR-N8 insertions: reads with junction (TE / FLC) vs empty-site k-mers
    sets = {f"{q}_{n}": set(open(f"{FLC_TE}/kmers_{q}_{n}.txt").read().split()) for q in (3175907, 3178857) for n in ("junction", "empty")}
    assert not (sets["3175907_junction"] & sets["3175907_empty"]) and not (sets["3178857_junction"] & sets["3178857_empty"])
    # each founder's call at the two insertions in the fix 1 + 2 panel (carrier / non-carrier / uncalled)
    m = np.load(f"{PANELS5['fix 1 + 2']}.meta.npz", allow_pickle=True); fo = list(m["founders"].astype(str))
    P = sp.load_npz(f"{PANELS5['fix 1 + 2']}.var_pa.npz").tocsc(); C = sp.load_npz(f"{PANELS5['fix 1 + 2']}.var_called.npz").tocsc()
    col = {q: [j for j in np.flatnonzero(m["pos"] == q) if m["alt_len"][j] - m["ref_len"][j] > 1000] for q in (3175907, 3178857)}
    assert all(len(v) == 1 for v in col.values()), col
    def call(q, s):
        j, i = col[q][0], fo.index(s)
        return "uncalled" if C[i, j] == 0 else "carrier" if P[i, j] > 0 else "non-carrier"
    rc_ = []
    for s in [l.split("\t")[0] for l in open(f"{FLC_TE}/founders_check.tsv").read().splitlines()]:
        reads = open(f"{FLC_TE}/hits_{s}.txt").read().split()
        cnt = {k: sum(any(r[j:j + 31] in v for j in range(len(r) - 30)) for r in reads) for k, v in sets.items()}
        rc_.append(dict(founder=s, name=names.get(s, ""), long_read=s in lr, call_3175907=call(3175907, s), call_3178857=call(3178857, s),
                        **{f"reads_{k}": v for k, v in cnt.items()}))
    pd.DataFrame(rc_).to_csv(f"{OUT}/flc_read_check.csv", index=False)


def loo_chr5():
    """6 founders, Chr5, true LOO without (arm unmasked) and with (masked) the N mask; Chr5-only PanGenie index."""
    c = 5; K = load_cache(c)
    ecos = [l.split("\t")[0] for l in open(f"{LOO5}/founders.tsv").read().splitlines()]
    unk, _ = gap_unknown(c, K, ecos)
    nbub, found = bubble_atoms(K, n_skipped_positions(c)); trim, _ = bubble_atoms(K, trimmed_positions(c))
    print(f"N bubbles: {len(n_skipped_positions(c))} logged, {len(found)} in catalogue, {nbub.sum():,} atomic; fix-1: {trim.sum():,} atomic", flush=True)
    base = panel_baseline(K, c, PANELS5["fix 1 + 2"])
    regions = {"N bubbles": nbub, "fix-1 bubbles": trim & ~nbub, "rest": ~nbub & ~trim}
    rows = []
    for e in ecos:
        t = K["truth"][:, K["samples"].index(e)]
        for arm in ("unmasked", "masked"):
            d, gq, _ = prod_dose(c, f"{LOO5}/gt/{e}_{arm}.vcf.gz", K)
            for truth_mode, tt in (("naive", t), ("N-aware", np.where(unk[e], -1, t))):
                for fname, F in (("none", np.ones(len(t), bool)), ("baseline", base)):
                    for rname, R in regions.items():
                        rows += tally(tt, d, gq, F & R, K["cls"], ecotype=e, arm=arm, truth_mode=truth_mode, filter=fname, region=rname)
        print(f"  {e} done; own-gap unknown atomic variants: {unk[e].sum():,}", flush=True)
    pd.DataFrame(rows).to_csv(f"{OUT}/loo_nmask_chr5.csv", index=False)


def panels():
    """Chr5 panels (production / fix 1 / fix 1 + 2): per class records, records with no short-read call, short-read call
    rate, records passing the analysis filter at call rate 50% / 90% / 100% (and >= 2 carriers)."""
    lr = set(open(LONG_READ).read().split()); rows = []
    for name, pre in PANELS5.items():
        m = np.load(f"{pre}.meta.npz", allow_pickle=True); fo = m["founders"].astype(str); short = np.array([x not in lr for x in fo])
        P = sp.load_npz(f"{pre}.var_pa.npz").tocsr(); C = sp.load_npz(f"{pre}.var_called.npz").tocsr()
        n_call = np.asarray((C > 0).sum(0)).ravel(); n_alt = np.asarray(((P > 0).multiply(C > 0)).sum(0)).ravel()
        n_short = np.asarray((C[short] > 0).sum(0)).ravel(); mac2 = np.minimum(n_alt, n_call - n_alt) >= 2
        L = np.maximum(m["ref_len"], m["alt_len"])
        cls = np.where((m["ref_len"] == 1) & (m["alt_len"] == 1), "SNP", np.where(L >= 50, "SV", "short"))
        for c_ in ("SNP", "short", "SV"):
            k = cls == c_
            rows.append(dict(panel=name, cls=c_, records=int(k.sum()), no_short_call=int((k & (n_short == 0)).sum()),
                             short_call_rate=n_short[k].sum() / (short.sum() * k.sum()),
                             **{f"pass_cr{x}": int((k & mac2 & (n_call >= x / 100 * len(fo))).sum()) for x in (50, 90, 100)}))
    pd.DataFrame(rows).to_csv(f"{OUT}/chr5_panels.csv", index=False)


_G = {}


def _trimmed_one(e):
    c, K, unk, regions, filters = (_G[k] for k in ("c", "K", "unk", "regions", "filters"))
    t = np.where(unk[e], -1, K["truth"][:, K["samples"].index(e)])
    d, gq, _ = prod_dose(c, f"{TRUELOO}/{e}_genotyping.vcf.gz", K)
    return [r for fname, F in filters.items() for rname, R in regions.items()
            for r in tally(t, d, gq, F & R, K["cls"], chrom=c, ecotype=e, truth_mode="N-aware", filter=fname, region=rname)]


def loo_trimmed(c):
    """73 founders, existing genome-wide true-LOO calls, Chr c: fix-1 bubbles vs the rest (N bubbles excluded: never
    genotyped there). Chr5 also with the baseline filter of the fix-1 panel."""
    from multiprocessing import Pool
    K = load_cache(c)
    ecos = pd.read_csv(TRUELOO_FOUNDERS, sep="\t", dtype=str).ecotype.tolist()
    unk, _ = gap_unknown(c, K, ecos)
    nbub, _ = bubble_atoms(K, n_skipped_positions(c)); trim, _ = bubble_atoms(K, trimmed_positions(c))
    filters = {"none": np.ones(len(K["cls"]), bool)}
    if c == 5:
        filters["baseline"] = panel_baseline(K, c, PANELS5["fix 1"])
    _G.update(c=c, K=K, unk=unk, regions={"fix-1 bubbles": trim & ~nbub, "rest": ~trim & ~nbub}, filters=filters)
    with Pool(8) as pool:                                       # fork: workers share the cache read above
        rows = [r for rs in pool.map(_trimmed_one, ecos) for r in rs]
    pd.DataFrame(rows).to_csv(f"{OUT}/loo_trimmed_chr{c}.csv", index=False)
    print(f"Chr{c} done: {len(ecos)} founders", flush=True)


if __name__ == "__main__":
    cmd = sys.argv[1]
    {"inventory": inventory, "flc": flc, "loo_chr5": loo_chr5, "panels": panels}.get(cmd, lambda: loo_trimmed(int(sys.argv[2])))()
