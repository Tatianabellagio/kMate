#!/usr/bin/env python
"""Are the long-read carrier calls next to an assembly gap real? Read-level check with each founder's own short reads.

Context (panel/arch3v2/README.md): a long-read founder whose assembly crosses a scaffold gap has a "gap atom": an atomic
variant whose ALT contains N (REF without N). Next to a gap a contig can end before the gap, so reference bases absent
from the assembly decompose as a deletion (or another edit) the plant may not carry. Variant B of the gap mask
(panel/arch3v2/mask_gap_alleles.py --adjacent-bp) would set such carrier calls to missing; this measures whether they
are real. Version 3.1 (versions 1-3 audited and rewritten: TAIR10-flank k-mers, deleted-segment k-mers found elsewhere in
the genome, IUPAC bases, atoms where TAIR10 itself has N counted as assembly gaps, gap atoms partly outside the window,
TAIR10 under a gap span counted as a local copy, one-sided verdicts without flank depth).

Sites, Chr1-5, from the arch3 long-read side (panel/arch3/chrN/cactus_78_chrN_annotated.vcf + biallelic catalogue):
  candidate          a founder's carrier atom within 50 bp of one of its own assembly-gap atoms; flags same_allele (on
                     the N allele itself = variant B's scope), dist (bp, 1 = touching)
  candidate (REF-N)  the same, next to an atom where TAIR10 has N and the founder has sequence (not an assembly gap;
                     reported for comparison only)
  carrier control    the same founder's carrier atoms of the same type and size bin >= 5 kb from all its gap atoms (3
                     per candidate)                                                         -> real calls
  REF control        the candidate atom in up to 3 founders whose allele at its bubble is REF  -> calls absent
Two hypotheses per site, each the founder's own sequence over a window (+-120 bp around the atom, widened to contain
every founder atom it overlaps): TAIR10 with every atom the founder carries there applied (a gap atom puts its N in),
"with" and "without" the tested atom. A site is a conflict (untestable) if another of the founder's atoms overlaps the
tested atom. Test k-mers: 31-mers of pure ACGT that span an edge of the tested atom's edit in one hypothesis and whose
canonical form is absent from the other hypothesis; and that occur in TAIR10 (Chr1-5 + chloroplast + mitochondrion,
jellyfish, canonical) no more often than in the TAIR10 window itself, not counting TAIR10 under the founder's own gap
atoms (sequence its assembly does not resolve). Flank k-mers: k-mers shared by both hypotheses
within 100 bp of the edit, single-copy in TAIR10: their reads measure local depth.
Reads: the founder's preprocessed short reads (panel/pangenie_genotyping/data/loo_preprocessed/), both strands
(count_reads.sh). Verdicts (tally): both sides testable -> carrier if >= 90% of the >= 3 informative reads support
"with", non-carrier if <= 10%, mixed otherwise, low coverage under 3; one side testable -> one-sided verdicts against the
flank depth; no k-mers -> not testable.

Subcommands (env kmate): sites -> results/sites.csv + kmers/<founder>.txt ; tally -> results/site_reads.csv + summaries
"""
import os, re, sys, bisect, pickle, hashlib, subprocess
from collections import defaultdict
import numpy as np, pandas as pd, pysam

K = "/global/scratch/projects/fc_moilab/tbellg/kmate"
HERE = os.path.dirname(os.path.abspath(__file__)); RES = f"{HERE}/results"; KM = f"{HERE}/kmers"; HITS = f"{HERE}/hits"
E = "/global/home/users/tbellg/miniforge3/envs/kmate/bin"
REF_FA = "/global/scratch/users/tbellg/pang/pang_1001gplus/20260209_Exposito-Alonso/chr_only/TAIR10.chr.fa"
JF = f"{HERE}/data/tair10_31mers.jf"                   # TAIR10 Chr1-5 + Mt + Pt, 31-mers, canonical
READS = f"{K}/panel/pangenie_genotyping/data/loo_preprocessed"
KLEN, WIN, NEAR, FAR, FLANK_BP = 31, 120, 50, 5000, 100
TR = str.maketrans("ACGT", "TGCA"); ACGT = set("ACGT")


def rc(s):
    return s.translate(TR)[::-1]


def canon(s):
    return min(s, rc(s))


def vtype(r, a):
    if len(r) == len(a) == 1:
        return "SNP"
    d = len(a) - len(r)
    return "DEL" if d < 0 else "INS" if d > 0 else "MNP"


def size_bin(r, a):
    d = abs(len(a) - len(r))
    return 0 if d == 0 else 1 if d < 50 else 2


class Founder:
    """One founder's carried atoms on one chromosome, sorted, with fast window lookups."""

    def __init__(self, atoms):
        self.a = sorted(atoms)                                           # (pos, ref, alt, id, bubble, on_N_allele)
        self.starts = [x[0] for x in self.a]
        self.maxlen = max((len(x[1]) for x in self.a), default=1)

    def overlapping(self, lo, hi):
        i = bisect.bisect_left(self.starts, lo - self.maxlen); j = bisect.bisect_right(self.starts, hi)
        return [x for x in self.a[i:j] if x[0] + len(x[1]) - 1 >= lo]


def load_chrom(c, samples):
    A = f"{K}/panel/arch3/chr{c}"
    atom = {}
    out = subprocess.run([f"{E}/bcftools", "query", "-f", "%INFO/ID\t%POS\t%REF\t%ALT\n", f"{A}/chr{c}_135_annotated_biallelic.sorted.vcf.gz"],
                         capture_output=True, text=True, check=True).stdout
    for l in out.splitlines():
        i, p, r, a = l.split("\t"); atom[i] = (int(p), r.upper(), a.upper())
    carried = defaultdict(list); ref_at = defaultdict(set); n_lr = defaultdict(int)
    with open(f"{A}/cactus_78_chr{c}_annotated.vcf") as f:
        for line in f:
            if line[0] == "#":
                continue
            p = line.rstrip("\n").split("\t")
            bp = int(p[1]); alts = p[4].split(","); ids = next(x[3:] for x in p[7].split(";") if x.startswith("ID=")).split(",")
            for j, g in enumerate(p[9:]):
                if g == ".":
                    continue
                g = int(g)
                if g == 0:
                    ref_at[bp].add(samples[j]); continue
                nal = "N" in alts[g - 1].upper()
                for v in ids[g - 1].split(":"):
                    q, r, a = atom[v]
                    carried[samples[j]].append((q, r, a, v, bp, nal)); n_lr[v] += 1
    return {f: Founder(x) for f, x in carried.items()}, ref_at, n_lr


def is_asm_gap(r, a):
    return "N" in a and "N" not in r


def is_ref_n(r, a):
    return "N" in r


def window(F, pos, ref):
    """(lo, hi) = +-WIN around the atom, widened until it contains every atom of F it overlaps."""
    lo, hi = pos - WIN, pos + len(ref) - 1 + WIN
    for _ in range(5):
        ov = F.overlapping(lo, hi) if F else []
        nlo = min([lo] + [x[0] for x in ov]); nhi = max([hi] + [x[0] + len(x[1]) - 1 for x in ov])
        if (nlo, nhi) == (lo, hi):
            break
        lo, hi = nlo, nhi
    if F:
        assert all(lo <= x[0] and x[0] + len(x[1]) - 1 <= hi for x in F.overlapping(lo, hi)), "window did not converge"
    return max(1, lo), hi


def hap(ref_win, lo, atoms, test, with_test):
    """Founder sequence over the window: TAIR10 with `atoms` applied; the tested atom applied only if with_test.
    Returns (seq, edit start, edit end) in seq coordinates, or None if another atom overlaps the tested one."""
    tq, tr, ta, tv = test[:4]; te = tq + len(tr) - 1
    out, cur, s_edit, e_edit = [], lo, None, None
    for x in sorted(atoms):
        q, r, a, v = x[:4]; e = q + len(r) - 1
        if v != tv and q <= te and e >= tq:
            return None                                                 # overlaps the tested atom: untestable
        if q < cur:
            continue                                                    # overlaps an earlier atom (does not occur in the panel)
        if v == tv and not with_test:
            s_edit = sum(map(len, out)) + (q - cur); e_edit = s_edit + len(r)
            continue
        out.append(ref_win[cur - lo:q - lo])
        if v == tv:
            s_edit = sum(map(len, out)); e_edit = s_edit + len(a)
        out.append(a); cur = q + len(r)
    out.append(ref_win[cur - lo:])
    return "".join(out), s_edit, e_edit


def kmers_of(s):
    return [s[i:i + KLEN] for i in range(len(s) - KLEN + 1)]


def edge_kmers(s, a, b):
    """31-mers of s spanning the edit edge a or b (k-mer at i spans x if i < x < i + 31)."""
    return {s[i:i + KLEN] for i in range(max(0, a - KLEN + 1), max(0, min(len(s) - KLEN, b - 1)) + 1)
            if (i < a < i + KLEN) or (i < b < i + KLEN)}


def site_kmers(fa, chrom, F, test):
    """(with, without, flank) k-mer sets before the TAIR10 filter, TAIR10 window canonical counts, conflict flag."""
    lo, hi = window(F, test[0], test[1])
    ref_win = fa.fetch(chrom, lo - 1, hi).upper()
    atoms = [x for x in (F.overlapping(lo, hi) if F else []) if x[0] >= lo and x[0] + len(x[1]) - 1 <= hi]
    if not any(x[3] == test[3] for x in atoms):
        atoms = atoms + [test]                                          # REF control: the tested atom added to its haplotype
    W = hap(ref_win, lo, atoms, test, True); O = hap(ref_win, lo, atoms, test, False)
    if W is None or O is None:
        return set(), set(), set(), {}, True, lo, hi
    (hw, sw, ew), (ho, so, eo) = W, O
    cw = {canon(k) for k in kmers_of(hw) if set(k) <= ACGT}; co = {canon(k) for k in kmers_of(ho) if set(k) <= ACGT}
    kw = {k for k in edge_kmers(hw, sw, ew) if len(k) == KLEN and set(k) <= ACGT and canon(k) not in co}
    ko = {k for k in edge_kmers(ho, so, eo) if len(k) == KLEN and set(k) <= ACGT and canon(k) not in cw}
    fl = {ho[i:i + KLEN] for i in range(max(0, so - FLANK_BP), min(len(ho) - KLEN, eo + FLANK_BP) + 1)}
    fl = {k for k in fl if len(k) == KLEN and set(k) <= ACGT and canon(k) in cw}
    masked = list(ref_win)                         # TAIR10 under the founder's own assembly gaps: not a legitimate local copy
    for x in atoms:
        if x[3] != test[3] and is_asm_gap(x[1], x[2]):
            masked[x[0] - lo:x[0] - lo + len(x[1])] = "N" * len(x[1])
    tw = defaultdict(int)
    for k in kmers_of("".join(masked)):
        if set(k) <= ACGT:
            tw[canon(k)] += 1
    return kw, ko, fl, tw, False, lo, hi


def jf_query(fa_path):
    """jellyfish query to a file, with a timeout and retries (a query once hung on a node for hours)."""
    out = f"{fa_path}.counts"
    for attempt in range(3):
        try:
            with open(out, "w") as fh:
                subprocess.run([f"{E}/jellyfish", "query", "-s", fa_path, JF], stdout=fh, check=True, timeout=600)
            return open(out).read()
        except subprocess.TimeoutExpired:
            print(f"jellyfish query timed out (attempt {attempt + 1})", flush=True)
    raise RuntimeError("jellyfish query failed 3 times")


def sites():
    os.makedirs(RES, exist_ok=True)
    # checkpoint of the per-site k-mer sets (the slow part), keyed on this script's own source
    key = hashlib.md5(open(__file__, "rb").read()).hexdigest()[:12]; ck = f"{RES}/_rows_{key}.pkl"
    if os.path.exists(ck):
        rows = pickle.load(open(ck, "rb")); print(f"loaded {len(rows):,} sites from {ck}", flush=True)
    else:
        rows = sites_kmers()
        pickle.dump(rows, open(ck + ".tmp", "wb")); os.replace(ck + ".tmp", ck)
    sites_finish(rows)


def sites_kmers():
    rng = np.random.default_rng(0); fa = pysam.FastaFile(REF_FA); rows = []
    with open(f"{K}/panel/arch3/chr1/cactus_78_chr1_annotated.vcf") as f:
        samples = next(l for l in f if l.startswith("#CHROM")).rstrip("\n").split("\t")[9:]
    for c in range(1, 6):
        with open(f"{K}/panel/arch3/chr{c}/cactus_78_chr{c}_annotated.vcf") as f:
            assert next(l for l in f if l.startswith("#CHROM")).rstrip("\n").split("\t")[9:] == samples
        Fs, ref_at, n_lr = load_chrom(c, samples)
        crow = []
        for f_, F in Fs.items():
            nrun = lambda s_: max(len(m) for m in re.findall("N+", s_))
            gaps = [(x[0], x[0] + len(x[1]) - 1, x[4], "assembly gap", nrun(x[2])) for x in F.a if is_asm_gap(x[1], x[2])] + \
                   [(x[0], x[0] + len(x[1]) - 1, x[4], "REF-N", nrun(x[1])) for x in F.a if is_ref_n(x[1], x[2])]
            if not gaps:
                continue
            asm = sorted((g[0], g[1]) for g in gaps if g[3] == "assembly gap")
            asm_starts = [g[0] for g in asm]; asm_maxlen = max((g[1] - g[0] + 1 for g in asm), default=1)
            def far_from_asm(q, e):
                i = bisect.bisect_left(asm_starts, q - FAR - asm_maxlen); j = bisect.bisect_right(asm_starts, e + FAR)
                return all(e < gs - FAR or q > ge + FAR for gs, ge in asm[i:j])
            pools = defaultdict(list)
            for x in F.a:
                if "N" not in x[1] + x[2] and far_from_asm(x[0], x[0] + len(x[1]) - 1):
                    pools[(vtype(x[1], x[2]), size_bin(x[1], x[2]))].append(x)
            for kind in ("assembly gap", "REF-N"):
                gl = [g for g in gaps if g[3] == kind]
                if not gl:
                    continue
                gs_ = sorted(gl); st = [g[0] for g in gs_]; ml = max(g[1] - g[0] + 1 for g in gs_)
                for x in F.a:
                    q, r, a, v, bp, nal = x
                    if "N" in r + a:
                        continue
                    e = q + len(r) - 1
                    i = bisect.bisect_left(st, q - NEAR - ml); j = bisect.bisect_right(st, e + NEAR)
                    near = [(max(0, g[0] - e, q - g[1]), g) for g in gs_[i:j]]
                    near = [t for t in near if t[0] <= NEAR]
                    if not near:
                        continue
                    d = min(t[0] for t in near); g_near = min(near)[1]
                    same = any(t[1][2] == bp and nal for t in near if kind == "assembly gap")
                    crow.append(dict(chrom=c, founder=f_, atom=v, pos=q, ref=r, alt=a, bubble=bp, dist=d, same_allele=same,
                                     gap_kind=kind, gap_nrun=g_near[4], lr_carriers_other=n_lr[v] - 1, x=x,
                                     pool=pools[(vtype(r, a), size_bin(r, a))]))
        for i, cd in enumerate(crow):
            cid = f"{c}:{i}"; x = cd.pop("x"); pool = cd.pop("pool")
            grp = "candidate" if cd["gap_kind"] == "assembly gap" else "candidate (REF-N)"
            rows.append(dict(cd, group=grp, cand_id=cid, _test=x))
            if grp != "candidate":
                continue
            for k in (rng.choice(len(pool), min(3, len(pool)), replace=False) if pool else []):
                y = pool[k]
                rows.append(dict(chrom=c, founder=cd["founder"], atom=y[3], pos=y[0], ref=y[1], alt=y[2], bubble=y[4], dist=np.nan,
                                 same_allele=np.nan, gap_kind="", gap_nrun=np.nan, lr_carriers_other=n_lr[y[3]] - 1, group="carrier control",
                                 cand_id=cid, _test=y))
            others = sorted(ref_at.get(cd["bubble"], set()) - {cd["founder"]})
            for s in (rng.choice(others, min(3, len(others)), replace=False) if others else []):
                rows.append(dict(cd, founder=str(s), group="REF control", cand_id=cid, _test=x))
        for r in rows:
            if r["chrom"] != c or "_kw" in r:
                continue
            kw, ko, fl, tw, conflict, lo, hi = site_kmers(fa, f"Chr{c}", Fs.get(r["founder"]), r["_test"])
            r.update(_kw=kw, _ko=ko, _fl=fl, _tw=tw, conflict=conflict, window_lo=lo, window_hi=hi)
        print(f"Chr{c}: {sum(r['chrom'] == c and r['group'] == 'candidate' for r in rows)} candidates, "
              f"{sum(r['chrom'] == c for r in rows)} sites", flush=True)
    return rows


def sites_finish(rows):
    os.makedirs(KM, exist_ok=True)
    allk = sorted({canon(k) for r in rows for k in r["_kw"] | r["_ko"] | r["_fl"]})
    with open(f"{RES}/_query.fa", "w") as fh:
        for i, k in enumerate(allk):
            fh.write(f">{i}\n{k}\n")
    out = jf_query(f"{RES}/_query.fa")
    tair = {canon(k): int(n) for k, n in (l.split() for l in out.splitlines())}
    assert set(tair) == set(allk), f"jellyfish returned {len(tair)} of {len(allk)} k-mers"
    per_f = defaultdict(set)
    for r in rows:
        tw = r.pop("_tw")
        ok = lambda k: tair[canon(k)] <= tw.get(canon(k), 0)          # not elsewhere in TAIR10 / organelles
        r["kmers_with"] = ";".join(sorted(k for k in r.pop("_kw") if ok(k)))
        r["kmers_without"] = ";".join(sorted(k for k in r.pop("_ko") if ok(k)))
        r["kmers_flank"] = ";".join(sorted(k for k in r.pop("_fl") if tair[canon(k)] == 1 and tw.get(canon(k), 0) == 1))
        x = r.pop("_test"); r["type"], r["size"] = vtype(x[1], x[2]), abs(len(x[2]) - len(x[1]))
        for col in ("kmers_with", "kmers_without", "kmers_flank"):
            for k in filter(None, r[col].split(";")):
                per_f[r["founder"]].update((k, rc(k)))
    D = pd.DataFrame(rows).drop_duplicates(["chrom", "founder", "atom", "group", "cand_id"])
    for col in ("with", "without", "flank"):
        D[f"n_kmers_{col}"] = D[f"kmers_{col}"].map(lambda s: len(s.split(";")) if s else 0)
    have = {re.sub(r"_(1P_|2P_)?dedup\.fq\.gz$", "", f) for f in os.listdir(READS) if f.endswith(".fq.gz")}
    D["reads_available"] = D.founder.isin(have)
    D.to_csv(f"{RES}/sites.csv", index=False)
    for f_ in os.listdir(KM):
        os.remove(f"{KM}/{f_}")
    for f_, ks in per_f.items():
        if f_ in have and ks:
            open(f"{KM}/{f_}.txt", "w").write("\n".join(sorted(ks)) + "\n")
    print(D.groupby("group").size().to_string(), "\nfounders to scan:", len(os.listdir(KM)), flush=True)


def verdict(w, o, fl, nw, no, nfl):
    """nw / no / nfl = numbers of with / without / flank test k-mers; w / o / fl = reads carrying them."""
    if nw and no:
        t = w + o
        return "low coverage" if t < 3 else "carrier" if w / t >= 0.9 else "non-carrier" if w / t <= 0.1 else "mixed"
    if (nw or no) and not nfl:
        return "not testable"                      # one-sided with no flank depth: absence of reads means nothing
    if no:
        return "non-carrier (one-sided)" if o >= 3 else "carrier (one-sided)" if o == 0 and fl >= 10 and no >= 3 \
            else "low coverage (one-sided)"
    if nw:
        return "carrier (one-sided)" if w >= 3 else "non-carrier (one-sided)" if w == 0 and fl >= 10 and nw >= 3 \
            else "low coverage (one-sided)"
    return "not testable"


def tally():
    D = pd.read_csv(f"{RES}/sites.csv", dtype={"founder": str}, keep_default_na=False)
    res = {}
    for f_, g in D.groupby("founder"):
        km = f"{KM}/{f_}.txt"; hit = f"{HITS}/{f_}.txt"
        if not os.path.exists(km):
            for i, r in g.iterrows():
                res[i] = (np.nan, np.nan, np.nan, "conflict" if str(r.conflict) == "True" else
                          "no reads" if not r.reads_available else "not testable")
            continue
        assert os.path.exists(hit), f"no read scan for {f_}"
        assert os.path.getmtime(hit) > os.path.getmtime(km), f"read scan of {f_} older than its k-mers"
        index = defaultdict(list)                                       # k-mer (either strand) -> [(row, category)]
        for i, r in g.iterrows():
            for cat in ("with", "without", "flank"):
                for k in filter(None, r[f"kmers_{cat}"].split(";")):
                    index[k].append((i, cat)); index[rc(k)].append((i, cat))
        cnt = defaultdict(int)
        with open(hit) as fh:
            for s in fh:
                s = s.strip(); seen = set()
                for j in range(len(s) - KLEN + 1):
                    for t in index.get(s[j:j + KLEN], ()):
                        seen.add(t)
                for t in seen:
                    cnt[t] += 1
        for i, r in g.iterrows():
            w, o, fl = cnt[(i, "with")], cnt[(i, "without")], cnt[(i, "flank")]
            v = "conflict" if str(r.conflict) == "True" else verdict(w, o, fl, r.n_kmers_with, r.n_kmers_without, r.n_kmers_flank)
            res[i] = (w, o, fl, v)
    D["reads_with"], D["reads_without"], D["reads_flank"], D["verdict"] = zip(*[res[i] for i in D.index])
    D.to_csv(f"{RES}/site_reads.csv", index=False)
    D["test"] = np.where((D.n_kmers_with > 0) & (D.n_kmers_without > 0), "two-sided",
                         np.where((D.n_kmers_with > 0) | (D.n_kmers_without > 0), "one-sided", "none"))
    D["dist_bin"] = pd.cut(pd.to_numeric(D.dist, errors="coerce"), [0, 1, 10, 50], labels=["1", "2-10", "11-50"])
    D["freq_bin"] = pd.cut(D.lr_carriers_other, [-1, 0, 4, 29, 77], labels=["private", "1-4", "5-29", "30+"])
    summ = []
    for keys in (["group"], ["group", "test"], ["group", "type"], ["group", "same_allele", "dist_bin"], ["group", "freq_bin"],
                 ["group", "gap_nrun"]):
        t = D.groupby(keys + ["verdict"], observed=True).size().unstack(fill_value=0)
        t.to_csv(f"{RES}/summary_{'_'.join(keys)}.csv"); summ.append(t)
    print(summ[0].to_string())


if __name__ == "__main__":
    {"sites": sites, "tally": tally}[sys.argv[1]]()
