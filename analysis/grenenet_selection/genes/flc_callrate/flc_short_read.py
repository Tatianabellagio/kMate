#!/usr/bin/env python
"""Genotypes for the 153 short-read founders at the FLC bubble. No panel file changes; everything is written under results/flc_short_read.

genotypes       PanGenie on the split FLC graph (claude_scratch/flc_sizematch/popped/genotyped_153) -> panel records of the bubble, by the
                child-allele map validated in the leave-one-out test; production QC (GQ >= 20, het = missing). The whole-bubble calls of the
                fix-2 test (panel_fix2_chr5/genotyped) are converted too, for comparison. Long-read genotypes stay as in arch3v2.
junction_kmers  31-mers spanning each focal SV's breakpoints (junction) and the same site without it (empty), at least 10 bases on each side.
junction_count  counts them in one founder's reads with jellyfish (array over founders).
junction_report calibrates the read check on long-read founders against their assemblies, then calls the short-read founders and compares
                with PanGenie. Flanks are Col-0 sequence, so a founder diverged at a breakpoint reads as uninformative. env: kmate."""
import glob, os, pickle, subprocess, sys
import numpy as np, pandas as pd, scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
GEA = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, GEA)
import lib                                                       # noqa: E402

sys.path.insert(0, f"{os.path.dirname(GEA)}/panel_qc/pangenie_accuracy")
import score_loo_arch3 as S                                       # noqa: E402

assert lib.PANEL == "arch3v2" and S.PANEL == "arch3v2"
SCR = "/global/scratch/users/tbellg/claude_scratch"
POP = f"{SCR}/flc_sizematch/popped"
FIX2 = f"{SCR}/panel_fix2_chr5"
OUT = f"{HERE}/results/flc_short_read"; os.makedirs(OUT, exist_ok=True)
PANG_VCF = "/global/scratch/users/tbellg/pang/pang_1001gplus/pang_all/output/pang_1001gplus_all.vcf.gz"
READS = f"{S.PROJ}/panel/pangenie_genotyping/data"
JF = "/global/home/users/tbellg/miniforge3/envs/kmate/bin/jellyfish"
BUB = (3_163_568, 3_163_568 + 46_710); WIN = (3_172_000, 3_185_000)
GENE = (3_173_497, 3_179_448)
K_ = 31; MIN_SIDE = 10; SV_BP = 50
SHORT = open(f"{FIX2}/samples_153.txt").read().split()


def panel():
    base = lib.var_pa_prefix("Chr5")
    m = np.load(f"{base}.meta.npz", allow_pickle=True)
    return m, sp.load_npz(f"{base}.var_pa.npz").tocsc(), sp.load_npz(f"{base}.var_called.npz").tocsc()


def bubble_map():
    """atoms of the bubble, their panel rows, classes and positions, and each assembly's carrier mask from its whole-bubble allele."""
    with open(f"{S.CACHE}/chr5.pkl", "rb") as fh:
        K = pickle.load(fh)
    rec = next(v for (p, _), v in K["amap"].items() if p == BUB[0])
    atoms = np.unique(np.concatenate(list(rec.values())))
    R = np.load(f"{S.CACHE}/records_chr5.npz")
    hdr = subprocess.run([S.BCF, "query", "-l", PANG_VCF], capture_output=True, text=True, check=True).stdout.split()
    _, ref0, alt0, *g0 = next(S.stream(["-r", f"Chr5:{BUB[0]}-{BUB[0]}", "-f", "%POS\t%REF\t%ALT[\t%GT]\n", PANG_VCF]))
    alts0 = alt0.split(",")
    carrier0 = [np.zeros(len(atoms), bool)] + [np.isin(atoms, rec[(S.crc(a), len(a))]) for a in alts0]
    asm = np.full((len(hdr), len(atoms)), np.nan)
    for i, g in enumerate(g0):
        if g != ".":
            asm[i] = carrier0[int(g)]
    want = {int(a): i for i, a in enumerate(atoms)}
    apos = np.zeros(len(atoms), int)
    for j, (p, r, a) in enumerate(S.stream(["-f", "%POS\t%REF\t%ALT\n", f"{S.ARCH3}/chr5/chr5_135_annotated_biallelic.sorted.vcf.gz"])):
        if j in want:
            apos[want[j]] = int(p)
    assert (apos > 0).all()
    return dict(atoms=atoms, cols=R["col"][atoms], cls=K["cls"][atoms], apos=apos, asm=asm, rec=rec, carrier0=carrier0, hdr=hdr)


def children():
    ch = []
    for l in open(f"{POP}/flc_children.vcf"):
        if l.startswith("#"):
            continue
        f = l.rstrip("\n").split("\t")
        ch.append(dict(pos=int(f[1]), ref=f[3], alts=f[4].split(","), gts=np.array([-1 if g.startswith(".") else int(g.split("|")[0]) for g in f[9:]])))
    return ch


def genotypes():
    B = bubble_map(); ch = children()
    atoms, cols, asm = B["atoms"], B["cols"], B["asm"]
    starts = np.array([x["pos"] for x in ch]); ends = np.array([x["pos"] + len(x["ref"]) for x in ch])
    idx = np.searchsorted(starts, B["apos"], side="right") - 1
    ach = np.where((idx >= 0) & (B["apos"] < ends[np.clip(idx, 0, None)]), idx, -1)
    members = {}
    for i, k in enumerate(ach):
        if k >= 0:
            members.setdefault(int(k), []).append(i)
    # child allele -> atoms it carries, once, from all assemblies: purity was 1.000 in the audit of the test
    allele_atoms = {}
    for k, mem in members.items():
        x = ch[k]
        mem = np.array(mem)
        for ci in range(len(x["alts"]) + 1):
            who = x["gts"] == ci
            if who.any():
                allele_atoms[(k, ci)] = (mem, np.nan_to_num(np.nanmean(asm[who][:, mem], axis=0)) > .5)
    D_split = np.full((len(SHORT), len(atoms)), -1, np.int8); D_whole = D_split.copy()
    gq_child = []
    for si, s in enumerate(SHORT):
        G = pd.DataFrame(S.stream(["-r", f"Chr5:{BUB[0]}-{BUB[1]}", "-f", "%POS\t%REF\t%ALT\t[%GT]\t[%GQ]\n", f"{POP}/genotyped_153/{s}_genotyping.vcf.gz"]), columns=["pos", "ref", "alt", "gt", "gq"])
        G["pos"] = G.pos.astype(int)
        assert G.pos.is_unique
        G = G.set_index("pos")
        gq_child.append((pd.to_numeric(G["gq"], errors="coerce") >= 20).mean())
        for k, mem in members.items():
            x = ch[k]
            if x["pos"] not in G.index:
                continue
            r = G.loc[x["pos"]]
            al = r["gt"].replace("|", "/").split("/")
            if "." in al or r["gq"] in (".", "") or int(r["gq"]) < 20:
                continue
            seq = [r["ref"]] + r["alt"].split(",")
            carry = []
            for a in al:
                s_ = seq[int(a)]
                ci = 0 if s_ == x["ref"] else x["alts"].index(s_) + 1
                got = allele_atoms.get((k, ci))
                carry.append(got[1] if got is not None else np.zeros(len(mem), bool))
            dose = carry[0].astype(int) + carry[1].astype(int)
            D_split[si, np.array(mem)] = np.where(dose == 1, -1, dose)
        # whole-bubble calls of the fix-2 test
        v = f"{FIX2}/genotyped/{s}_genotyping.vcf.gz"
        _, rr, aa, gg, qq = next(S.stream(["-r", f"Chr5:{BUB[0]}-{BUB[0]}", "-f", "%POS\t%REF\t%ALT\t[%GT]\t[%GQ]\n", v]))
        al = gg.replace("|", "/").split("/")
        if "." not in al and qq not in (".", "") and int(qq) >= 20:
            pth = [np.zeros(len(atoms), bool)] + [np.isin(atoms, B["rec"][(S.crc(a), len(a))]) for a in aa.split(",")]
            dose = pth[int(al[0])].astype(int) + pth[int(al[1])].astype(int)
            D_whole[si] = np.where(dose == 1, -1, dose)
        if si % 25 == 0:
            print(s, "done", flush=True)
    np.savez_compressed(f"{OUT}/genotypes.npz", D_split=D_split, D_whole=D_whole, atoms=atoms, cols=cols, cls=B["cls"], apos=B["apos"], short=np.array(SHORT), atom_child=ach)
    inp = cols >= 0
    print(f"atoms {len(atoms):,}; in the panel {inp.sum():,}; panel rows unique {len(set(cols[inp])) == inp.sum()}")
    print("share of child calls with GQ >= 20, per founder: median", round(float(np.median(gq_child)), 3), "min", round(float(np.min(gq_child)), 3))
    m, P, C = panel()
    short_idx = np.array([np.where(m["founders"].astype(str) == s)[0][0] for s in SHORT])
    pa_old = np.asarray(P[:, cols[inp]].todense()); ca_old = np.asarray(C[:, cols[inp]].todense())
    assert not ca_old[short_idx].any(), "a short-read founder is already called in the bubble"
    rows = []
    for name, D in (("whole bubble", D_whole), ("split", D_split)):
        d = D[:, inp]
        cal = ca_old.sum(0) + (d >= 0).sum(0)
        car = pa_old.sum(0) + (d == 2).sum(0)
        t = pd.DataFrame(dict(cls=np.array(S.CLS)[B["cls"][inp]], gene=(B["apos"][inp] >= GENE[0]) & (B["apos"][inp] <= GENE[1]), called=cal, car=car, new=(d == 2).sum(0)))
        for (c, g), x in t.groupby(["cls", "gene"]):
            rows.append(dict(arm=name, cls=c, region="gene" if g else "rest", records=len(x), median_called=x.called.median(), pass_50=int((x.called >= 116).sum()), pass_mac2=int(((x.called >= 116) & (x.car >= 2)).sum()), new_short_carriers=int(x.new.sum())))
    T = pd.DataFrame(rows); T.to_csv(f"{OUT}/call_rate.csv", index=False)
    pd.set_option("display.width", 200); pd.set_option("display.max_rows", 100)
    print("\nrecords: founders called (of 231, long-read included), floor 116\n", T.to_string(index=False))
    both = (D_whole[:, inp] >= 0) & (D_split[:, inp] >= 0)
    print("\nwhole vs split on doubly called founder x record cells:", int(both.sum()), "agree", round(float((D_whole[:, inp][both] == D_split[:, inp][both]).mean()), 4))
    print("founders with a whole-bubble call:", int((D_whole >= 0).any(1).sum()), "of 153")


def focal_records():
    """Panel rows of each focal SV event. Chr5 af_store order = panel non-SNP order."""
    m, P, C = panel()
    rl, al = m["ref_len"].astype(int), m["alt_len"].astype(int)
    panel_ns = np.where(~((rl == 1) & (al == 1)))[0]
    idx = np.load(f"{lib.AF_STORE}/index_nonsnp.npz", allow_pickle=True)
    w = np.where(idx["chrom"].astype(str) == "Chr5")[0]
    assert len(w) == len(panel_ns) and np.array_equal(idx["pos"][w].astype(int), m["pos"][panel_ns].astype(int))
    U = np.load(f"{lib.SV_ADAPTIVE}/nonsnp_event_units.npz")
    up = idx["pos"][U["rep"]].astype(int); uch = idx["chrom"][U["rep"]].astype(str)
    fu = np.where((uch == "Chr5") & (up >= WIN[0]) & (up < WIN[1]) & (np.abs(U["dlen"]) > SV_BP))[0]
    out = {}
    for u in fu:
        out[int(u)] = dict(rows=panel_ns[U["indices"][U["indptr"][u]:U["indptr"][u + 1]] - w[0]], pos=int(up[u]), dlen=int(U["dlen"][u]))
    return m, P, C, out


def trim(ref, alt):
    a = 0
    while a < min(len(ref), len(alt)) and ref[a] == alt[a]:
        a += 1
    b = 0
    while b < min(len(ref), len(alt)) - a and ref[-1 - b] == alt[-1 - b]:
        b += 1
    return a, ref[a:len(ref) - b], alt[a:len(alt) - b]


def spanning(left, right):
    """31-mers across left|right with at least MIN_SIDE bases each side."""
    s = left + right
    return [s[i:i + K_] for i in range(len(left) - K_ + MIN_SIDE, len(left) - MIN_SIDE + 1) if i >= 0 and i + K_ <= len(s)]


def junction_kmers():
    m, _, _, F = focal_records()
    g = "".join(l.strip() for l in open(f"{FIX2}/chr5.fa") if not l.startswith(">")).upper()
    rows = []
    for u, x in F.items():
        for r in x["rows"]:
            ref, alt = str(m["ref"][r]).upper(), str(m["alt"][r]).upper()
            assert g[int(m["pos"][r]) - 1:int(m["pos"][r]) - 1 + len(ref)] == ref, r
            a, dr, ia = trim(ref, alt)
            st = int(m["pos"][r]) - 1 + a
            L, Rr = g[st - K_:st], g[st + len(dr):st + len(dr) + K_]
            jun, emp = [], []
            if ia:
                jun += spanning(L, ia[:K_]) + spanning(ia[-K_:], Rr)
            else:
                jun += spanning(L, Rr)
            if dr:
                emp += spanning(L, dr[:K_]) + spanning(dr[-K_:], Rr)
            else:
                emp += spanning(L, Rr)
            rows += [dict(unit=u, row=int(r), kmer=k, kind="junction") for k in jun] + [dict(unit=u, row=int(r), kmer=k, kind="empty") for k in emp]
    T = pd.DataFrame(rows)
    T = T[~T.kmer.str.contains("N")]
    comp = str.maketrans("ACGT", "TGCA")
    T["canon"] = [min(k, k.translate(comp)[::-1]) for k in T.kmer]
    both = set(T.canon[T.kind == "junction"]) & set(T.canon[T.kind == "empty"])
    print("k-mers", len(T), "unique", T.canon.nunique(), "in both classes, dropped per allele only:", len(both))
    T.to_csv(f"{OUT}/junction_kmers.csv.gz", index=False)
    with open(f"{OUT}/junction_kmers.fa", "w") as fh:
        for i, k in enumerate(sorted(set(T.canon))):
            fh.write(f">{i}\n{k}\n")
    fo = m["founders"].astype(str).tolist()
    pd.Series(fo).to_csv(f"{OUT}/founders.txt", index=False, header=False)


def reads_of(s):
    d = READS
    for c in ([f"{d}/preprocessed/{s}_1.dedup.fq.gz", f"{d}/preprocessed/{s}_2.dedup.fq.gz"], [f"{d}/preprocessed/{s}.dedup.fq.gz"],
              [f"{d}/loo_preprocessed/{s}_1P_dedup.fq.gz", f"{d}/loo_preprocessed/{s}_2P_dedup.fq.gz"], [f"{d}/loo_preprocessed/{s}_dedup.fq.gz"]):
        if all(os.path.exists(x) for x in c):
            return c
    return None


def junction_count(i):
    s = open(f"{OUT}/founders.txt").read().split()[i - 1]
    rs = reads_of(s)
    os.makedirs(f"{OUT}/counts", exist_ok=True)
    if rs is None:
        print(s, "no reads"); return
    w = f"{OUT}/counts/{s}.jf"
    gen = f"{OUT}/counts/{s}.gen"
    open(gen, "w").write("\n".join(f"zcat {x}" for x in rs) + "\n")
    subprocess.run([JF, "count", "-m", str(K_), "-C", "-s", "20M", "-t", "4", "--if", f"{OUT}/junction_kmers.fa", "-g", gen, "-G", "2", "-o", w], check=True)
    out = subprocess.run([JF, "dump", "-c", w], check=True, capture_output=True, text=True).stdout
    open(f"{OUT}/counts/{s}.txt", "w").write(out)
    os.remove(w); os.remove(gen)
    print(s, "done", len(rs), flush=True)


def junction_report():
    T = pd.read_csv(f"{OUT}/junction_kmers.csv.gz")
    m, P, C, F = focal_records()
    fo = m["founders"].astype(str)
    both = set(T.canon[T.kind == "junction"]) & set(T.canon[T.kind == "empty"])
    G = np.load(f"{OUT}/genotypes.npz")
    col2at = {int(c): i for i, c in enumerate(G["cols"]) if c >= 0}
    rows = []
    for s in fo:
        f = f"{OUT}/counts/{s}.txt"
        if not os.path.exists(f):
            continue
        c = pd.read_csv(f, sep=" ", header=None, names=["canon", "n"]).set_index("canon").n
        for u in F:
            t = T[T.unit == u]
            j = t[t.kind == "junction"].canon; e = t[t.kind == "empty"].canon
            j = j[~j.isin(set(e))].drop_duplicates(); e = e[~e.isin(set(t.canon[t.kind == "junction"]))].drop_duplicates()
            cj, ce = c.reindex(j).fillna(0), c.reindex(e).fillna(0)
            rows.append(dict(founder=s, unit=u, n_jk=len(cj), j_present=(cj >= 2).mean() if len(cj) else np.nan, j_med=cj.median(), n_ek=len(ce), e_present=(ce >= 2).mean() if len(ce) else np.nan, e_med=ce.median()))
    X = pd.DataFrame(rows)
    # the split PanGenie calls, and long-read truth, at event level
    fi = {s: i for i, s in enumerate(fo)}
    short = G["short"].astype(str)
    lab, truth = [], []
    for u, x in F.items():
        pa = np.asarray(P[:, x["rows"]].sum(1)).ravel() > 0; ca = np.asarray(C[:, x["rows"]].sum(1)).ravel() > 0
        at = [col2at[int(r)] for r in x["rows"] if int(r) in col2at]
        ds = G["D_split"][:, at]; dw = G["D_whole"][:, at]
        for s in fo:
            i = fi[s]
            if s in set(short):
                k = np.where(short == s)[0][0]
                sp_, wh = ds[k], dw[k]
                pg = 1 if (sp_ == 2).any() else 0 if (sp_ == 0).all() else -1
                wg = 1 if (dw[k] == 2).any() else 0 if (dw[k] == 0).all() else -1
                lab.append(dict(founder=s, unit=u, src="short", truth=-1, split=pg, whole=wg))
            else:
                lab.append(dict(founder=s, unit=u, src="long", truth=(1 if pa[i] else 0) if ca[i] else -1, split=-1, whole=-1))
    Y = X.merge(pd.DataFrame(lab), on=["founder", "unit"])
    Y["label"] = Y.unit.map(lambda u: f"{F[u]['dlen']:+d}@{F[u]['pos']}")
    # rule: carrier if at least half the junction k-mers are seen; absent if at most one in ten is seen and at least half the empty ones are
    Y["jcall"] = np.select([Y.j_present >= .5, (Y.j_present <= .1) & (Y.e_present >= .5)], [1, 0], -1)
    Y.to_csv(f"{OUT}/junction_calls.csv.gz", index=False)
    pd.set_option("display.width", 220); pd.set_option("display.max_rows", 100); pd.set_option("display.float_format", lambda v: f"{v:.3g}")
    rows = []
    for l, g in Y.groupby("label", sort=False):
        L = g[(g.src == "long") & (g.truth >= 0)]; Sh = g[g.src == "short"]
        tp = ((L.jcall == 1) & (L.truth == 1)).sum(); fn = ((L.jcall == 0) & (L.truth == 1)).sum(); fp = ((L.jcall == 1) & (L.truth == 0)).sum(); tn = ((L.jcall == 0) & (L.truth == 0)).sum()
        rows.append(dict(label=l, jk=int(g.n_jk.iloc[0]), ek=int(g.n_ek.iloc[0]), long_carriers=int((L.truth == 1).sum()), long_tp=int(tp), long_fn=int(fn), long_uninf_carrier=int(((L.jcall == -1) & (L.truth == 1)).sum()), long_fp=int(fp), long_tn=int(tn),
                         short_read_founders=int(len(Sh)), short_read_carrier=int((Sh.jcall == 1).sum()), short_read_absent=int((Sh.jcall == 0).sum()), short_read_uninf=int((Sh.jcall == -1).sum()),
                         pangenie_split_carrier=int((Sh.split == 1).sum()), pangenie_and_reads=int(((Sh.split == 1) & (Sh.jcall == 1)).sum()), pangenie_not_reads=int(((Sh.split == 1) & (Sh.jcall == 0)).sum()), reads_not_pangenie=int(((Sh.split == 0) & (Sh.jcall == 1)).sum()),
                         whole_carrier=int((Sh.whole == 1).sum()), whole_and_reads=int(((Sh.whole == 1) & (Sh.jcall == 1)).sum()), whole_not_reads=int(((Sh.whole == 1) & (Sh.jcall == 0)).sum())))
    Rp = pd.DataFrame(rows); Rp.to_csv(f"{OUT}/junction_summary.csv", index=False)
    print("founders with reads:", Y.founder.nunique(), "| long", Y[Y.src == "long"].founder.nunique(), "| short", Y[Y.src == "short"].founder.nunique())
    print("\nread check, calibrated on long-read founders, then short-read founders against PanGenie\n", Rp.to_string(index=False))


if __name__ == "__main__":
    c = sys.argv[1]
    if c == "junction_count":
        junction_count(int(sys.argv[2]))
    else:
        {"genotypes": genotypes, "junction_kmers": junction_kmers, "junction_report": junction_report}[c]()
