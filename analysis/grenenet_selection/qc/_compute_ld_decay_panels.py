#!/usr/bin/env python
"""LD decay in the new founder panel vs the GrENE-net phase-1 SNP catalog (231 founders).

Panel version: KMATE_PANEL (lib.py); track names say `arch3_*` for the new panel whichever version is run.
Tracks (all on the same founders, same filters):
  arch3_maf10 / grenenet_maf10  MAF>=0.1 (Kim 2007's 'non-singleton' in 19 accessions is MAF>=2/19); the paper figure
  arch3_ns / grenenet_ns  non-singleton SNPs (MAC>=2, no MAF floor; Kim et al. 2007 filter)
  arch3_q        new-panel SNP records passing the quality filters (MAF>=0.05, call rate>=0.9)
  grenenet_q     GrENE-net catalog SNPs passing the same filters
  arch3_shared   exact (pos,ref,alt) sites that pass the filters in BOTH panels,
  grenenet_shared  ... each evaluated with its OWN panel's genotypes.
The shared pair separates "the panels ascertain different sites" (q vs q) from
"the panels call genotypes differently" (shared vs shared).

Design choices
  * Same MAF and call-rate floors in both panels (r^2 is bounded by the MAF
    difference of two sites, so unequal floors would make the curves incomparable).
  * No positional thinning (it destroys the <10 kb resolution being measured).
    Instead FOCAL SNPs are randomly subsampled (--max-focal) and every quality
    partner within --window bp of a focal is kept.
  * Founders are inbred -> haploid 0/1 genotypes. r^2 is pairwise-complete:
    arch3 has missing calls (var_called), structured by founder. Pairs with
    fewer than --min-n jointly called founders are dropped.
  * Pairs at distance 0 (multi-allelic decomposed records at one position) are
    excluded; they are not LD between distinct sites.
  * Raw r^2 (no 1/n small-sample correction): baseline is ~1/n_founders.
  * Focal SNPs drawn with one random stream per (--seed, chromosome, track).
  * n_pairs counts focal-partner pairs: a pair of two focal SNPs counts twice, and every chromosome has the same number
    of focal SNPs whatever its size (neither biases the mean r2; n_pairs is not the number of distinct pairs).

Inputs: lib.var_pa_prefix(chrN).{meta,var_pa,var_called}.npz (the panel version's founder x record matrices)
        greneNet_final_v1.1.recode.vcf  (GT field, `a|b`; a haploid call needs a == b, het or missing -> missing;
        panel-independent; founders matched to the panel's by founder ID)
Output: qc/results{lib.VSUF}/ld_decay_panels_chr{N}.csv  (chrom, track, bin_lo, bin_hi, n_pairs, mean_r2);
        arch3: qc/results/, arch3v2: qc/results_arch3v2/
Run under the `kmate` env on a compute node (`_submit_ld_decay.sh`).
  --selftest      synthetic checks, no real data
  --chroms 1 2    chromosomes to run
"""
from __future__ import annotations
import argparse, os, sys, zlib
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np
import pandas as pd

GRENENET_VCF = ("/global/scratch/projects/fc_moilab/projects/grenenet-phase1/"
                "vcf/greneNet_final_v1.1.recode.vcf")
# 0.5 kb first bin, then 1 kb bins to 25 kb (the classic LD-decay view), then coarse tail to 100 kb
BIN_EDGES = np.array([1, 500] + list(range(1000, 25001, 1000)) + [30000, 40000, 50000, 75000, 100000])


# ----------------------------------------------------------------- r^2 core
def pair_r2(G, M, i, lo, hi, min_n):
    """Pairwise-complete r^2 between focal row i and rows lo:hi of (G, M).
    G, M: (n_snp, n_founders) uint8, G already zero where M == 0.
    Returns (r2, valid) over rows lo:hi."""
    x = G[i].astype(np.float32); mi = M[i].astype(np.float32)
    Gp = G[lo:hi].astype(np.float32); Mp = M[lo:hi].astype(np.float32)
    n = Mp @ mi          # jointly called
    sx = Mp @ x          # sum of focal over joint calls (x is 0 where missing)
    sy = Gp @ mi         # sum of partner over joint calls
    sxy = Gp @ x
    vx = n * sx - sx * sx            # binary: sum x^2 == sum x
    vy = n * sy - sy * sy
    den = vx * vy
    ok = (n >= min_n) & (den > 0)
    r2 = np.zeros_like(n)
    r2[ok] = (n[ok] * sxy[ok] - sx[ok] * sy[ok]) ** 2 / den[ok]
    return r2, ok


def ld_curve(pos, G, M, idx, window, max_focal, min_n, rng):
    """Sum r^2 and counts per distance bin for SNP subset idx (sorted by pos)."""
    pos = pos[idx]; G = G[idx]; M = M[idx]
    nb = len(BIN_EDGES) - 1
    s = np.zeros(nb); c = np.zeros(nb, dtype=np.int64)
    foc = np.arange(len(pos))
    if len(foc) > max_focal:
        foc = np.sort(rng.choice(foc, max_focal, replace=False))
    for i in foc:
        lo = np.searchsorted(pos, pos[i] - window, "left")
        hi = np.searchsorted(pos, pos[i] + window, "right")
        if hi - lo < 2:
            continue
        r2, ok = pair_r2(G, M, i, lo, hi, min_n)
        d = np.abs(pos[lo:hi] - pos[i])
        ok &= (d >= BIN_EDGES[0]) & (d < BIN_EDGES[-1])
        b = np.searchsorted(BIN_EDGES, d[ok], "right") - 1
        s += np.bincount(b, weights=r2[ok], minlength=nb)
        c += np.bincount(b, minlength=nb)
    return s, c


# ------------------------------------------------------------------ loaders
def _dense(path_base, suffix, shape):
    z = np.load(f"{path_base}.{suffix}.npz", allow_pickle=True)
    out = np.zeros(shape, dtype=np.uint8)           # (founders, records)
    ip, ix, dt = z["indptr"], z["indices"], z["data"]
    for r in range(shape[0]):
        out[r, ix[ip[r]:ip[r + 1]]] = dt[ip[r]:ip[r + 1]]
    return out


def load_arch3(chrom_n):
    """The panel version's SNP records (ref and alt length 1), sorted by position."""
    import lib
    base = lib.var_pa_prefix(f"chr{chrom_n}")
    m = np.load(f"{base}.meta.npz", allow_pickle=True)
    snp = (m["ref_len"] == 1) & (m["alt_len"] == 1)
    shape = tuple(np.load(f"{base}.var_pa.npz", allow_pickle=True)["shape"])
    cols = np.where(snp)[0]
    G = _dense(base, "var_pa", shape)[:, cols].T.copy()      # (snp, founder)
    M = _dense(base, "var_called", shape)[:, cols].T.copy()
    G &= M                                                    # carrier implies called
    pos = m["pos"][cols].astype(np.int64)
    o = np.argsort(pos, kind="stable")
    return dict(founders=[str(f) for f in m["founders"]], pos=pos[o],
                ref=m["ref"][cols].astype(str)[o], alt=m["alt"][cols].astype(str)[o],
                G=G[o], M=M[o])


def load_grenenet(chrom_n, vcf=GRENENET_VCF):
    """Fixed-width GT parse: each sample field is 3 chars `a|b` + tab."""
    pos, ref, alt, rows = [], [], [], []
    seen = False
    with open(vcf, "rb") as fh:
        for line in fh:
            if line[:2] == b"##":
                continue
            if line[:1] == b"#":
                samples = line.rstrip(b"\n").split(b"\t")[9:]
                samples = [s.decode() for s in samples]
                continue
            f = line.split(b"\t", 9)
            if f[0] != str(chrom_n).encode():
                if seen:
                    break
                continue
            seen = True
            tail = f[9].rstrip(b"\n")
            if len(tail) != 4 * len(samples) - 1:
                raise ValueError(f"unexpected GT width at {f[0]}:{f[1]}")
            a = np.frombuffer(tail + b"\t", dtype=np.uint8).reshape(-1, 4)
            a0, sep, a1 = a[:, 0], a[:, 1], a[:, 2]
            # haploid call: both alleles equal and in {0,1}; anything else is missing
            called = (a0 == a1) & ((a0 == 48) | (a0 == 49))
            rows.append(np.where(called, a0 - 48, 0).astype(np.uint8) + 2 * (~called))
            pos.append(int(f[1])); ref.append(f[3].decode()); alt.append(f[4].decode())
    R = np.array(rows, dtype=np.uint8)
    M = (R != 2).astype(np.uint8)
    G = np.where(M == 1, R, 0).astype(np.uint8)
    pos = np.array(pos, dtype=np.int64)
    o = np.argsort(pos, kind="stable")
    return dict(founders=samples, pos=pos[o], ref=np.array(ref)[o], alt=np.array(alt)[o],
                G=G[o], M=M[o])


def align_founders(a, g):
    common = [f for f in a["founders"] if f in set(g["founders"])]
    ia = [a["founders"].index(f) for f in common]
    ig = [g["founders"].index(f) for f in common]
    for p, ix in ((a, ia), (g, ig)):
        p["G"] = p["G"][:, ix]; p["M"] = p["M"][:, ix]; p["founders"] = common
    assert len(common) == len(a["founders"]), "panel founders missing from the GrENE-net VCF"
    return len(common)


def quality_mask(p, maf, call_rate, min_mac=0):
    """call rate >= call_rate, MAF >= maf, and minor-allele count >= min_mac
    (min_mac=2 is the 'non-singleton' filter of Kim et al. 2007)."""
    n_f = p["G"].shape[1]
    ncalled = p["M"].sum(1)
    cr = ncalled / n_f
    ac = p["G"].sum(1)
    freq = np.divide(ac, ncalled, out=np.zeros(len(cr)), where=ncalled > 0)
    mac = np.minimum(ac, ncalled - ac)
    return (cr >= call_rate) & (np.minimum(freq, 1 - freq) >= maf) & (mac >= min_mac)


# --------------------------------------------------------------------- main
def summarise(track, s, c):
    return pd.DataFrame(dict(track=track, bin_lo=BIN_EDGES[:-1], bin_hi=BIN_EDGES[1:],
                             n_pairs=c, mean_r2=np.divide(s, c, out=np.full(len(s), np.nan),
                                                          where=c > 0)))


def run_chrom(chrom_n, args):
    a, g = load_arch3(chrom_n), load_grenenet(chrom_n)
    nf = align_founders(a, g)
    qa, qg = quality_mask(a, args.maf, args.call_rate), quality_mask(g, args.maf, args.call_rate)
    print(f"Chr{chrom_n}: founders in common={nf}  arch3 SNPs {len(qa):,} -> {qa.sum():,}  "
          f"grenenet {len(qg):,} -> {qg.sum():,}  (maf>={args.maf}, call>={args.call_rate})",
          flush=True)
    ka = {k: i for i, k in enumerate(zip(a["pos"].tolist(), a["ref"].tolist(), a["alt"].tolist()))}
    kg = set(zip(g["pos"].tolist(), g["ref"].tolist(), g["alt"].tolist()))
    assert len(ka) == len(a["pos"]) and len(kg) == len(g["pos"]), "duplicate (pos, ref, alt) SNP key"
    assert all(len(r) == 1 for r in g["ref"]) and all(len(x) == 1 for x in g["alt"]), "GrENE-net VCF: non-SNP record"
    shared_a, shared_g = [], []
    for j, k in enumerate(zip(g["pos"].tolist(), g["ref"].tolist(), g["alt"].tolist())):
        i = ka.get(k)
        if i is not None and qa[i] and qg[j]:
            shared_a.append(i); shared_g.append(j)
    shared_a, shared_g = np.array(shared_a), np.array(shared_g)
    o = np.argsort(a["pos"][shared_a], kind="stable")
    shared_a, shared_g = shared_a[o], shared_g[o]
    print(f"  shared exact sites passing in both: {len(shared_a):,}", flush=True)
    na, ng = quality_mask(a, 0.0, args.call_rate, 2), quality_mask(g, 0.0, args.call_rate, 2)
    print(f"  non-singleton (MAC>=2, no MAF floor): arch3 {na.sum():,}  grenenet {ng.sum():,}", flush=True)
    ma, mg = quality_mask(a, 0.1, args.call_rate), quality_mask(g, 0.1, args.call_rate)
    print(f"  MAF>=0.1 (Kim 2007: non-singleton in 19 accessions = MAF>=2/19): "
          f"arch3 {ma.sum():,}  grenenet {mg.sum():,}", flush=True)
    jobs = [("arch3_q", a, np.where(qa)[0]), ("grenenet_q", g, np.where(qg)[0]),
            ("arch3_maf10", a, np.where(ma)[0]), ("grenenet_maf10", g, np.where(mg)[0]),
            ("arch3_ns", a, np.where(na)[0]), ("grenenet_ns", g, np.where(ng)[0]),
            ("arch3_shared", a, shared_a), ("grenenet_shared", g, shared_g)]
    out = []
    for name, p, idx in jobs:
        # one random stream per (seed, chromosome, track): a track's focal SNPs do not depend on the other tracks, so
        # the grenenet_* tracks are the same whichever panel version is run (fixed 2026-10-21; before, one stream was
        # shared by the tracks in turn)
        rng = np.random.default_rng([args.seed, chrom_n, zlib.crc32(name.encode())])
        s, c = ld_curve(p["pos"], p["G"], p["M"], idx, args.window, args.max_focal,
                        args.min_n, rng)
        df = summarise(name, s, c); df.insert(0, "chrom", f"Chr{chrom_n}")
        out.append(df)
        print(f"  {name:16s} n_snp={len(idx):,}  r2 by bin: "
              + " ".join(f"{x:.3f}" for x in df.mean_r2), flush=True)
    res = pd.concat(out, ignore_index=True)
    path = f"{args.out_dir}/ld_decay_panels_chr{chrom_n}.csv"
    res.to_csv(path, index=False)
    print(f"[saved] {path}")


def selftest():
    rng = np.random.default_rng(1)
    n_f, n_s = 231, 60
    # haplotype blocks of 10 SNPs: SNPs copy the block latent with 5% flips -> strong LD within block
    lat = rng.integers(0, 2, (n_f, n_s // 10))
    X = np.repeat(lat, 10, axis=1)
    X = np.where(rng.random(X.shape) < 0.05, 1 - X, X).T.astype(np.uint8)   # (snp, founder)
    M = (rng.random(X.shape) > 0.1).astype(np.uint8)                          # 10% missing
    G = X * M
    pos = np.arange(n_s) * 100 + 1000
    # 1. pairwise-complete r^2 equals brute-force corrcoef on jointly called founders
    for i in (0, 7, 33):
        r2, ok = pair_r2(G, M, i, 0, n_s, 20)
        for j in range(n_s):
            both = (M[i] == 1) & (M[j] == 1)
            if i == j or not ok[j]:
                continue
            ref = np.corrcoef(X[i][both], X[j][both])[0, 1] ** 2
            assert abs(r2[j] - ref) < 1e-3, (i, j, r2[j], ref)
    print("ok  pair_r2 matches brute-force pairwise-complete corrcoef")
    # 2. LD structure: within-block (d<=900) >> between-block pairs at long distance
    s, c = ld_curve(pos, G, M, np.arange(n_s), 6000, 10**6, 20, rng)
    curve = np.divide(s, c, out=np.zeros_like(s), where=c > 0)
    near = s[BIN_EDGES[:-1] < 1000].sum() / c[BIN_EDGES[:-1] < 1000].sum()
    far_m = BIN_EDGES[:-1] >= 2000
    far = s[far_m].sum() / c[far_m].sum()
    assert near > 0.2 and far < 0.05 and near > 5 * far, (near, far)
    print(f"ok  LD decays: near mean r2={near:.3f}, far mean r2={far:.3f}")
    # 3. distance-0 pairs excluded
    pos0 = pos.copy(); pos0[1] = pos0[0]
    s0, c0 = ld_curve(pos0, G, M, np.arange(n_s), 6000, 10**6, 20, rng)
    assert c0.sum() < c.sum()
    print("ok  distance-0 pairs excluded")
    # 4. quality filter
    p = dict(G=np.array([[1, 1, 1, 1], [1, 0, 0, 0], [1, 0, 1, 0]], np.uint8),
             M=np.array([[1, 1, 1, 1], [1, 1, 1, 1], [1, 1, 0, 0]], np.uint8))
    p["G"] &= p["M"]   # genotypes are zero where not called, as in the loaders
    q = quality_mask(p, 0.2, 0.9)
    assert q.tolist() == [False, True, False], q
    assert quality_mask(p, 0.0, 0.0, 2).tolist() == [False, False, False]   # MACs are 0, 1, 1
    assert quality_mask(p, 0.0, 0.0, 1).tolist() == [False, True, True]
    print("ok  MAF / call-rate filter")
    # 5. GrENE-Net fixed-width GT parser on a tiny VCF
    import tempfile
    vcf = ("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n"
           "1\t10\t.\tA\tT\t.\t.\t.\tGT\t0|0\t1|1\t.|.\n"
           "1\t20\t.\tC\tG\t.\t.\t.\tGT\t1|1\t0|1\t0|0\n"
           "2\t5\t.\tC\tG\t.\t.\t.\tGT\t1|1\t0|0\t0|0\n")
    with tempfile.NamedTemporaryFile("w", suffix=".vcf", delete=False) as fh:
        fh.write(vcf)
    t = load_grenenet(1, fh.name); os.unlink(fh.name)
    assert t["G"].tolist() == [[0, 1, 0], [1, 0, 0]] and t["M"].tolist() == [[1, 1, 0], [1, 0, 1]], t
    assert t["founders"] == ["A", "B", "C"] and t["pos"].tolist() == [10, 20]
    print("ok  VCF parser (haploid calls, het/missing -> missing, stops at chrom end)")
    print("SELFTEST PASSED")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--chroms", type=int, nargs="+", default=[1, 2, 3, 4, 5])
    ap.add_argument("--maf", type=float, default=0.05)
    ap.add_argument("--call-rate", type=float, default=0.9)
    ap.add_argument("--window", type=int, default=100000)
    ap.add_argument("--max-focal", type=int, default=5000)
    ap.add_argument("--min-n", type=int, default=100)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out-dir", default=None, help="default qc/results{lib.VSUF}; must belong to the panel version")
    args = ap.parse_args()
    if args.selftest:
        selftest()
    else:
        import lib
        args.out_dir = args.out_dir or f"{lib.GEA}/qc/results{lib.VSUF}"
        lib.check_version_dir(args.out_dir, "--out-dir")
        os.makedirs(args.out_dir, exist_ok=True)
        for c in args.chroms:
            run_chrom(c, args)
