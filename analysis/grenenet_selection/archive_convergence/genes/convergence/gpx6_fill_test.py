#!/usr/bin/env python
"""Does GPX6's signal survive filling the founders kMate cannot see? (the FLC test, at Chr4)

At FLC, replacing the 153 uncalled founders' genotypes with the phase-1 panel's -- while
keeping kMate's OWN founder mixtures h -- made kMate agree with hapFIRE (r 0.68 -> 0.997) and
dropped the climate gradient onto phase-1's value. The signal was the 78-founder restriction.

GPX6 (AT4G11600, Chr4:7,011,705, a 1,164 bp promoter deletion) is the project's flagship
candidate and sits in the same stratum: in the 220 kb window around it, only ~12% of tested
records are called in <50% of founders, yet 100% of the 62 Bonferroni SNPs and 98% of the 64
non-SNP hits are. So the locus has no SNP-based fallback -- if the restriction is driving it,
the whole locus goes.

The deletion itself cannot be filled (phase-1 carries no SVs), so the test runs on its
perfect-LD tag SNP at Chr4:7,013,143 (r2 = 1.00 to the deletion) and the other top SNPs of
the block, on the axis the locus is called on, pc1.

env: kmate. Compute node.
"""
from __future__ import annotations
import glob
import os
import sys
import numpy as np
import pandas as pd
from scipy.stats import pearsonr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))
import lib                                                        # noqa: E402
import scipy.sparse as sp                                         # noqa: E402

OUT = f"{HERE}/results/flc_case"
Z = "/global/scratch/projects/fc_moilab/projects/grenenet-phase1/zenodo/greneNet_final_v1.1"
P1 = "/global/scratch/users/tbellg/gea_grene-net/lfmm/lfmm_last_gen/lfmm_fullresults_all_k"
P1DP = "/global/scratch/users/tbellg/gea_grene-net/key_files/delta_p_maf05_mincount05_lastgensamples.csv"
CHROM, CH = "Chr4", 4
SNPS = [6986266, 7013085, 7013143, 7013187, 7013313, 7013485, 7013498, 7100560]
BIOS = [f"bio{i}" for i in range(1, 20)]


def pool_pc1(meta: pd.DataFrame) -> np.ndarray:
    """pc1 exactly as build_class_matrices.py defines it (per pool, +bio1 oriented)."""
    m = meta[BIOS].to_numpy(float)
    Zs = (m - m.mean(0)) / m.std(0, ddof=0)
    U, S, Vt = np.linalg.svd(Zs - Zs.mean(0), full_matrices=False)
    sc = U[:, 0] * S[0]
    if np.corrcoef(sc, m[:, 0])[0, 1] < 0:
        sc = -sc
    return (sc - sc.mean()) / sc.std(ddof=0)


def main() -> None:
    base = f"{lib.PROJ}/panel/arch3/{CHROM.lower()}/var_pa_231_arch3_{CHROM.lower()}"
    m = np.load(f"{base}.meta.npz", allow_pickle=True)
    founders = m["founders"].astype(str)
    cols = np.array([np.where((m["pos"] == p) & (m["ref_len"] == 1) & (m["alt_len"] == 1))[0][0]
                     for p in SNPS])
    G78 = np.asarray((sp.load_npz(f"{base}.var_pa.npz").tocsc()[:, cols] > 0).todense()).astype(float)
    C78 = np.asarray((sp.load_npz(f"{base}.var_called.npz").tocsc()[:, cols] > 0).todense()).astype(float)
    alts = [str(m["alt"][c]) for c in cols]
    print(f"panel: {int(C78[:, 0].sum())} of 231 founders called at these SNPs")

    fam = pd.read_csv(Z + ".fam", sep=r"\s+", header=None)[0].astype(str).to_numpy()
    bim = pd.read_csv(Z + ".bim", sep="\t", header=None,
                      names=["chr", "id", "cm", "pos", "a1", "a2"])
    bim["row"] = np.arange(len(bim))
    b4 = bim[(bim["chr"] == CH) & bim.pos.isin(SNPS)].drop_duplicates("pos").set_index("pos")
    N = len(fam); nb = (N + 3) // 4
    LUT = np.array([[{0: 2, 1: np.nan, 2: 1, 3: 0}[(x >> (2 * k)) & 3] for k in range(4)]
                    for x in range(256)], float)
    order = [list(fam).index(f) for f in founders]
    G231 = np.full((231, len(SNPS)), np.nan)
    have = []
    with open(Z + ".bed", "rb") as fh:
        fh.read(3)
        for j, p in enumerate(SNPS):
            if p not in b4.index:
                continue
            r = b4.loc[p]
            fh.seek(3 + int(r.row) * nb)
            g = LUT[np.frombuffer(fh.read(nb), dtype=np.uint8)].ravel()[:N] / 2.0
            gg = g if r.a1 == alts[j] else (1 - g if r.a2 == alts[j] else np.full(N, np.nan))
            G231[:, j] = gg[order]
            have.append(j)
    print(f"phase-1 genotypes available for {len(have)} of {len(SNPS)} SNPs")
    G231 = np.nan_to_num(G231)

    meta = pd.read_csv(f"{lib.GEA}/common/results/pool_matrices/pool_gen9_snp.meta.csv")
    pc1 = pool_pc1(meta)
    PT = lib.pool_table(); PT = PT[PT.pool.isin(set(meta.pool))]
    HE = {os.path.basename(f).split(f"_{CHROM}")[0]: np.load(f, allow_pickle=True)[CHROM]
          for f in glob.glob(f"{lib.OUT}/*_{CHROM}.h_per_chrom.npz")}
    HS = [np.load(f, allow_pickle=True)[CHROM]
          for f in glob.glob(f"{lib.SEEDMIX}/*_{CHROM}.h_per_chrom.npz")]
    H = np.zeros((len(meta), 231))
    for i, pl in enumerate(meta.pool):
        sub = PT[PT.pool == pl]
        w, hs = [], []
        for r in sub.itertuples():
            if r.sampleid in HE:
                w.append(max(r.flowerscollected, 1e-9)); hs.append(HE[r.sampleid])
        H[i] = np.average(np.array(hs), axis=0, weights=np.array(w))
    h0 = np.mean(np.array(HS), axis=0)

    def mar(h):  return (h @ (G78 * C78)) / np.maximum(h @ C78, 1e-12)
    def full(h): return h @ G231
    dK = np.array([mar(H[i]) for i in range(len(meta))]) - mar(h0)
    dF = np.array([full(H[i]) for i in range(len(meta))]) - full(h0)

    ids = pd.read_csv(f"{P1}/lfmm_bio6_k16_results.csv", usecols=["snp_id"])
    c = ids.snp_id.str.split("_", expand=True)
    ids["chr"], ids["pos"] = c[0], c[1].astype(int)
    want = {int(i) + 1: int(p) for i, p in
            zip(np.where((ids["chr"] == str(CH)) & ids.pos.isin(SNPS))[0],
                ids.pos.values[(ids["chr"] == str(CH)) & ids.pos.isin(SNPS)])}
    hdr = open(P1DP).readline().rstrip("\n").split(",")
    got = {}
    with open(P1DP) as fh:
        fh.readline()
        for n, line in enumerate(fh, start=1):
            if n in want:
                got[want[n]] = np.fromstring(line, sep=",")
            if want and n > max(want):
                break
    print(f"hapFIRE Delta p recovered for {len(got)} SNPs")
    Hp = pd.DataFrame(got, index=hdr) if got else None

    site = meta.site.to_numpy()
    rows = []
    for j, p in enumerate(SNPS):
        if j not in have:
            continue
        ests = {"kMate (78, production)": dK[:, j], "kMate, 153 filled (231)": dF[:, j]}
        if Hp is not None and p in Hp.columns:
            shared = [q for q in meta.pool if q in Hp.index]
            ix = [list(meta.pool).index(q) for q in shared]
            ests["hapFIRE / phase-1"] = Hp.loc[shared, p].to_numpy()
            s_, x_ = np.array(site)[ix], pc1[ix]
        for nm, v in ests.items():
            s2 = np.array(site)[ix] if nm.startswith("hapFIRE") else site
            x2 = pc1[ix] if nm.startswith("hapFIRE") else pc1
            g = pd.DataFrame({"y": v, "s": s2}).groupby("s").y.mean()
            xx = pd.Series(x2, index=s2).groupby(level=0).first().loc[g.index].to_numpy()
            r, pv = pearsonr(xx, g.to_numpy())
            rows.append(dict(pos=p, est=nm, garden_r=r, garden_p=pv))
    R = pd.DataFrame(rows)
    R.to_csv(f"{OUT}/gpx6_fill_test.csv", index=False)
    pd.set_option("display.width", 200)
    print("\nGPX6 block, pc1 gradient across the 31 gardens\n")
    print(R.pivot(index="pos", columns="est", values="garden_r").round(3).to_string())
    print("\nmean over the SNPs:")
    print(R.groupby("est").agg(garden_r=("garden_r", "mean"),
                               median_p=("garden_p", "median")).round(5).to_string())
    print(f"\nwrote {OUT}/gpx6_fill_test.csv")


if __name__ == "__main__":
    main()
