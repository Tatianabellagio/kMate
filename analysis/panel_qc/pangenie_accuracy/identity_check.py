#!/usr/bin/env python
"""Which founders can we be certain the assembly and the short reads are the same ecotype?

The leave-one-out accuracy check scores PanGenie's short-read calls against a founder's
long-read assembly. That comparison is only meaningful where both come from the same
material. Five founders score badly, and it is tempting to read that as "the assembly is
mislabelled" -- but PanGenie genotyped 1001 Genomes ENA reads and the GrENE-Net panel is
built from the same resequencing, so "agrees with GrENE-Net, disagrees with the assembly"
shows only that the two SOURCES disagree, not which one is right.

This settles identity instead of assuming it. For each of the 78 assembly founders, the
assembly's genotypes are compared against EVERY accession in the GrENE-Net panel:

  self        concordance with the accession the assembly is labelled as
  best        the accession it actually matches best, and by how much
  margin      self - (best concordance among OTHER accessions)

A. thaliana accessions share most of their genome, so the off-diagonal is high in absolute
terms; what identifies a sample is the MARGIN over it. A true pair sits far above every
other accession. A swap shows a negative margin and names its partner. Anything in between
is unresolved and should simply be left out of quality assessments.

Out: identity_check.csv (one row per assembly founder) and identity_matrix.csv.gz.

env: kmate. Compute node.
"""
from __future__ import annotations
import os
import sys
import numpy as np
import pandas as pd
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "analysis",
                                                "grenenet_selection")))
PROJ = "/global/scratch/projects/fc_moilab/tbellg/kmate"
sys.path.insert(0, f"{PROJ}/analysis/grenenet_selection")
import lib                                                        # noqa: E402

Z = "/global/scratch/projects/fc_moilab/projects/grenenet-phase1/zenodo/greneNet_final_v1.1"
N_SNP = 40000            # sampled genome-wide; identity saturates long before this
MIN_CALLED = 40          # of the sampled SNPs, how many the assembly must call


def main() -> None:
    fam = pd.read_csv(Z + ".fam", sep=r"\s+", header=None)[0].astype(str).to_numpy()
    bim = pd.read_csv(Z + ".bim", sep="\t", header=None,
                      names=["chr", "id", "cm", "pos", "a1", "a2"])
    bim["row"] = np.arange(len(bim))
    f78 = [l.strip() for l in open(f"{HERE}/../f78_ids.txt")] \
        if os.path.exists(f"{HERE}/../f78_ids.txt") else None

    rng = np.random.default_rng(0)
    rows_geno, keep_rows, keep_alt = [], [], []
    meta_by_chr = {}
    for c in range(1, 6):
        base = f"{PROJ}/panel/arch3/chr{c}/var_pa_231_arch3_chr{c}"
        m = np.load(f"{base}.meta.npz", allow_pickle=True)
        meta_by_chr[c] = m
    founders = meta_by_chr[1]["founders"].astype(str)
    if f78 is None:
        f78 = list(founders)
    mask78 = np.isin(founders, f78)
    print(f"{mask78.sum()} assembly founders, {len(fam)} accessions in the GrENE-Net panel")

    A_parts, G_parts = [], []
    for c in range(1, 6):
        m = meta_by_chr[c]
        prl, pal, ppos = m["ref_len"].astype(int), m["alt_len"].astype(int), m["pos"]
        issnp = (prl == 1) & (pal == 1)
        b = bim[bim["chr"] == c].drop_duplicates("pos").set_index("pos")
        cand = np.where(issnp & np.isin(ppos, b.index.values))[0]
        take = rng.choice(cand, min(N_SNP // 5, len(cand)), replace=False)
        take = np.sort(take)
        base = f"{PROJ}/panel/arch3/chr{c}/var_pa_231_arch3_chr{c}"
        vp = sp.load_npz(f"{base}.var_pa.npz").tocsc()[:, take]
        vc = sp.load_npz(f"{base}.var_called.npz").tocsc()[:, take]
        A = np.asarray((vp > 0).todense()).astype(np.int8)          # 231 x k, alt carrier
        Ac = np.asarray((vc > 0).todense())                         # called mask
        A = np.where(Ac, A, -1)[mask78]                             # assembly side only
        alts = np.array([str(m["alt"][t]) for t in take])
        rr = b.loc[ppos[take]]
        N = len(fam); nb = (N + 3) // 4
        LUT = np.array([[{0: 2, 1: -1, 2: 1, 3: 0}[(x >> (2 * k)) & 3] for k in range(4)]
                        for x in range(256)], dtype=np.int8)
        G = np.empty((len(take), N), dtype=np.int8)
        with open(Z + ".bed", "rb") as fh:
            fh.read(3)
            for i, r in enumerate(rr.itertuples()):
                fh.seek(3 + int(r.row) * nb)
                g = LUT[np.frombuffer(fh.read(nb), dtype=np.uint8)].ravel()[:N]
                if r.a1 == alts[i]:
                    G[i] = np.where(g < 0, -1, (g > 0).astype(np.int8))
                elif r.a2 == alts[i]:
                    G[i] = np.where(g < 0, -1, (g == 0).astype(np.int8))
                else:
                    G[i] = -1
        A_parts.append(A); G_parts.append(G.T)
        print(f"  Chr{c}: {len(take)} SNPs", flush=True)
    A = np.concatenate(A_parts, axis=1)          # 78 x K, -1 = uncalled
    G = np.concatenate(G_parts, axis=1)          # 231 x K, -1 = missing
    print(f"total {A.shape[1]:,} SNPs")

    names78 = founders[mask78]
    M = np.full((len(names78), len(fam)), np.nan)
    for i in range(len(names78)):
        a = A[i]
        for j in range(len(fam)):
            g = G[j]
            ok = (a >= 0) & (g >= 0)
            if ok.sum() >= MIN_CALLED:
                M[i, j] = float((a[ok] == g[ok]).mean())
    D = pd.DataFrame(M, index=names78, columns=fam)
    D.to_csv(f"{HERE}/identity_matrix.csv.gz")

    out = []
    for i, nm in enumerate(names78):
        v = D.loc[nm]
        self_c = v.get(nm, np.nan)
        others = v.drop(labels=[nm], errors="ignore")
        best_other = others.idxmax(); best_other_c = others.max()
        out.append(dict(founder=nm, self=self_c, best_other=best_other,
                        best_other_conc=best_other_c, margin=self_c - best_other_c,
                        rank_of_self=int((v > self_c).sum()) + 1))
    R = pd.DataFrame(out).sort_values("margin")
    R.to_csv(f"{HERE}/identity_check.csv", index=False)
    pd.set_option("display.width", 200)
    print("\nlowest margins (self-concordance minus the best OTHER accession)\n")
    print(R.head(12).round(4).to_string(index=False))
    print(f"\nmargin: median {R.margin.median():.4f}, "
          f"min {R.margin.min():.4f}, n<=0: {(R.margin <= 0).sum()}")
    print(f"self-concordance: median {R['self'].median():.4f}; "
          f"best-other: median {R.best_other_conc.median():.4f}")
    print(f"\nfounders whose assembly does NOT match its own label best: "
          f"{sorted(R.loc[R.margin <= 0, 'founder'])}")
    print(f"wrote {HERE}/identity_check.csv")


if __name__ == "__main__":
    main()
