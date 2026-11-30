#!/usr/bin/env python
"""Which accession does each assembly actually match? (fast assembly-side identity check)

For every assembly founder of the production panel, its assembly genotypes (cactus side of
merged_231) are compared with EVERY accession of the GrENE-Net phase-1 panel on a random
sample of shared SNPs (matched on position and both alleles). A correctly labelled assembly
matches its own accession far better than any other; a swapped one matches a different
accession, which this names. Same question as identity_check.py, computed from the
panel_vs_grenenet.py inputs so it runs in minutes.

Out: assembly_identity.csv (one row per assembly founder: self discordance, best other
     accession, its discordance, rank of self) and assembly_identity_matrix.csv.gz
env: kmate. Compute node, ~10 min, ~30 GB.
"""
import json
import os
import sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from loo_qc_stages_grenenet import load_grenenet          # noqa: E402
from panel_vs_grenenet import new_snps, query, ARCH3, P   # noqa: E402

N_SAMPLE = 200_000
rng = np.random.default_rng(0)


def main():
    fam, A1, A2, GN, key = load_grenenet()
    samples = query(["-l", f"{ARCH3}/chr1/merged_231_chr1_final.vcf.gz"]).split()
    cactus = set(json.load(open(f"{P}/data/founder_split_cactus_pg.json"))["cactus"]) - {"5772", "9947"}
    ci = np.array([i for i, s in enumerate(samples) if s in cactus])
    A_parts, G_parts = [], []
    for c in range(1, 6):
        pos, ref, alt, G = new_snps(c)
        rows = np.array([key[f"Chr{c}"].get(p, -1) for p in pos])
        a1, a2 = np.where(rows >= 0, A1[rows], ""), np.where(rows >= 0, A2[rows], "")
        fwd = (rows >= 0) & (a1 == alt) & (a2 == ref); rev = (rows >= 0) & (a1 == ref) & (a2 == alt)
        idx = np.where(fwd | rev)[0]
        A_parts.append((G[idx][:, ci], rows[idx], fwd[idx]))
        print(f"Chr{c}: {len(idx):,} shared SNPs", flush=True)
    A = np.concatenate([a for a, _, _ in A_parts]); R = np.concatenate([r for _, r, _ in A_parts])
    F = np.concatenate([f for _, _, f in A_parts])
    take = rng.choice(len(R), min(N_SAMPLE, len(R)), replace=False)
    A, R, F = A[take], R[take], F[take]                           # assembly carrier 0/1, -1 missing
    d1 = GN[R].astype(np.int16)                                    # A1 dose, all 231 accessions
    alt = np.where(F[:, None], d1, 2 - d1); alt[d1 < 0] = -1
    Gc = np.where(alt == 2, 1, np.where(alt == 0, 0, -1))          # hom calls only (het -> missing)
    names = np.array(samples)[ci]
    M = np.full((len(ci), len(fam)), np.nan)
    for i in range(len(ci)):
        a = A[:, i]
        ok = (a >= 0)[:, None] & (Gc >= 0)
        either = ok & ((a[:, None] == 1) | (Gc == 1))              # nRD: sites where either is ALT
        M[i] = ((either & (a[:, None] != Gc)).sum(0) / np.maximum(either.sum(0), 1))
    D = pd.DataFrame(M, index=names, columns=fam)
    D.to_csv(f"{HERE}/assembly_identity_matrix.csv.gz")
    out = []
    for nm in names:
        v = D.loc[nm]; s = v.get(nm, np.nan); o = v.drop(labels=[nm], errors="ignore")
        out.append(dict(founder=nm, self_nRD=s, best_other=o.idxmin(), best_other_nRD=o.min(),
                        rank_of_self=int((v < s).sum()) + 1, ratio=o.min() / s if s else np.nan))
    R_ = pd.DataFrame(out).sort_values("ratio")
    R_.to_csv(f"{HERE}/assembly_identity.csv", index=False)
    pd.set_option("display.width", 200)
    print(R_.head(15).round(4).to_string(index=False))


if __name__ == "__main__":
    main()
