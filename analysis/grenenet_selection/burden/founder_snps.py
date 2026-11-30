#!/usr/bin/env python
"""The two SNP inputs of the burden models, from the arch3 panel: each founder's coding SNP burden and the kinship matrix.

coding SNP burden  per founder, the number of coding SNPs at which it carries the minor allele. SNPs (REF and ALT of one
                   base) called in at least 90% of the 231 founders with at least two carriers of the minor allele (among
                   the called founders; ties -> the non-Col-0 allele), located in CDS by the SV models' location rule
                   (`_sv_sfs_context.py`; a SNP by its own base). One record per panel SNP: at a multiallelic site (2% of
                   positions) each ALT record is counted separately.
kinship            the genomic relationship matrix Z Z' / m of a random 2% of the SNPs called in at least 90% of the
                   founders with 5 to 226 non-Col-0 carriers (seed 0, drawn per chromosome); genotypes are non-Col-0
                   presence, missing calls set to the SNP mean, each SNP standardised.
The kinship equals what the reported fits used (`archive_burden/r1_sv_negative_selection/_sv_burden_build.py`;
asserted). The coding SNP burden did too until the 2026-10-19 TE-derived gene rule changed the CDS layer; the change is
printed.

Writes results/founder_snps.csv (founder, snp_cds) and results/kinship.csv (231 x 231, founder ids), in lib.BURDEN_RESULTS
(results/ for arch3, results_arch3v2/ with KMATE_PANEL=arch3v2, which reads that panel and skips the legacy checks).
Env: kmate. Compute node (~40 GB). Usage: python founder_snps.py
"""
import os, sys
import numpy as np, pandas as pd, scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__)); R1 = f"{os.path.dirname(HERE)}/r1_sv_negative_selection"
sys.path.insert(0, R1); sys.path.insert(0, os.path.dirname(HERE))
import lib
import _sv_sfs_context as sc
SA = lib.SV_ADAPTIVE                     # the panel version's SV layer (KMATE_PANEL; arch3 -> results/sv_adaptive)
CALL_MIN, MIN_MINOR, KIN_FRAC, KIN_MIN_CARRIERS, SEED = 0.9, 2, 0.02, 5, 0


def main():
    founders = pd.read_csv(f"{SA}/sv_origin_partition_founders.csv", dtype={"founder": str}).founder.to_numpy()
    N = founders.size; IV = sc.layers(); rng = np.random.default_rng(SEED)
    snp_cds, G = np.zeros(N), []
    for C in lib.CHROMS:
        base = lib.var_pa_prefix(C)
        meta = np.load(f"{base}.meta.npz", allow_pickle=True); assert (meta["founders"].astype(str) == founders).all()
        cols = np.flatnonzero((meta["ref_len"] == 1) & (meta["alt_len"] == 1)); pos = meta["pos"][cols].astype(np.int64)
        vp = sp.load_npz(f"{base}.var_pa.npz").tocsc(); vc = sp.load_npz(f"{base}.var_called.npz").tocsc()
        P = (vp[:, cols] > 0).astype(np.float64).tocsc(); Q = (vc[:, cols] > 0).astype(np.float64).tocsc()
        assert (P - Q).max() <= 0, "a founder carries an allele where it is not called"
        c, k = np.asarray(P.sum(0)).ravel(), np.asarray(Q.sum(0)).ravel()
        minor_nonref = c <= k / 2
        A = P @ sp.diags(minor_nonref.astype(float)) + (Q - P) @ sp.diags((~minor_nonref).astype(float))   # minor-allele carriers
        cds = sc.context(IV, np.full(cols.size, C, dtype=object), pos, pos) == sc.CTX.index("CDS")
        keep = (k >= CALL_MIN * N) & (np.minimum(c, k - c) >= MIN_MINOR) & cds
        snp_cds += np.asarray(A[:, np.flatnonzero(keep)].sum(1)).ravel()
        kk = np.flatnonzero((k >= CALL_MIN * N) & (c >= KIN_MIN_CARRIERS) & (c <= N - KIN_MIN_CARRIERS))
        kk = kk[rng.random(kk.size) < KIN_FRAC]
        g = P[:, kk].toarray().astype(np.float32); g[Q[:, kk].toarray() == 0] = np.nan; G.append(g)
        print(f"[{C}] {int(keep.sum()):,} coding SNPs, {kk.size:,} kinship SNPs", flush=True)
    G = np.hstack(G); mu, sd = np.nanmean(G, 0), np.nanstd(G, 0)
    Z = (np.where(np.isnan(G), mu, G) - mu) / sd; K = Z @ Z.T / Z.shape[1]

    if lib.PANEL == "arch3":                              # legacy reproduction checks: arch3-only reference files
        old = pd.read_csv(f"{SA}/founder_burden_event_minor.csv", usecols=["founder", "snp_all_CDS_all"], dtype={"founder": str})
        assert (old.founder.to_numpy() == founders).all()
        d = snp_cds - old.snp_all_CDS_all.to_numpy()          # 2026-10-19: the TE-derived gene rule (428 -> 214 genes) moved the CDS
        print(f"coding SNP burden vs the 2026-10-17 fits: mean {snp_cds.mean():.1f} vs {old.snp_all_CDS_all.mean():.1f}, "
              f"per-founder change {d.min():+.0f} to {d.max():+.0f}, r = {np.corrcoef(snp_cds, old.snp_all_CDS_all)[0, 1]:.6f}")
        K_old = pd.read_csv(f"{SA}/onestage_all/kinship.csv", index_col=0).to_numpy()
        assert np.allclose(K, K_old, rtol=0, atol=1e-6), f"kinship differs from the reported fits' (max {np.abs(K - K_old).max():.2e})"
        print(f"kinship ({Z.shape[1]:,} SNPs) equals the reported fits' input")
    else:
        print(f"panel {lib.PANEL}: legacy arch3 reproduction checks (coding SNP burden, kinship) skipped")
    os.makedirs(lib.BURDEN_RESULTS, exist_ok=True)
    pd.DataFrame(dict(founder=founders, snp_cds=snp_cds.astype(int))).to_csv(f"{lib.BURDEN_RESULTS}/founder_snps.csv", index=False)
    pd.DataFrame(K, index=pd.Index(founders, name="founder"), columns=founders).to_csv(f"{lib.BURDEN_RESULTS}/kinship.csv")


if __name__ == "__main__":
    main()
