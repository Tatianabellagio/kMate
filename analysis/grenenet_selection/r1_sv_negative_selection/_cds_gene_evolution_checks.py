#!/usr/bin/env python
"""Audit of `_cds_gene_evolution.py` (sv_cds_genes.ipynb §6; 2026-10-15): is the high piN/piS of genes with a coding SV a
property of the gene, or of the SV carriers' own copies, or of short-read genotyping? Per gene, piN / piS / piN/piS from
the SAME sites and SNPs as `_cds_gene_evolution.py` (`_coding_sites.py`), for four founder sets:
  all          the 231 founders (must reproduce cds_gene_evolution.csv)
  noncarriers  for a gene with a passing coding SV, the founders carrying the MINOR allele of any of its coding SVs are
               left out (event -> gene pairs: cds_sv_carrier_expression_pairs.csv; carriers: sv_event_carriers.npz)
  longread     the 78 founders genotyped from their own assemblies (longread_founders_78.txt)
  longread_noncarriers  both
Call-rate floor 90% and segregation within the founder set used. Then hit genes against background genes matched on
coding length and rosette expression (10 x 10 bins, 2,000 draws; hit genes in a bin without background genes are left
out of both sides); matched_median = the mean of the 2,000 matched medians, lo / hi their 2.5 / 97.5 percentiles,
p two-sided, (1 + #draws at least as extreme) / (1 + 2,000). Env: kmate (panel meta needs numpy 2); sbatch.
Writes results/sv_adaptive/cds_gene_evolution_checks.csv and _pergene.csv (piN, piS, piN/piS per gene and founder set).
"""
import os, sys
import numpy as np, pandas as pd
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import lib
import _cds_gene_evolution as GE
import _coding_sites as CS

SA = lib.SV_ADAPTIVE                     # the panel version's SV layer (KMATE_PANEL; arch3: results/sv_adaptive)
N, CALL_MIN = GE.N, GE.CALL_MIN


def main():
    _, cds, _, _ = GE.load_cds()
    GL, B, S_sites, N_sites = CS.coding_bases(cds); GI = {x: i for i, x in enumerate(GL)}
    # --- founder sets and per-gene exclusions ---------------------------------------------------------------
    Z = np.load(f"{SA}/sv_event_carriers.npz", allow_pickle=True); FOUND = Z["founder"].astype(str); assert FOUND.size == N
    Mn = sp.csr_matrix((Z["minor_data"].astype(np.float64), Z["minor_indices"], Z["minor_indptr"]), shape=tuple(Z["shape"]))
    row = pd.Series(np.arange(len(Z["key"])), index=Z["key"])
    PR = pd.read_csv(f"{SA}/cds_sv_carrier_expression_pairs.csv", usecols=["key", "gene"])
    PR = PR[PR.gene.isin(GI) & PR.key.isin(row.index)]
    EX = np.zeros((N, len(GL)), bool)                              # founder x gene: carries the minor allele of a coding SV in it
    for k_, g_ in zip(PR.key, PR.gene):
        EX[Mn[row[k_]].indices, GI[g_]] = True
    LR = set(open(f"{lib.GEA}/r3_persite_gwas/results/sv_snp_ld_v2/longread_founders_78.txt").read().split())
    lr = np.isin(FOUND, list(LR)); assert lr.sum() == 78
    SETS = {"all": (np.ones(N, bool), False), "noncarriers": (np.ones(N, bool), True),
            "longread": (lr, False), "longread_noncarriers": (lr, True)}
    acc = {s: [np.zeros(len(GL)) for _ in range(2)] for s in SETS}             # piS, piN sums
    for C in lib.CHROMS:
        base = lib.var_pa_prefix(C)
        meta = np.load(f"{base}.meta.npz", allow_pickle=True)
        ii, gi, syn, _ = CS.coding_snps(C, meta, B)
        P = (sp.load_npz(f"{base}.var_pa.npz").tocsc()[:, ii] > 0).toarray()
        Q = (sp.load_npz(f"{base}.var_called.npz").tocsc()[:, ii] > 0).toarray()
        for s, (fs, excl) in SETS.items():
            keep = fs[:, None] & (~EX[:, gi] if excl else True)                  # founders x SNPs
            c = (P & keep).sum(0); k = (Q & keep).sum(0); nk = keep.sum(0)
            ok = (k >= CALL_MIN * nk) & (c >= 1) & (c <= k - 1)
            pi = np.where(ok, 2 * c * (k - c) / np.maximum(k * (k - 1.0), 1), 0)
            np.add.at(acc[s][0], gi[syn], pi[syn]); np.add.at(acc[s][1], gi[~syn], pi[~syn])
        print(f"[{C}] coding SNPs {ii.size:,}", flush=True)
    out = pd.DataFrame({"gene": GL})
    for s in SETS:
        out[f"piS_{s}"] = acc[s][0] / np.where(S_sites > 0, S_sites, np.nan)
        out[f"piN_{s}"] = acc[s][1] / np.where(N_sites > 0, N_sites, np.nan)
        out[f"pnps_{s}"] = out[f"piN_{s}"] / out[f"piS_{s}"].where(out[f"piS_{s}"] > 0)
    return out


def compare(out):
    ref = pd.read_csv(f"{SA}/cds_gene_evolution.csv").set_index("gene").reindex(out.gene)
    assert np.allclose(out.pnps_all.to_numpy(), ref.pnps.to_numpy(), equal_nan=True, rtol=1e-6), "'all' does not reproduce cds_gene_evolution.csv"
    gt = pd.read_csv(f"{SA}/cds_sv_genes.csv", usecols=["gene", "n_events", "cds_len"])
    ex = pd.read_csv(f"{SA}/cds_sv_gene_expression_noncarriers.csv", usecols=["gene", "mean_noncarrier_founders", "mean_all_founders"])
    d = out.merge(gt, on="gene").merge(ex, on="gene"); d["hit"] = d.n_events > 0
    d["expr"] = np.where(d.hit, d.mean_noncarrier_founders, d.mean_all_founders); d = d[d.expr.notna()]
    d["lb"] = pd.qcut(d.cds_len.rank(method="first"), 10, labels=False); d["eb"] = pd.qcut(d.expr.rank(method="first"), 10, labels=False)
    rng = np.random.default_rng(1); rows = []
    for s in ("all", "noncarriers", "longread", "longread_noncarriers"):
        x = d[d[f"pnps_{s}"].notna()]; key = x.lb.astype(str) + "_" + x.eb.astype(str)
        for meas in ("piN", "piS", "pnps"):
            v = x[f"{meas}_{s}"]; bg = v[~x.hit].groupby(key[~x.hit]).apply(np.asarray).to_dict(); hk = key[x.hit].value_counts()
            hk = hk[hk.index.isin(list(bg))]                                     # hit genes with matched background genes
            null = np.array([np.median(np.concatenate([rng.choice(bg[k], n) for k, n in hk.items()])) for _ in range(2000)])
            o = np.median(v[x.hit & key.isin(hk.index)])
            rows.append(dict(founders=s, measure=meas, n_hit=int(hk.sum()), hit_median=o, matched_median=null.mean(),
                             lo=np.percentile(null, 2.5), hi=np.percentile(null, 97.5), ratio=o / null.mean(),
                             p=min(1, 2 * min(1 + (null >= o).sum(), 1 + (null <= o).sum()) / (1 + null.size))))
    R = pd.DataFrame(rows); R.to_csv(f"{SA}/cds_gene_evolution_checks.csv", index=False)
    print(R.round(4).to_string(index=False))


if __name__ == "__main__":
    o = main(); o.to_csv(f"{SA}/cds_gene_evolution_checks_pergene.csv", index=False); compare(o)
