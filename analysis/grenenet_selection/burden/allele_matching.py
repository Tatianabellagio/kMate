#!/usr/bin/env python
"""Fig. 2E's excess under a finer ancestry matching (supplementary figure `burden_allele_matching/`).

Two matchings of the same per-allele excess (`allele_change.py`, same function):
  bins        Fig. 2E: deciles of logit p0 x terciles of carrier climate x terciles of carrier kinship PC1 and of PC2
  neighbours  for every SV allele its K nearest SNPs on logit p0, carrier climate and the carriers' mean scores on the top
              NPC kinship PCs (each standardised on the SNP baseline; Euclidean), excluding SNPs on the same chromosome
              within EXCL bp (linked SNPs share the SV's carriers)
Balance: the class mean of every matching feature against its matched SNPs under each matching, and the mean carrier
overlap (Jaccard of minor-allele carrier founders) between an SV and its matched SNPs. An allele's pool frequency is its
carriers' summed frequency, so a matching that reaches the same founders cancels the excess by construction: read the
neighbours result together with the overlap.

Writes results/allele_matching.csv (cls, method, group, temperature, generation, n_gardens, estimate, lo, hi; the bins rows
are allele_change.csv's, checked) and results/allele_matching_balance.csv.
Env: basic. Compute node (~40 GB: the panel SNP matrices). Usage: python allele_matching.py   (after allele_change.py)
"""
import os, sys
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(HERE))
import lib
import allele_change as AC

NPC, K, EXCL = 10, 100, 100_000
BINS, NEIGHBOURS = "bins, kinship PC1-2", f"{K} nearest unlinked SNPs, kinship PC1-{NPC}"


def kinship_pcs(founders):
    """top NPC kinship PCs scaled by sqrt(eigenvalue), sign = largest loading positive (as `_sv_garden_af.py`)"""
    KIN = pd.read_csv(f"{lib.BURDEN_RESULTS}/kinship.csv", index_col=0, dtype={"founder": str})
    KIN.index = KIN.index.astype(str); KIN.columns = KIN.columns.astype(str)
    ev, vec = np.linalg.eigh(KIN.loc[founders, founders].to_numpy(np.float64)); o = np.argsort(ev)[::-1][:NPC]
    pcs = vec[:, o] * np.sqrt(np.maximum(ev[o], 0)); pcs *= np.sign(pcs[np.abs(pcs).argmax(0), np.arange(NPC)])
    print(f"top {NPC} kinship PCs: {100 * ev[o].sum() / ev[ev > 0].sum():.1f}% of the kinship variance "
          f"(PC1-2 {100 * ev[o[:2]].sum() / ev[ev > 0].sum():.1f}%)", flush=True)
    return pcs


def snp_carriers(X):
    """baseline SNPs x founders, minor-allele carriers (af_store rows -> panel columns, as `_sv_garden_af.py`), and the
    SNPs' chromosome and position"""
    srow, mnr = X.snp.row.to_numpy(), X.snp.minor_nonref.to_numpy(bool)
    IS = np.load(f"{lib.AF_STORE}/index_snp.npz"); sch_all = IS["chrom"].astype("U5"); spos_all = IS["pos"].astype(np.int64)
    blocks, off = [], 0
    for C in lib.CHROMS:
        base = lib.var_pa_prefix(C)
        meta = np.load(f"{base}.meta.npz", allow_pickle=True)
        cols = np.where((meta["ref_len"] == 1) & (meta["alt_len"] == 1))[0]; nC = int((sch_all == C).sum()); assert cols.size == nC
        sel = np.where((srow >= off) & (srow < off + nC))[0]
        vp = sp.load_npz(f"{base}.var_pa.npz").tocsc(); vc = sp.load_npz(f"{base}.var_called.npz").tocsc()
        P = (vp[:, cols[srow[sel] - off]] > 0).astype(np.float64); Q = (vc[:, cols[srow[sel] - off]] > 0).astype(np.float64)
        A = (P @ sp.diags(mnr[sel].astype(float)) + (Q - P) @ sp.diags((~mnr[sel]).astype(float))).T.tocsr()
        blocks.append((sel, A)); off += nC; print(f"[{C}] {sel.size:,} baseline SNPs", flush=True)
    order = np.concatenate([s for s, _ in blocks])
    return sp.vstack([A for _, A in blocks]).tocsr()[np.argsort(order)], sch_all[srow], spos_all[srow]


def main():
    X = AC.load(); D = X.D
    CZ = np.load(f"{AC.SA}/sv_event_carriers.npz", allow_pickle=True); founders = CZ["founder"].astype(str)
    pcs = kinship_pcs(founders)
    b1f = pd.read_csv(f"{AC.SA}/sv_origin_partition_founders.csv", dtype={"founder": str}).set_index("founder").bio1.loc[founders].to_numpy(float)
    Mn = sp.csr_matrix((CZ["minor_data"].astype(np.float64), CZ["minor_indices"], CZ["minor_indptr"]), shape=tuple(CZ["shape"]))
    Msv = Mn[pd.Series(np.arange(len(CZ["key"])), index=CZ["key"]).loc[D.key].to_numpy()]
    nsv = np.asarray(Msv.sum(1)).ravel(); svpc = np.asarray(Msv @ pcs) / nsv[:, None]
    assert np.allclose(np.asarray(Msv @ b1f).ravel() / nsv, D.b1m, atol=1e-3), "SV carrier climate differs from the allele table"
    assert np.allclose(svpc[:, :2], D[["pc1", "pc2"]].to_numpy(), atol=1e-3), "SV carrier PCs differ from the allele table"
    CAT = pd.read_csv(f"{AC.SA}/sv_event_catalog.csv", usecols=["key", "chrom", "pos"]).set_index("key").loc[D.key]
    svch, svpos = CAT.chrom.astype(str).to_numpy(), CAT.pos.to_numpy(np.int64)
    Msnp, snch, snpos = snp_carriers(X)
    nsn = np.asarray(Msnp.sum(1)).ravel(); snpc = np.asarray(Msnp @ pcs) / nsn[:, None]
    assert np.allclose(np.asarray(Msnp @ b1f).ravel() / nsn, X.snp.b1m, atol=1e-3), "SNP carrier climate differs from the baseline file"
    assert np.allclose(snpc[:, :2], X.snp[["pc1", "pc2"]].to_numpy(), atol=1e-3), "SNP carrier PCs differ from the baseline file"

    RAW = np.c_[X.snp.lp0, X.snp.b1m, snpc]; RV = np.c_[D.lp0, D.b1m, svpc]
    mu, sd = RAW.mean(0), RAW.std(0); tree = cKDTree((RAW - mu) / sd); FV = (RV - mu) / sd
    fnames = ["logit p0", "carrier climate"] + [f"PC{i + 1}" for i in range(NPC)]

    def neighbours(idx):
        """[len(idx), K] SNP indices: nearest in feature space, unlinked (other chromosome or > EXCL bp away)"""
        NB = np.empty((idx.size, K), int)
        for j, i in enumerate(idx):
            q = 4 * K
            while True:
                nn = np.atleast_1d(tree.query(FV[i], k=q)[1])
                ok = nn[(snch[nn] != svch[i]) | (np.abs(snpos[nn] - svpos[i]) > EXCL)]
                if ok.size >= K: NB[j] = ok[:K]; break
                q *= 2
        return NB

    jaccard = lambda i, J: (lambda x: x / (nsv[i] + nsn[J] - x))(np.asarray(Msnp[J] @ Msv[i].T.toarray()).ravel())
    main_panel = pd.read_csv(f"{lib.BURDEN_RESULTS}/allele_change.csv")
    rows, bal = [], []
    for name in AC.CLASSES:
        m = AC.class_mask(X, name); idx = np.flatnonzero(m)
        cr, cs = AC.bins(X, m); by_bin = pd.Series(np.arange(cs.size)).groupby(cs).apply(np.asarray).to_dict()
        jb = np.array([jaccard(i, by_bin[b]).mean() if b in by_bin else np.nan for i, b in zip(idx, cr)])
        fb = np.vstack([RAW[by_bin[b]].mean(0) if b in by_bin else np.full(RAW.shape[1], np.nan) for b in cr])
        NB = neighbours(idx); jn = np.array([jaccard(i, NB[j]).mean() for j, i in enumerate(idx)])
        G = sp.csr_matrix((np.ones(NB.size), NB.ravel(), np.arange(0, NB.size + 1, K)), shape=(idx.size, len(X.snp)))
        traj, _, n_gardens = AC.excess(X, m, np.ones(idx.size, bool), np.arange(idx.size), G)
        rows += [dict(r, method=NEIGHBOURS) for r in AC.table(X, name, traj, n_gardens)]
        bal += [dict(cls=name, feature=fn, sv_class=RV[idx, f].mean(), **{BINS: np.nanmean(fb[:, f]), NEIGHBOURS: RAW[NB, f].mean()},
                     all_snps=RAW[:, f].mean()) for f, fn in enumerate(fnames)]
        bal.append(dict(cls=name, feature="carrier overlap (Jaccard)", sv_class=np.nan, **{BINS: np.nanmean(jb), NEIGHBOURS: jn.mean()},
                        all_snps=np.nan))
        print(f"{name}: {idx.size} SVs; carrier Jaccard bins {np.nanmean(jb):.3f}, neighbours {jn.mean():.3f}", flush=True)
    R = pd.concat([main_panel.assign(method=BINS), pd.DataFrame(rows)], ignore_index=True)
    R.to_csv(f"{lib.BURDEN_RESULTS}/allele_matching.csv", index=False)
    BL = pd.DataFrame(bal); BL.to_csv(f"{lib.BURDEN_RESULTS}/allele_matching_balance.csv", index=False)
    # against the supplement as reported before the 2026-10-17 flank fix of the catalogue
    # (`archive_burden/r1_sv_negative_selection/_sv_matched_excess.py` -> sv_matched_excess.csv)
    if lib.PANEL == "arch3":                              # legacy reproduction check: arch3-only reference file
        old = pd.read_csv(f"{AC.SA}/sv_matched_excess.csv"); old = old[old.method == NEIGHBOURS]
        new = R[R.method == NEIGHBOURS].merge(old, on=["cls", "group", "generation"], suffixes=("", "_old"))
        assert len(new) == len(old) == len(rows)
        print("largest change of the neighbours rows from the reported supplement (percentage points): "
              + ", ".join(f"{c} {100 * (new[c] - new[f'{c}_old']).abs().max():.2f}" for c in ("estimate", "lo", "hi")))
    else:
        print(f"panel {lib.PANEL}: legacy comparison with sv_matched_excess.csv (arch3) skipped")
    g3 = R[R.generation == 3].copy(); g3["v"] = g3.apply(lambda x: f"{100 * x.estimate:+.1f} ({100 * x.lo:+.1f}, {100 * x.hi:+.1f})", axis=1)
    pd.set_option("display.width", 220)
    print(g3.pivot_table(index=["cls", "method"], columns="temperature", values="v", aggfunc="first").to_string())


if __name__ == "__main__":
    main()
