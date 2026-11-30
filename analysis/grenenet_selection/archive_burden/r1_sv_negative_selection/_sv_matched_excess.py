#!/usr/bin/env python
"""Fig. 2E's per-SV excess frequency change over matched SNPs, and its sensitivity to how finely ancestry is matched
(the data of the supplement `burden_allele_matching/`; 2026-10-15). Two matchings of the same per-SV excess:
  bins       Fig. 2E itself (`_sv_te_common.py` code_traj `sv_excess`): deciles of logit p0 x terciles of carrier climate x
             terciles of carrier kinship PC1 and of PC2 (PCs 1-2 hold 9.8% of the kinship variance)
  neighbours for every SV allele its K nearest SNPs on logit p0, carrier climate and the carriers' mean scores on the top
             NPC kinship PCs (each standardised on the SNP baseline; Euclidean), EXCLUDING SNPs on the same chromosome
             within EXCL bp (linked SNPs share the SV's carriers)
  excess     per plot e_i = (p_i - p0_i) / p0_i - sum_matched (p - p0) / sum_matched p0; class = unweighted mean of e_i;
             plots -> garden mean -> temperature-group mean; 300 bootstrap resamples of the class's alleles
  balance    class mean of every feature against its matched SNPs under each matching, and the mean carrier overlap
             (Jaccard of minor-allele carrier founders) between an SV and its matched SNPs. Frequency change is a property
             of the carrier founders (an allele's pool frequency is its carriers' summed frequency), so a matching that
             reaches the same founders cancels the excess by construction: read the neighbours result with the overlap.
Writes results/sv_adaptive/sv_matched_excess.csv (cls, method, group, label, generation, estimate, lo, hi) and
sv_matched_excess_balance.csv. Env: basic; run as one sbatch job (README, `burden_allele_matching/`).
"""
import os, sys
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy.spatial import cKDTree

H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); sys.path.insert(0, os.path.dirname(H))
import lib
G = f"{H}/results/sv_adaptive"
from _sv_te_common import code_traj
NPC, K, EXCL, B = int(os.environ.get("NPC", 10)), int(os.environ.get("KNN", 100)), int(os.environ.get("EXCL", 100_000)), 300

D = pd.read_csv(f"{G}/sv_allele_change.csv"); Z_ = np.load(f"{G}/sv_allele_change_gardens.npz", allow_pickle=True)
assert (Z_["key"] == D.key.to_numpy()).all()
BIO = Z_["bio1"].astype(float); D["TE"] = D.te.astype(bool)
exec(code_traj)          # P0g, GENS, POOL, SPOOL, SP0, SLP0, SB1, SPC, keep, AG, GRP6, GL6, snp_bins, sv_excess

# ---- kinship PCs (the convention of `_sv_garden_af.py`: scaled by sqrt(eigenvalue), sign = largest loading positive) ----
CZ = np.load(f"{G}/sv_event_carriers.npz", allow_pickle=True); FOUND = CZ["founder"].astype(str)
KIN = pd.read_csv(f"{G}/onestage_all/kinship.csv", index_col=0, dtype={"founder": str})
KIN.index = KIN.index.astype(str); KIN.columns = KIN.columns.astype(str); KIN = KIN.loc[FOUND, FOUND].to_numpy(np.float64)
ev, vec = np.linalg.eigh(KIN); o = np.argsort(ev)[::-1][:NPC]
PCS = vec[:, o] * np.sqrt(np.maximum(ev[o], 0)); PCS *= np.sign(PCS[np.abs(PCS).argmax(0), np.arange(NPC)])
print(f"top {NPC} kinship PCs: {100 * ev[o].sum() / ev[ev > 0].sum():.1f}% of the kinship variance "
      f"(PC1-2 {100 * ev[o[:2]].sum() / ev[ev > 0].sum():.1f}%)", flush=True)
B1F = pd.read_csv(f"{G}/sv_origin_partition_founders.csv", dtype={"founder": str}).set_index("founder").bio1.loc[FOUND].to_numpy(float)

# ---- SV minor-allele carriers (events x founders) in D's order ----
Mn = sp.csr_matrix((CZ["minor_data"].astype(np.float64), CZ["minor_indices"], CZ["minor_indptr"]), shape=tuple(CZ["shape"]))
row_of = pd.Series(np.arange(len(CZ["key"])), index=CZ["key"]); Msv = Mn[row_of.loc[D.key].to_numpy()]
nsv = np.asarray(Msv.sum(1)).ravel(); svpc = np.asarray(Msv @ PCS) / nsv[:, None]
assert np.allclose(np.asarray(Msv @ B1F).ravel() / nsv, D.b1m, atol=1e-3), "SV carrier climate differs from the allele table"
assert np.allclose(svpc[:, :2], D[["pc1", "pc2"]].to_numpy(), atol=1e-3), "SV carrier PCs differ from the allele table"
CAT = pd.read_csv(f"{G}/sv_event_catalog.csv", usecols=["key", "chrom", "pos"]).set_index("key").loc[D.key]
svch, svpos = CAT.chrom.astype(str).to_numpy(), CAT.pos.to_numpy(np.int64)

# ---- SNP minor-allele carriers for the baseline SNPs (af_store rows -> panel columns, as `_sv_garden_af.py`) ----
srow = AG["snp_row"][keep]; mnr = AG["snp_minor_nonref"][keep].astype(bool)
IS = np.load(f"{lib.AF_STORE}/index_snp.npz"); sch_all = IS["chrom"].astype("U5"); spos_all = IS["pos"].astype(np.int64)
snch, snpos = sch_all[srow], spos_all[srow]
blocks, off = [], 0
for C in lib.CHROMS:
    base = f"{lib.PROJ}/panel/arch3/{C.lower()}/var_pa_231_arch3_{C.lower()}"
    meta = np.load(f"{base}.meta.npz", allow_pickle=True); rl = meta["ref_len"]; al = meta["alt_len"]
    cols = np.where((rl == 1) & (al == 1))[0]; nC = int((sch_all == C).sum()); assert cols.size == nC
    sel = np.where((srow >= off) & (srow < off + nC))[0]
    vp = sp.load_npz(f"{base}.var_pa.npz").tocsc(); vc = sp.load_npz(f"{base}.var_called.npz").tocsc()
    P = (vp[:, cols[srow[sel] - off]] > 0).astype(np.float64); Q = (vc[:, cols[srow[sel] - off]] > 0).astype(np.float64)
    A = (P @ sp.diags(mnr[sel].astype(float)) + (Q - P) @ sp.diags((~mnr[sel]).astype(float))).T.tocsr()   # SNPs x founders
    blocks.append((sel, A)); off += nC; print(f"[{C}] {sel.size:,} baseline SNPs", flush=True)
order = np.concatenate([s for s, _ in blocks])
Msnp = sp.vstack([A for _, A in blocks]).tocsr()[np.argsort(order)]
nsn = np.asarray(Msnp.sum(1)).ravel(); snpc = np.asarray(Msnp @ PCS) / nsn[:, None]
assert np.allclose(np.asarray(Msnp @ B1F).ravel() / nsn, SB1, atol=1e-3), "SNP carrier climate differs from the baseline file"
assert np.allclose(snpc[:, :2], SPC[:, :2], atol=1e-3), "SNP carrier PCs differ from the baseline file"

# ---- features, standardised on the SNP baseline ----
FS = np.c_[SLP0, SB1, snpc]; FV = np.c_[D.lp0.to_numpy(), D.b1m.to_numpy(), svpc]
mu, sd = FS.mean(0), FS.std(0); FS, FV = (FS - mu) / sd, (FV - mu) / sd
FNAMES = ["logit p0", "carrier climate"] + [f"PC{i + 1}" for i in range(NPC)]
TREE = cKDTree(FS)

CLS = {"TE · CDS": (D["context"] == "CDS") & D.TE, "non-TE · CDS": (D["context"] == "CDS") & ~D.TE,
       "TE · intergenic": (D["context"] == "intergenic") & D.TE, "non-TE · intergenic": (D["context"] == "intergenic") & ~D.TE}


def neighbours(idx):
    """[len(idx), K] SNP indices: nearest in feature space, unlinked (other chromosome or > EXCL bp away)."""
    NB = np.empty((idx.size, K), int); q = 4 * K
    for j, i in enumerate(idx):
        while True:
            _, nn = TREE.query(FV[i], k=q); nn = np.atleast_1d(nn)
            ok = nn[(snch[nn] != svch[i]) | (np.abs(snpos[nn] - svpos[i]) > EXCL)]
            if ok.size >= K: NB[j] = ok[:K]; break
            q *= 2
    return NB


MB = "bins, kinship PC1-2"; MN = f"{K} nearest unlinked SNPs, kinship PC1-{NPC}"
RAW = np.c_[SLP0, SB1, snpc]; RV = np.c_[D.lp0.to_numpy(), D.b1m.to_numpy(), svpc]


def jaccard(i, J):
    """carrier Jaccard between SV allele i and each SNP in J"""
    inter = np.asarray(Msnp[J] @ Msv[i].T.toarray()).ravel(); return inter / (nsv[i] + nsn[J] - inter)


rows, bal = [], []
for nm, m in CLS.items():
    m = m.to_numpy(); idx = np.where(m)[0]; p0 = P0g[idx]
    # -- bins (Fig. 2E) --
    TB, _, cover = sv_excess(m, B, 0)
    cr, cs = snp_bins(m); byb = pd.Series(np.arange(cs.size)).groupby(cs).apply(np.asarray).to_dict()
    jb = np.array([jaccard(i, byb[b]).mean() if b in byb else np.nan for i, b in zip(idx, cr)])
    fb = np.vstack([RAW[byb[b]].mean(0) if b in byb else np.full(RAW.shape[1], np.nan) for b in cr])
    # -- neighbours --
    NB = neighbours(idx); jn = np.array([jaccard(i, NB[j]).mean() for j, i in enumerate(idx)])
    u, inv = np.unique(NB, return_inverse=True); inv = inv.reshape(NB.shape)
    Nm = sp.csr_matrix((np.ones(NB.size), inv.ravel(), np.arange(0, NB.size + 1, K)), shape=(idx.size, u.size))
    r = np.random.default_rng(0)
    C = np.vstack([np.ones(idx.size)] + [np.bincount(r.integers(0, idx.size, idx.size), minlength=idx.size) for _ in range(B)])
    TN = np.full((B + 1, 6, len(GENS) + 1), np.nan); TN[:, :, 0] = 0
    for gi, g in enumerate(GENS):
        X, st, _ = POOL[g]; X = X[:, idx]; ok = np.isfinite(X)
        S = SPOOL[g][:, u].astype(np.float64); sok = np.isfinite(S); sp0 = SP0[u]
        rn = (Nm @ np.where(sok, S - sp0, 0).T).T / (Nm @ (sok * sp0).T).T                     # pools x SVs
        e = np.where(ok, (np.where(ok, X, 0) - p0) / p0 - rn, 0)
        gm = pd.DataFrame((e @ C.T) / (ok @ C.T)).groupby(st).mean()
        for q in range(6):
            s_ = [x for x in gm.index if GRP6[x] == q]
            if s_: TN[:, q, gi + 1] = gm.loc[s_].mean(0).to_numpy()
    for meth, T_ in ((MB, TB), (MN, TN)):
        lo, hi = np.nanpercentile(T_[1:], [2.5, 97.5], axis=0)
        for q in range(6):
            for t in range(len(GENS) + 1):
                rows.append(dict(cls=nm, method=meth, group=q, label=GL6[q], generation=t, estimate=T_[0, q, t], lo=lo[q, t], hi=hi[q, t]))
    for f, fn in enumerate(FNAMES):
        bal.append(dict(cls=nm, feature=fn, sv_class=RV[idx, f].mean(), **{MB: np.nanmean(fb[:, f]), MN: RAW[NB, f].mean()},
                        all_snps=RAW[:, f].mean()))
    bal.append(dict(cls=nm, feature="carrier overlap (Jaccard)", sv_class=np.nan, **{MB: np.nanmean(jb), MN: jn.mean()}, all_snps=np.nan))
    print(f"{nm}: {idx.size} SVs ({100 * cover:.1f}% in bins with SNPs); carrier Jaccard bins {np.nanmean(jb):.3f}, "
          f"neighbours {jn.mean():.3f}", flush=True)

R = pd.DataFrame(rows); R.to_csv(f"{G}/sv_matched_excess.csv", index=False)
BL = pd.DataFrame(bal); BL.to_csv(f"{G}/sv_matched_excess_balance.csv", index=False)
pd.set_option("display.width", 220)
g3 = R[R.generation == 3].copy(); g3["v"] = g3.apply(lambda x: f"{100 * x.estimate:+.1f} ({100 * x.lo:+.1f}, {100 * x.hi:+.1f})", axis=1)
print(g3.pivot_table(index=["cls", "method"], columns="label", values="v", aggfunc="first").to_string())
print(BL.round(3).to_string())
