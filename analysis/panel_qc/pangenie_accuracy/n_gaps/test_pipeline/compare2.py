"""Chr5 test 2 (transfer fix + PanGenie re-genotyped with N alleles masked, Chr5-only index) against production (= base)
and test 1 (transfer fix only). Env: kmate."""
import numpy as np, scipy.sparse as sp, pandas as pd

K = "/global/scratch/projects/fc_moilab/tbellg/kmate"
S = "/global/scratch/users/tbellg/claude_scratch"
LR = set(open(f"{K}/analysis/grenenet_selection/r3_persite_gwas/results/sv_snp_ld_v2/longread_founders_78.txt").read().split())


def load(pre):
    m = np.load(f"{pre}.meta.npz", allow_pickle=True)
    return {k: m[k] for k in m.files}, sp.load_npz(f"{pre}.var_pa.npz").tocsc(), sp.load_npz(f"{pre}.var_called.npz").tocsc()


def keys(M):
    return pd.Index([f"{p}:{r}>{a}" for p, r, a in zip(M["pos"].tolist(), M["ref"].tolist(), M["alt"].tolist())])


P = {"production": load(f"{K}/panel/arch3/chr5/var_pa_231_arch3_chr5"),
     "test1 (transfer fix)": load(f"{S}/panel_fix_chr5/fix/var_pa_231_arch3_chr5"),
     "test2 (+ PanGenie N-mask)": load(f"{S}/panel_fix2_chr5/fix2/var_pa_231_arch3_chr5")}
fo = P["production"][0]["founders"].astype(str)
assert all(np.array_equal(fo, v[0]["founders"].astype(str)) for v in P.values())
short = np.array([f not in LR for f in fo]); assert short.sum() == 153

# 1. records and genotype agreement, test2 vs test1
(M1, P1, C1), (M2, P2, C2) = P["test1 (transfer fix)"], P["test2 (+ PanGenie N-mask)"]
k1, k2 = keys(M1), keys(M2); common = k1.intersection(k2)
i1, i2 = k1.get_indexer(common), k2.get_indexer(common)
print(f"1. records: test1 {len(k1):,}, test2 {len(k2):,}; common {len(common):,}; only test1 {len(k1) - len(common):,}; "
      f"only test2 {len(k2) - len(common):,}")
a1, a2 = P1[:, i1].tocsr(), P2[:, i2].tocsr(); c1, c2 = C1[:, i1].tocsr(), C2[:, i2].tocsr()
print("   long-read genotypes identical at common records:", (a1[~short] != a2[~short]).nnz == 0 and (c1[~short] != c2[~short]).nnz == 0)
both = (c1[short] > 0).multiply(c2[short] > 0)
agree = ((a1[short] > 0) == (a2[short] > 0)).multiply(both).sum() if both.nnz else 0
print(f"   short-read cells called in both: {both.nnz:,}; same genotype: {int(agree):,} ({agree / max(both.nnz, 1):.4%}) "
      f"<- Chr5-only vs genome-wide PanGenie index")
n1 = int((c1[short] > 0).sum()); n2 = int((c2[short] > 0).sum())
print(f"   short-read called cells at common records: test1 {n1:,}, test2 {n2:,}")


def summary(M, Pm, C, name):
    F = C.shape[0]; Cr, Pr = C.tocsr(), Pm.tocsr()
    n_call = np.asarray((Cr > 0).sum(0)).ravel(); n_alt = np.asarray(((Pr > 0).multiply(Cr > 0)).sum(0)).ravel()
    n_short = np.asarray((Cr[short] > 0).sum(0)).ravel()
    mac2 = np.minimum(n_alt, n_call - n_alt) >= 2
    L = np.maximum(M["ref_len"], M["alt_len"])
    cls = np.where((M["ref_len"] == 1) & (M["alt_len"] == 1), "SNP", np.where(L >= 50, "SV", "short"))
    return [dict(panel=name, cls=c, records=int((cls == c).sum()), zero_short=int(((cls == c) & (n_short == 0)).sum()),
                 short_call_rate=n_short[cls == c].sum() / (153 * (cls == c).sum()),
                 cr50=int(((cls == c) & mac2 & (n_call >= 0.5 * F)).sum()), cr90=int(((cls == c) & mac2 & (n_call >= 0.9 * F)).sum()),
                 cr100=int(((cls == c) & mac2 & (n_call == F)).sum())) for c in ("SNP", "short", "SV")]


T = pd.DataFrame([r for n, v in P.items() for r in summary(*v, n)])
T["panel"] = pd.Categorical(T.panel, list(P)); T = T.set_index(["cls", "panel"]).sort_index()
print("\n2. by class (records passing = MAC>=2 and called in >= 50% / 90% / 100% of the 231):")
print(T.to_string(float_format=lambda x: f"{x:.3f}"))

# 3. FLC (AT5G10140, Chr5:3,173,497-3,179,448) and +-10 kb
print("\n3. FLC")
for name, (M, Pm, C) in P.items():
    pos = M["pos"]; Cr = C.tocsr(); ns = np.asarray((Cr[short] > 0).sum(0)).ravel(); n_call = np.asarray((Cr > 0).sum(0)).ravel()
    w = (pos >= 3_163_497) & (pos <= 3_189_448); g = (pos >= 3_173_497) & (pos <= 3_179_448)
    L = np.maximum(M["ref_len"], M["alt_len"])
    print(f"   {name}: +-10 kb {w.sum()} records, 0 short-read calls {(w & (ns == 0)).sum()}; gene body {g.sum()} records "
          f"({(g & (L >= 50)).sum()} SVs): 0 short-read calls {(g & (ns == 0)).sum()}, median short-read called "
          f"{np.median(ns[g]):.0f}/153, records called in >=50% of 231: {(g & (n_call >= 115.5)).sum()}, in >=90%: {(g & (n_call >= 207.9)).sum()}")
M, Pm, C = P["test2 (+ PanGenie N-mask)"]
pos = M["pos"]; Cr, Pr = C.tocsr(), Pm.tocsr(); L = np.maximum(M["ref_len"], M["alt_len"])
ns = np.asarray((Cr[short] > 0).sum(0)).ravel(); n_call = np.asarray((Cr > 0).sum(0)).ravel()
alt_s = np.asarray(((Pr[short] > 0).multiply(Cr[short] > 0)).sum(0)).ravel()
alt_l = np.asarray(((Pr[~short] > 0).multiply(Cr[~short] > 0)).sum(0)).ravel()
print("   test2 FLC gene-body SVs: pos, length, short-read called/153 (carriers), long-read called/78 (carriers)")
for i in np.flatnonzero((pos >= 3_173_497) & (pos <= 3_179_448) & (L >= 50)):
    print(f"     {pos[i]:>9} {L[i]:>6}  {ns[i]:>3} ({alt_s[i]:>3})  {n_call[i] - ns[i]:>2} ({alt_l[i]:>2})")
