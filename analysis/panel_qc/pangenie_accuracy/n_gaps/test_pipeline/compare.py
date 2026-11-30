"""Chr5 panel test: (1) base rebuild == production panel; (2) fix vs base: records, genotypes, short-read calls,
records passing the call-rate filters by class, and the FLC locus. Env: kmate."""
import numpy as np, scipy.sparse as sp, pandas as pd

K = "/global/scratch/projects/fc_moilab/tbellg/kmate"
T = "/global/scratch/users/tbellg/claude_scratch/panel_fix_chr5"
LR = set(open(f"{K}/analysis/grenenet_selection/r3_persite_gwas/results/sv_snp_ld_v2/longread_founders_78.txt").read().split())


def load(pre):
    m = np.load(f"{pre}.meta.npz", allow_pickle=True)
    M = {k: m[k] for k in m.files}
    return M, sp.load_npz(f"{pre}.var_pa.npz").tocsc(), sp.load_npz(f"{pre}.var_called.npz").tocsc()


def keys(M):
    return pd.Index([f"{p}:{r}>{a}" for p, r, a in zip(M["pos"].tolist(), M["ref"].tolist(), M["alt"].tolist())])


prod = load(f"{K}/panel/arch3/chr5/var_pa_231_arch3_chr5")
base = load(f"{T}/base/var_pa_231_arch3_chr5")
fix = load(f"{T}/fix/var_pa_231_arch3_chr5")
print("meta fields:", list(prod[0]))

# 1. reproduction
same_meta = all(np.array_equal(prod[0][k], base[0][k]) for k in prod[0] if k != "founders") and \
    np.array_equal(prod[0]["founders"], base[0]["founders"])
same_mat = (prod[1] != base[1]).nnz == 0 and (prod[2] != base[2]).nnz == 0
print(f"\n1. base rebuild vs production: records {len(prod[0]['pos']):,} vs {len(base[0]['pos']):,}; "
      f"meta identical {same_meta}; var_pa + var_called identical {same_mat}")

# 2. fix vs base
fo = base[0]["founders"].astype(str); assert np.array_equal(fo, fix[0]["founders"].astype(str))
short = np.array([f not in LR for f in fo]); assert short.sum() == 153
kb, kf = keys(base[0]), keys(fix[0])
assert kb.is_unique and kf.is_unique
common = kb.intersection(kf)
ib, if_ = kb.get_indexer(common), kf.get_indexer(common)
print(f"\n2. records: base {len(kb):,}, fix {len(kf):,}; common {len(common):,}; only in base {len(kb) - len(common):,}; "
      f"only in fix {len(kf) - len(common):,}")
# genotypes at common records: long-read rows must be identical; short-read rows identical wherever base had any short call
Pb, Cb = base[1][:, ib].tocsr(), base[2][:, ib].tocsr()
Pf, Cf = fix[1][:, if_].tocsr(), fix[2][:, if_].tocsr()
print("   long-read genotypes identical at common records:", (Pb[~short] != Pf[~short]).nnz == 0 and (Cb[~short] != Cf[~short]).nnz == 0)
nsb = np.asarray((Cb[short] > 0).sum(0)).ravel(); nsf = np.asarray((Cf[short] > 0).sum(0)).ravel()
had = nsb > 0
d_p = (Pb[short][:, had] != Pf[short][:, had]).nnz; d_c = (Cb[short][:, had] != Cf[short][:, had]).nnz
print(f"   short-read genotypes at records base already called: {d_p} var_pa cells and {d_c} called cells differ")
print(f"   common records with 0 short-read calls: base {(~had).sum():,} -> fix {(nsf == 0).sum():,}")


def summary(M, P, C, name):
    F = C.shape[0]; Cr, Pr = C.tocsr(), P.tocsr()
    n_call = np.asarray((Cr > 0).sum(0)).ravel(); n_alt = np.asarray(((Pr > 0).multiply(Cr > 0)).sum(0)).ravel()
    n_short = np.asarray((Cr[short] > 0).sum(0)).ravel()
    mac2 = np.minimum(n_alt, n_call - n_alt) >= 2
    L = np.maximum(M["ref_len"], M["alt_len"])
    cls = np.where((M["ref_len"] == 1) & (M["alt_len"] == 1), "SNP", np.where(L >= 50, "SV", "short"))
    rows = []
    for c in ("SNP", "short", "SV"):
        k = cls == c
        rows.append(dict(panel=name, cls=c, records=int(k.sum()), zero_short=int((k & (n_short == 0)).sum()),
                         short_call_rate=n_short[k].sum() / (153 * k.sum()),
                         cr50=int((k & mac2 & (n_call >= 0.5 * F)).sum()), cr90=int((k & mac2 & (n_call >= 0.9 * F)).sum()),
                         cr100=int((k & mac2 & (n_call == F)).sum())))
    return rows


S = pd.DataFrame(summary(*base, "base") + summary(*fix, "fix")).set_index(["cls", "panel"]).sort_index()
print("\n3. by class (records passing = MAC>=2 and called in >= 50% / 90% / 100% of the 231):")
print(S.to_string(float_format=lambda x: f"{x:.3f}"))

# 4. FLC (AT5G10140, Chr5:3,173,497-3,179,448) +- 10 kb
for name, (M, P, C) in (("base", base), ("fix", fix)):
    pos = M["pos"]; w = (pos >= 3_163_497) & (pos <= 3_189_448); g = (pos >= 3_173_497) & (pos <= 3_179_448)
    ns = np.asarray((C.tocsr()[short] > 0).sum(0)).ravel(); L = np.maximum(M["ref_len"], M["alt_len"])
    n_call = np.asarray((C > 0).sum(0)).ravel()
    print(f"\n4. FLC {name}: +-10 kb {w.sum()} records, {(w & (ns == 0)).sum()} with 0 short-read calls; gene body {g.sum()} "
          f"records ({(g & (L >= 50)).sum()} SVs), {(g & (ns == 0)).sum()} with 0 short-read calls; gene-body median "
          f"short-read calls {np.median(ns[g]) if g.any() else np.nan:.0f}/153, called in >=50% of 231: {(g & (n_call >= 115.5)).sum()}")
    if name == "fix":
        for i in np.flatnonzero(g & (L >= 50)):
            print(f"     SV {pos[i]} len {L[i]}: short-read called {ns[i]}/153, total called {n_call[i]}/231")
