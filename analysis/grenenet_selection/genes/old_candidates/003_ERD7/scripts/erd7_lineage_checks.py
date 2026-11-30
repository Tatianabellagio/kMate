#!/usr/bin/env python
"""ERD7 (AT2G17840) promoter insertion, Chr2:7,758,344 (+1,307 bp, Truvari event unit 904695): is the climate signal the
insertion's, or the lineage's? The 21 carriers come from cold, continental, dry homes (median bio1 3.8 vs 9.5 C, bio6
-17 vs -2 C), and the event frequency in a pool is just the summed frequency of those 21 founders, so a home-climate
(local adaptation) effect of the whole lineage would produce the same GEA signal. ERD7's own script; nothing shared edited.

1  MATCHED NON-CARRIERS. Founder fitness per garden (burden/results/fitness.csv: y = log((p_ij + e) / (p_i0 + e)), kMate
   founder frequencies, the burden models' table). Each carrier is matched to its K = 3 nearest called non-carriers in
   standardised home climate (bio1, bio4, bio6, bio12; lib.founder_climate) and ancestry (PC1-3 of the burden kinship
   matrix), with replacement. Per garden: mean y of carriers minus mean y of their matches (and minus all non-carriers,
   for contrast). Overall test: permutation within matched sets (the carrier swapped with a random member of its set,
   10,000 draws). Also: does the per-garden carrier-minus-matched difference track garden bio4 (the GEA axis)?
   Robustness: per-garden OLS y ~ carrier + home climate + PC1-3 over all called founders.
2  PER-GARDEN SELECTION COEFFICIENTS of the event's minor allele (the insertion), with the estimators of
   selection_coef/selcoef.py (per-generation s, CI by resampling plots), imported from selection_coef/run_selcoef.py.
3  LINKED VARIANTS. For every rival in rivals.csv (records within 25 kb at >= 85% of the insertion's garden-change |r|),
   founder genotypes from the arch3 panel VCF: how many insertion carriers / non-carriers carry its ALT, and r2 with the
   insertion. Records are matched on (pos, ref_len, alt_len); ambiguous keys are reported, not guessed.

Writes 003_ERD7/lineage_checks/{matched_sets,garden_diff,selcoef,linked_variants}.csv and summary.txt.
Env kmate; sbatch (reads gen matrices).
"""
import os, sys, json
import numpy as np, pandas as pd, pysam
from scipy.stats import pearsonr, spearmanr, wilcoxon

HERE = os.path.dirname(os.path.abspath(__file__)); FOLD = os.path.dirname(HERE)
OUT = f"{FOLD}/lineage_checks"; os.makedirs(OUT, exist_ok=True)
GS = "/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection"
SC_DIR = os.path.join(os.path.dirname(FOLD), "selection_coef")
for p in (SC_DIR, GS):
    if p not in sys.path: sys.path.insert(0, p)
import lib                                                       # noqa: E402
import run_selcoef as RS                                          # noqa: E402  (pools, site_estimates; read-only)

CHROM, POS, UNIT = "Chr2", 7758344, 904695
K, NPERM, SEED = 3, 10000, 1
VCF = f"{lib.PROJ}/panel/arch3/chr2/merged_231_chr2_final.vcf.gz"
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)

# ---- carriers of the event (alt alleles 1,300-1,320 bp at the site; the 9 member records)
vf = pysam.VariantFile(VCF)
car, called = set(), set()
for r in vf.fetch(CHROM, POS - 1, POS + 1):
    if r.pos != POS or len(r.ref) != 1: continue
    for ai, a in enumerate(r.alts, 1):
        if 1300 <= len(a) - 1 <= 1320:
            for s in vf.header.samples:
                gt = (r.samples[s].get("GT") or (None,))[0]
                if gt is not None: called.add(s)
                if gt == ai: car.add(s)
say(f"event carriers {len(car)}, called {len(called)} of {len(vf.header.samples)}")
assert len(car) == 21, "carrier count differs from the audit (21)"

# ---- founder covariates: home climate + ancestry PCs
F = lib.founder_climate(); F.index = F.index.astype(str)
KIN = pd.read_csv(f"{GS}/burden/results/kinship.csv", index_col=0); KIN.index = KIN.index.astype(str); KIN.columns = KIN.columns.astype(str)
w, v = np.linalg.eigh(KIN.values); o = np.argsort(w)[::-1]
PCS = pd.DataFrame(v[:, o[:3]], index=KIN.index, columns=["PC1", "PC2", "PC3"])
COV = ["bio1", "bio4", "bio6", "bio12", "PC1", "PC2", "PC3"]
X = F[["bio1", "bio4", "bio6", "bio12"]].join(PCS, how="inner")
X = X.loc[X.index.isin(called)]
X["carrier"] = X.index.isin(car)
Z = (X[COV] - X[COV].mean()) / X[COV].std()
say(f"founders with climate, ancestry and a call: {len(X)} ({X.carrier.sum()} carriers)")

# ---- 1. matched sets
cz, nz = Z[X.carrier], Z[~X.carrier]
sets = {}
for c in cz.index:
    d = np.sqrt(((nz - cz.loc[c]) ** 2).sum(1))
    sets[c] = list(d.nsmallest(K).index)
M = pd.DataFrame([(c, m, i) for c, ms in sets.items() for i, m in enumerate(ms)], columns=["carrier", "match", "rank"])
M.to_csv(f"{OUT}/matched_sets.csv", index=False)
mt = sorted(set(M.match))
bal = pd.DataFrame({"carriers": X.loc[X.carrier, COV].median(), "matched": X.loc[mt, COV].median(),
                    "all_noncarriers": X.loc[~X.carrier, COV].median()})
say("balance (medians):\n" + bal.round(3).to_string())

FIT = pd.read_csv(f"{GS}/burden/results/fitness.csv", dtype={"founder": str})
Y = FIT.pivot(index="founder", columns="garden", values="y")
G = lib.garden_climate()
gardens = [g for g in Y.columns if g in G.index]
rows = []
for g in gardens:
    y = Y[g]
    dc = np.mean([y[c] - y[sets[c]].mean() for c in sets])
    rows.append(dict(garden=g, bio4=G.loc[g, "bio4"], bio6=G.loc[g, "bio6"], bio1=G.loc[g, "bio1"],
                     carriers=y[list(sets)].mean(), matched=np.mean([y[sets[c]].mean() for c in sets]),
                     all_noncarriers=y[X.index[~X.carrier]].mean(), diff_matched=dc,
                     diff_all=y[list(sets)].mean() - y[X.index[~X.carrier]].mean()))
D = pd.DataFrame(rows)
# per-garden OLS with covariates over all called founders
for i, g in enumerate(gardens):
    d = X.join(Y[g].rename("y"), how="inner").dropna(subset=["y"])
    A = np.column_stack([np.ones(len(d)), d.carrier.astype(float), Z.loc[d.index, COV].values])
    beta, *_ = np.linalg.lstsq(A, d.y.values, rcond=None)
    res = d.y.values - A @ beta; s2 = res @ res / (len(d) - A.shape[1])
    se = np.sqrt(s2 * np.linalg.inv(A.T @ A)[1, 1])
    D.loc[i, "ols_carrier"] = beta[1]; D.loc[i, "ols_se"] = se
D.to_csv(f"{OUT}/garden_diff.csv", index=False)

def overall(sets_, Yv):
    return np.mean([np.nanmean([Yv[g][c] - Yv[g][sets_[c]].mean() for c in sets_]) for g in gardens])
obs = overall(sets, Y)
rng = np.random.default_rng(SEED); null = np.empty(NPERM)
for b in range(NPERM):
    s_ = {}
    for c, ms in sets.items():                              # swap the carrier with a random member of its set
        grp = [c] + ms; pick = grp[rng.integers(len(grp))]
        s_[pick] = [x for x in grp if x != pick]
    null[b] = overall(s_, Y)
p_perm = (1 + np.sum(np.abs(null) >= abs(obs))) / (1 + NPERM)
say(f"\n1. MATCHED NON-CARRIERS (K={K}, climate + ancestry)")
say(f"  mean over gardens: carriers - all non-carriers {D.diff_all.mean():+.3f};  carriers - matched {D.diff_matched.mean():+.3f}"
    f"  (permutation within sets p = {p_perm:.3g}, {NPERM} draws)")
say(f"  gardens where carriers beat their matches: {(D.diff_matched > 0).sum()} / {len(D)};  Wilcoxon p = {wilcoxon(D.diff_matched).pvalue:.3g}")
for col in ("diff_all", "diff_matched", "ols_carrier"):
    say(f"  {col:13s} vs garden bio4: pearson {pearsonr(D.bio4, D[col])[0]:+.2f} (p={pearsonr(D.bio4, D[col])[1]:.2g}), "
        f"spearman {spearmanr(D.bio4, D[col])[0]:+.2f} (p={spearmanr(D.bio4, D[col])[1]:.2g});  vs bio6 spearman {spearmanr(D.bio6, D[col])[0]:+.2f}")
say(f"  OLS carrier effect (covariates: home bio1/4/6/12 + PC1-3), mean over gardens {D.ols_carrier.mean():+.3f}; "
    f"gardens with |t| > 2: {(np.abs(D.ols_carrier / D.ols_se) > 2).sum()} / {len(D)}")

# ---- 2. per-garden selection coefficients of the insertion (minor allele)
c = json.load(open(f"{FOLD}/candidate.json"))
cfg = {k: c[k] for k in ("chrom", "pos", "ref_len", "alt_len", "store_row", "unit", "sym", "label_short", "axis")}; cfg["minor"] = True
assert int(cfg["unit"]) == UNIT
P, p0 = RS.pools(cfg)
S = pd.DataFrame([RS.site_estimates(P, p0, int(s)) for s in sorted(P.site.unique())])
S = S.join(G[["bio4", "bio6", "bio1"]], on="site")
S.to_csv(f"{OUT}/selcoef.csv", index=False)
T = S.dropna(subset=["pergen_s"])
say(f"\n2. SELECTION COEFFICIENTS (per generation, minor allele = insertion, p0 {p0:.3f})")
say(f"  CI excludes 0: s > 0 in {(T.pergen_lo > 0).sum()}, s < 0 in {(T.pergen_hi < 0).sum()} of {len(T)} gardens;  median s {T.pergen_s.median():+.2f}")
say(f"  s vs bio4: pearson {pearsonr(T.bio4, T.pergen_s)[0]:+.2f}, spearman {spearmanr(T.bio4, T.pergen_s)[0]:+.2f} (p={spearmanr(T.bio4, T.pergen_s)[1]:.2g})")
say("  " + T.sort_values("bio4")[["site", "bio4", "n_pools", "pergen_s", "pergen_lo", "pergen_hi"]].round(3).to_string(index=False).replace("\n", "\n  "))

# ---- 3. linked variants
R = pd.read_csv(f"{FOLD}/rivals.csv")
ins = np.array([s in car for s in vf.header.samples])
cl = np.array([s in called for s in vf.header.samples])
out = []
for _, rv in R.iterrows():
    recs = [r for r in vf.fetch(CHROM, int(rv.pos) - 1, int(rv.pos)) if r.pos == int(rv.pos)
            and len(r.ref) == int(rv.ref_len) and any(len(a) == int(rv.alt_len) for a in r.alts)]
    pairs = [(r, ai) for r in recs for ai, a in enumerate(r.alts, 1) if len(a) == int(rv.alt_len)]
    row = dict(rv); row["n_records"] = len(pairs)
    if len(pairs) == 1:
        r, ai = pairs[0]
        g = np.array([(x.get("GT") or (None,))[0] for x in r.samples.values()], dtype=object)
        ok = cl & np.array([x is not None for x in g]); alt = np.array([x == ai for x in g])
        a, b = ins[ok].astype(float), alt[ok].astype(float)
        row.update(car_alt=int((ins & alt & ok).sum()), car_called=int((ins & ok).sum()),
                   non_alt=int((~ins & alt & ok).sum()), non_called=int((~ins & ok).sum()),
                   r2=float(np.corrcoef(a, b)[0, 1] ** 2) if a.std() > 0 and b.std() > 0 else np.nan)
    out.append(row)
L = pd.DataFrame(out); L.to_csv(f"{OUT}/linked_variants.csv", index=False)
say(f"\n3. LINKED VARIANTS ({len(L)} rivals; {int((L.n_records != 1).sum())} not resolvable to one record)")
pc = L[(L.protein_changing == True) | (L.feature.astype(str).str.contains("CDS"))]
say("  protein-changing rivals:\n  " + pc.sort_values("r", ascending=False)[["kind", "pos", "ref_len", "alt_len", "r", "feature", "effect",
    "car_alt", "car_called", "non_alt", "non_called", "r2"]].round(3).to_string(index=False).replace("\n", "\n  "))
say("  top-|r| rivals:\n  " + L.reindex(L.r.abs().sort_values(ascending=False).index).head(8)[["kind", "pos", "r", "feature",
    "car_alt", "car_called", "non_alt", "non_called", "r2"]].round(3).to_string(index=False).replace("\n", "\n  "))
open(f"{OUT}/summary.txt", "w").write("\n".join(LOG) + "\n")
say(f"\nwrote {OUT}/")
