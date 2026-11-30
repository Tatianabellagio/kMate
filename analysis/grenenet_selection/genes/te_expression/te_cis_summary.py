#!/usr/bin/env python
"""Summary of te_cis_expression_pairs.csv, printed only: effects by TE status and location, against the unlinked-gene control; adjusted
for location, size, frequency, kind and expression level with SEs clustered by gene; TE superfamilies; climate hits vs the rest.
env: kmate."""
import os, sys
import numpy as np, pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
HERE = os.path.dirname(os.path.abspath(__file__))
R = pd.read_csv(f"{HERE}/results/te_cis_expression_pairs.csv", low_memory=False)
n0 = len(R); R = R[R.p.notna()].copy(); print(f"pairs {n0}, with a fit {len(R)}, events {R.unit.nunique()}, genes {R.gene.nunique()}, hit pairs {int(R.hit.sum())}")

# a deletion that removes exon bases of its own gene loses reads there, which looks like an expression effect: dropped, as CDS events are
G = os.path.abspath(os.path.join(HERE, "..", "..")); sys.path.insert(0, G)
import lib
g = pd.read_csv(lib.TAIR10_GENES_TE, sep="\t", header=None, comment="#", usecols=[0, 2, 3, 4, 8], names=["chrom", "feat", "start", "end", "attr"])
g = g[g.feat == "exon"].assign(gene=lambda d: d.attr.str.extract(r"Parent=([^;,]+)")[0].str.replace(r"\.\d+$", "", regex=True))
EX = {k: (d.start.to_numpy(), d.end.to_numpy()) for k, d in g.groupby("gene")}
F = pd.read_csv(f"{lib.SV_ADAPTIVE}/sv_event_catalog.csv", usecols=["key", "flank_left", "flank_right"]).set_index("key")
R["fl"], R["fr"] = R.key.map(F.flank_left), R.key.map(F.flank_right); assert R.fl.notna().all() and R.fr.notna().all()
def exon_deleted(r):
    if r.kind != "del" or r.gene not in EX: return False
    s, e = EX[r.gene]; return bool(((s <= r.fr - 1) & (e >= r.fl + 1)).any())
bad = np.array([exon_deleted(r) for r in R.itertuples()])
print(f"deletions removing exon bases of their gene, dropped {int(bad.sum())} (TE {int((bad & R.te.to_numpy()).sum())}, hits {int((bad & R.hit.to_numpy()).sum())}); left by location {R[bad]['loc'].value_counts().to_dict()}")
R = R[~bad].copy()
R["q"] = multipletests(R.p, method="fdr_bh")[1]
R["sig"] = (R.p < 0.05).astype(int); R["sig3"] = (R.p < 1e-3).astype(int); R["te_i"] = R.te.astype(int); R["hit_i"] = R.hit.astype(int)
R["lsize"] = np.log10(R.size_bp.astype(float)); R["minor"] = R[["n_with", "n_without"]].min(axis=1) / (R.n_with + R.n_without)
pd.set_option("display.width", 200, "display.max_columns", 40, "display.max_rows", 200)


def tab(g):
    s = g[g.p < 0.05]; c = g[g.ctl_p.notna()]
    return pd.Series(dict(n=len(g), genes=g.gene.nunique(), sig05=(g.p < .05).mean(), ctl05=(c.ctl_p < .05).mean(), sig001=(g.p < 1e-3).mean(), ctl001=(c.ctl_p < 1e-3).mean(),
                          q05=(g.q < .05).sum(), mean_beta=g.beta.mean(), ctl_mean_beta=c.ctl_beta.mean(), median_abs_beta=g.beta.abs().median(), down_of_sig=(s.beta < 0).mean() if len(s) else np.nan))


print("\n== all, by TE status (te False vs True)"); print(R.groupby("te").apply(tab, include_groups=False).round(3))
print("\n== by location and TE status"); print(R.groupby(["loc", "te"]).apply(tab, include_groups=False).round(3))
print("\n== by kind and TE status: insertions and deletions are separate evidence; beta is always with minus without the segment"); print(R.groupby(["kind", "te"]).apply(tab, include_groups=False).round(3))
print("\n== content classes"); print(R.groupby("cls").apply(tab, include_groups=False).round(3))


def fit(formula, y):
    d = R.assign(g=R.gene.astype("category").cat.codes)
    m = smf.logit(formula, d).fit(disp=0, cov_type="cluster", cov_kwds=dict(groups=d.g)) if y == "logit" else smf.ols(formula, d).fit(cov_type="cluster", cov_kwds=dict(groups=d.g))
    return pd.DataFrame(dict(coef=m.params, se=m.bse, p=m.pvalues)).round(4)


cov = "te_i + C(loc) + C(kind) + lsize + minor + mean_expr"
print("\n== adjusted: has an expression effect (p < 0.05)"); print(fit(f"sig ~ {cov}", "logit"))
print("\n== adjusted: direction, beta"); print(fit(f"beta ~ {cov}", "ols"))
print("\n== adjusted: size of effect, |beta|"); print(smf.ols(f"np.abs(beta) ~ {cov}", R).fit(cov_type="cluster", cov_kwds=dict(groups=R.gene.astype('category').cat.codes)).summary2().tables[1].iloc[:, [0, 1, 3]].round(4))

print("\n== TE superfamilies (TE events only, at least 30 pairs)")
S = R[R.te].groupby("te_superfamily").filter(lambda g: len(g) >= 30)
print(S.groupby("te_superfamily").apply(tab, include_groups=False).sort_values("n", ascending=False).round(3))

print("\n== climate hits vs the rest"); print(R.groupby(["hit", "te"]).apply(tab, include_groups=False).round(3))
print("\n== adjusted: is a hit more likely to have an expression effect, and does it differ for TEs?"); print(fit(f"sig ~ hit_i * te_i + C(loc) + C(kind) + lsize + minor + mean_expr", "logit"))
print("\n== control check: same model on the unlinked gene"); Rc = R[R.ctl_p.notna()].assign(sc=lambda d: (d.ctl_p < .05).astype(int), g=lambda d: d.gene.astype("category").cat.codes)
m = smf.logit("sc ~ hit_i * te_i + C(loc) + C(kind) + lsize + minor + mean_expr", Rc).fit(disp=0, cov_type="cluster", cov_kwds=dict(groups=Rc.g)); print(pd.DataFrame(dict(coef=m.params, se=m.bse, p=m.pvalues)).round(4))

print("\n== TE-content hits with an expression effect (p < 0.05), strongest first")
H = R[R.hit & R.te & (R.p < .05)].sort_values("p")
print(H[["gene", "chrom", "pos", "kind", "size_bp", "loc", "te_superfamily", "te_family", "n_with", "n_without", "mean_expr", "beta", "p", "q", "ctl_p", "hit_axes"]].round(4).to_string(index=False))
print("\n== non-TE hits with an expression effect, strongest 15")
H = R[R.hit & ~R.te & (R.p < .05)].sort_values("p").head(15)
print(H[["gene", "chrom", "pos", "kind", "size_bp", "loc", "cls", "n_with", "n_without", "mean_expr", "beta", "p", "q", "ctl_p", "hit_axes"]].round(4).to_string(index=False))
