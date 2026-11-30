#!/usr/bin/env python
"""Within the GEA's top climate-associated regions, do SVs carry more of the signal than their share of the variants?

The question (defense chapter 3, positive selection, "a selection coefficient that accounts for linkage"). Linked
variants share one signal, so counting SV hits against SNP hits counts the same locus many times over. Here every
region is allowed ONE causal variant (Wakefield 2009 approximate Bayes factors; Maller et al. 2012 single-causal
fine-mapping), SNPs, short indels and SV events compete for it on equal prior terms, and the posterior mass each class
takes is set against the share of the region's variants it makes up. Fold > 1 = the class wins more of the signal than
its numbers predict.

Variants (per axis, the panel's tile_cr50 scans, lib.GEA_TILE, raw LFMM p, 30 gardens; NOT corrected for inflation,
by project decision): SNP records, short-indel records, SV events (lfmm_sv_gen9_*: one row per Truvari event).
z^2 = chi2_1 quantile of p.
Regions: all classes pooled and ranked by p; leads picked greedily >= 2*HALF apart; region = lead +-HALF (variant start
position); TOP regions per axis (subsets 25 / 50 / 100 reported).
PIP: single causal variant per region, equal prior per variant, log ABF_j = 0.5 log(1-r) + r z_j^2 / 2 with
r = W / (V + W) the share of the effect-size variance that is prior (R_GRID, 0.95 main); PIP_j = ABF_j / sum ABF.
Per class: observed = sum over regions of the class PIP; expected = sum over regions of (class variants / region
variants); fold = observed / expected; 95% CI by bootstrap over regions (NBOOT). Also: the class of each region's lead.

Known bias (stated with the result): SV frequencies are noisier (worse founder calling, sv-panel-support asymmetry),
which shrinks SV z, so SVs are disadvantaged under equal true effects; an SV in perfect LD with SNPs only takes 1/k of
the mass it shares with them (the data cannot split it).

Outputs (lib.CONV_RESULTS/sv_vs_snp_positive/): finemap_regions.csv (per region x r: variant counts, PIP per class,
lead class / p), finemap_summary.csv (per axis x r x top x class: observed, expected, fold, CI; lead counts).
Panel: KMATE_PANEL (lib). env: kmate. Compute node, batch (sbatch _submit_sv_vs_snp_positive.sh).
"""
import os, sys
import numpy as np, pandas as pd
from scipy.stats import chi2
from scipy.special import logsumexp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))
import lib                                                       # noqa: E402

TILE = lib.GEA_TILE
OUT = f"{lib.CONV_RESULTS}/sv_vs_snp_positive"
AXES = ["pc1", "pc2", "pc3"]
CLASSES = {"snp": "snp", "indel": "smallindel", "sv": "sv"}
TOP, HALF = 100, 25_000
SUBSETS = (25, 50, 100)
R_GRID = (0.5, 0.95, 0.99)
NBOOT, SEED = 2000, 20261112


def load(ax):
    out = []
    for c, f in CLASSES.items():
        d = pd.read_csv(f"{TILE}/lfmm_{f}_gen9_{ax}.csv", usecols=["chrom", "pos", "MAF", "pval"])
        out.append(d.dropna(subset=["pval"]).assign(cls=c))
    d = pd.concat(out, ignore_index=True)
    d["z2"] = chi2.isf(d.pval.clip(lower=1e-300).to_numpy(), 1)
    return d


def regions(d):
    picked = []
    for r in d.nsmallest(200_000, "pval").itertuples():
        if all(not (r.chrom == q.chrom and abs(r.pos - q.pos) < 2 * HALF) for q in picked):
            picked.append(r)
        if len(picked) == TOP:
            break
    return picked


def main():
    os.makedirs(OUT, exist_ok=True)
    rng = np.random.default_rng(SEED)
    reg_rows = []
    for ax in AXES:
        d = load(ax)
        n_all = d.cls.value_counts()
        print(f"{ax}: " + ", ".join(f"{c} {n_all.get(c, 0)}" for c in CLASSES), flush=True)
        by_chr = {C: g.sort_values("pos") for C, g in d.groupby("chrom")}
        for k, lead in enumerate(regions(d), 1):
            g = by_chr[lead.chrom]
            p = g.pos.to_numpy()
            w = g.iloc[np.searchsorted(p, lead.pos - HALF, "left"):np.searchsorted(p, lead.pos + HALF, "right")]
            cls = w.cls.to_numpy(); z2 = w.z2.to_numpy()
            base = dict(axis=ax, rank=k, chrom=lead.chrom, lead_pos=int(lead.pos), lead_cls=lead.cls,
                        lead_nlp=-np.log10(max(lead.pval, 1e-300)), n_var=len(w),
                        lead_is_min=bool(w.pval.min() >= lead.pval),
                        **{f"n_{c}": int((cls == c).sum()) for c in CLASSES})
            for r in R_GRID:
                la = 0.5 * np.log(1 - r) + r * z2 / 2
                pip = np.exp(la - logsumexp(la))
                reg_rows.append(dict(base, r=r, **{f"pip_{c}": float(pip[cls == c].sum()) for c in CLASSES},
                                     top_pip=float(pip.max()), top_pip_cls=cls[np.argmax(pip)]))
    R = pd.DataFrame(reg_rows)
    R.to_csv(f"{OUT}/finemap_regions.csv", index=False)

    rows = []
    for (ax, r), g0 in R.groupby(["axis", "r"]):
        for top in SUBSETS:
            g = g0[g0["rank"] <= top].reset_index(drop=True)
            share = {c: (g[f"n_{c}"] / g.n_var).to_numpy() for c in CLASSES}
            pipc = {c: g[f"pip_{c}"].to_numpy() for c in CLASSES}
            B = rng.integers(0, len(g), size=(NBOOT, len(g)))
            for c in CLASSES:
                obs, exp = pipc[c].sum(), share[c].sum()
                bf = pipc[c][B].sum(1) / share[c][B].sum(1)
                rows.append(dict(axis=ax, r=r, top=top, cls=c, n_regions=len(g), observed_pip=obs, expected=exp,
                                 fold=obs / exp, fold_lo=np.quantile(bf, 0.025), fold_hi=np.quantile(bf, 0.975),
                                 p_boot_le1=float((bf <= 1).mean()),
                                 n_lead=int((g.lead_cls == c).sum()), regions_with_class=int((g[f"n_{c}"] > 0).sum())))
    S = pd.DataFrame(rows)
    S.to_csv(f"{OUT}/finemap_summary.csv", index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500)
    print(S[S.top == TOP].round(4).to_string(index=False))


if __name__ == "__main__":
    main()
