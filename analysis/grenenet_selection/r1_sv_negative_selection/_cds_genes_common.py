"""Gene table shared by `_cds_genes_matched.py` (the length-matched nulls) and `sv_cds_genes.ipynb` (plots only).

`load_genes(G)`: cds_sv_genes.csv + the 1001T expression summary, with the gene-family class, expression class,
hit flags per SV set and the 20 CDS-length bins the length-matched nulls draw from. One definition, so the
precomputed tables and the notebook describe the same genes.
"""
import os, re, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import lib

FAMS = ["F-box", "NLR disease resistance", "receptor-like kinase / LRR", "defensin-like / small secreted", "PPR",
        "cytochrome P450", "uncharacterised", "no name", "other named"]
SETS = [("any coding SV", "hit"), ("TE content", "hit_TE"), ("non-TE content", "hit_nonTE"),
        ("LTR (Copia/Gypsy) content", "hit_LTR")]
SETS3 = SETS[:3]


def fam(n):
    n = str(n).lower()
    if re.search(r"dirigent|disease resistance-responsive", n): n = n.replace("disease resistance", "")   # dirigent proteins are not NLRs
    for k, p in [("NLR disease resistance", r"disease resistance|nb-arc|tir-nbs|nbs-lrr|cc-nbs"), ("F-box", r"f-box|fbd domain"),
                 ("receptor-like kinase / LRR", r"receptor[- ]like (protein|kinase)|receptor[- ]like protein kinase|receptor kinase|leucine-rich repeat|\blrr\b|lectin.*kinase|wall-associated"),
                 ("PPR", r"pentatricopeptide|\bppr\b"), ("cytochrome P450", r"p450"),
                 ("defensin-like / small secreted", r"defensin|scr-like|low-molecular-weight cysteine"),
                 ("uncharacterised", r"uncharacteri|unknown|hypothetical|duf\d|domain of unknown"), ("no name", "^nan$")]:
        if re.search(p, n): return k
    return "other named"


def load_genes(G):
    GN = pd.read_csv(f"{G}/cds_sv_genes.csv")
    # the project's one expression rule (`lib.expression`, summary by `_export_1001t_cpm.R`): over the non-MU samples,
    # mean_log2 of CPM + 1 with zeros kept, the median CPM, and frac_expr = share of samples with >= 5 CPM
    EX = pd.read_csv(f"{lib.EXPR_DIR}/expr_1001T_gene_summary_cpm.csv").rename(columns={"frac_expr_noMU": "frac_expr"})
    GN = GN.merge(EX, on="gene", how="left")
    GN["family"] = GN.name.map(fam)
    GN["expr_class"] = pd.cut(GN.frac_expr, [-0.01, 0.10, 0.90, 1.01], labels=["silent (<10% of samples)", "variable", "broad (>=90% of samples)"])
    GN["hit"] = GN.n_events > 0; GN["hit_TE"] = GN.n_TE > 0; GN["hit_nonTE"] = GN.n_nonTE > 0; GN["hit_LTR"] = GN.n_LTR > 0
    GN["lbin"] = pd.qcut(GN.cds_len, 20, labels=False, duplicates="drop")
    return GN


def load_evolution(G, GN):
    """GN + cds_gene_evolution.csv, with the TE-like / fast-evolving flags of section 6."""
    EV = pd.read_csv(f"{G}/cds_gene_evolution.csv")
    GE = GN.merge(EV.drop(columns=["cds_len", "chrom"]), on="gene", how="left")
    q90 = EV.loc[~EV.te_gene & (EV.pi_syn > 0), "pnps"].quantile(0.9)
    GE["te_like"] = (GE.te_prot_cov > 0) | (GE.cds_frac_in_te > 0); GE["fast"] = GE.pnps > q90
    return EV, GE, q90


def evo_measures(GE):
    return [("πS", GE.pi_syn), ("πN", GE.pi_nonsyn), ("πN/πS", GE.pnps), ("πN/πS > 1", (GE.pnps > 1).astype(float).where(GE.pnps.notna())),
            ("partial TE-protein match", GE.te_prot_cov.gt(0).astype(float)), ("CDS partly in TE", GE.cds_frac_in_te.gt(0).astype(float)),
            ("TE cover ± 2 kb", GE.te_frac_2kb), ("TE cover ± 50 kb", GE.te_frac_50kb)]


def evo_classes(GE):
    return [("TE-like only", GE.te_like & ~GE.fast), ("fast-evolving only", GE.fast & ~GE.te_like),
            ("both", GE.te_like & GE.fast), ("neither", ~GE.te_like & ~GE.fast)]
