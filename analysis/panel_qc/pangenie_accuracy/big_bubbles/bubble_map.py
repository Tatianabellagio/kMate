"""Shared by the big-bubble scripts: bubble-size bins, position -> bubble, founder tiers, and a crossed bootstrap. Imports nothing
panel-specific, so analysis/grenenet_selection/qc/big_bubble_impact.py can use it without the score_loo_arch3 guard."""
import os
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = f"{HERE}/results"
LEN_EDGES = [0, 100, 500, 1_000, 5_000, 10_000, 20_000, 50_000, np.inf]
LEN_LABELS = ["<100", "100-500", "500-1k", "1-5k", "5-10k", "10-20k", "20-50k", ">=50k"]
ALT_EDGES = [0, 1, 5, 20, 100, np.inf]                              # right-closed: 1, 2-5, 6-20, 21-100, >100
ALT_LABELS = ["1", "2-5", "6-20", "21-100", ">100"]


def load_bubbles():
    return pd.read_csv(f"{RESULTS}/bubble_intervals.csv.gz")


def bubble_of(chrom, pos, B):
    """Row of B whose interval holds (chrom, pos), or -1. B has a default index and chrom is 1-5."""
    out = np.full(len(pos), -1, np.int64)
    for c in np.unique(chrom):
        x = B[B.chrom == c].sort_values("pos")
        m = chrom == c
        i = np.searchsorted(x.pos.to_numpy(), pos[m], side="right") - 1
        ok = (i >= 0) & (pos[m] < x.end.to_numpy()[np.clip(i, 0, None)])
        out[np.where(m)[0]] = np.where(ok, x.index.to_numpy()[np.clip(i, 0, None)], -1)
    return out


def verified_founders():
    t = pd.read_csv(f"{os.path.dirname(HERE)}/founder_identity.csv", dtype={"ecotype": str})
    return set(t.ecotype[t.tier == "verified"])


def crossed_ci(d, n=1000, seed=0):
    """95% interval of pooled precision and recall, resampling bubbles and founders together.
    d: rows bubble (any id), ecotype, tp, fp, truth."""
    bub = pd.Index(d.bubble.unique()); eco = pd.Index(d.ecotype.unique())
    bi, ei = bub.get_indexer(d.bubble), eco.get_indexer(d.ecotype)
    A = np.zeros((3, len(bub), len(eco)))
    for k, col in enumerate(("tp", "fp", "truth")):
        np.add.at(A[k], (bi, ei), d[col].to_numpy(float))
    rng = np.random.default_rng(seed)
    p, r = [], []
    for _ in range(n):
        wb = np.bincount(rng.integers(0, len(bub), len(bub)), minlength=len(bub))
        we = np.bincount(rng.integers(0, len(eco), len(eco)), minlength=len(eco))
        tp, fp, tr = (wb @ A[k] @ we for k in range(3))
        p.append(tp / (tp + fp) if tp + fp else np.nan); r.append(tp / tr if tr else np.nan)
    return (*np.nanquantile(p, [.025, .975]), *np.nanquantile(r, [.025, .975]), len(bub), len(eco))
