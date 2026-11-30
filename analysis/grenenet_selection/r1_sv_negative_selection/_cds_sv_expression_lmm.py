#!/usr/bin/env python
"""Kinship-adjusted effect of an SV segment on the expression of the gene it hits, per gene x SV pair.

`_cds_sv_carrier_expression.py` compares the mean expression of the founders WITH the segment with that of the
founders WITHOUT it. Founders sharing an allele are related, so part of that difference can be ancestry. Per pair,
over the founders with expression that were called for the event (cds_sv_pair_membership.npz):

    expression_i = mu + beta * segment_i + g_i + e_i,    g ~ N(0, s_g^2 K),   e ~ N(0, s_e^2 I)

segment_i = 1 if founder i has the segment, 0 if not; K = the founder kinship matrix of the burden model
(burden/results/kinship.csv) subset to those founders. beta is the with-minus-without difference in mean log2
expression, adjusted for relatedness. Variance ratio delta = s_g^2 / s_e^2 by REML (profile over log delta, with the
boundary delta = 0 checked); beta, se by GLS at that delta; two-sided Wald t-test on n - 2 df. Pairs need >= 1 founder
of the rarer and >= 5 of the commoner allele among those with expression. A pair whose gene has the same expression in
every founder used (0 CPM in all) cannot be tested and is written with testable = False (beta 0, no p).

Writes results/sv_adaptive/cds_sv_expression_lmm.csv: key, gene, n_with, n_without, diff_raw (the unadjusted
with - without), beta, se, t, p, delta, plus the pair's content, cls5, size_bp.
Env: basic (numpy, scipy, pandas). Compute node.
"""
import os, sys
import numpy as np, pandas as pd
from scipy import optimize, stats

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import lib
SA = lib.SV_ADAPTIVE                     # the panel version's SV layer (KMATE_PANEL; arch3: results/sv_adaptive)
OUT = SA
MIN_COMMON = 5
KIN = f"{lib.BURDEN_RESULTS}/kinship.csv"     # the burden models' kinship (`burden/founder_snps.py`)


def reml_gls(y, x, lam, U):
    """Profile REML over log delta for y ~ 1 + x with covariance s^2 (delta K + I); K = U diag(lam) U'."""
    yt = U.T @ y; Xt = U.T @ np.column_stack([np.ones(len(y)), x]); n, p = Xt.shape

    def fit(ld):
        w = 1.0 / (np.exp(ld) * lam + 1.0)                          # V^-1 in the eigenbasis
        XtW = Xt.T * w; A = XtW @ Xt; b = np.linalg.solve(A, XtW @ yt)
        r = yt - Xt @ b; s2 = (r * w) @ r / (n - p)
        ll = -0.5 * ((n - p) * np.log(s2) - np.log(w).sum() + np.linalg.slogdet(A)[1])
        return ll, b, s2, np.linalg.inv(A)

    lds = np.linspace(-10, 20, 61); lls = [fit(l)[0] for l in lds]; k = int(np.argmax(lls))
    lo, hi = lds[max(k - 1, 0)], lds[min(k + 1, len(lds) - 1)]
    best = optimize.minimize_scalar(lambda l: -fit(l)[0], bounds=(lo, hi), method="bounded").x
    cands = [(fit(l)[0], l) for l in (best, -30.0, 30.0)]           # the two limits: delta ~ 0 (no kinship component), ~ inf
    ll, ld = max(cands); _, b, s2, Ai = fit(ld)
    return b[1], np.sqrt(s2 * Ai[1, 1]), np.exp(ld), n - p


def main():
    M = np.load(f"{OUT}/cds_sv_pair_membership.npz", allow_pickle=True)
    FX = [str(f) for f in M["founders"]]; mem, Y = M["member"], M["expr"]; keys, genes = M["key"], M["gene"]
    K = pd.read_csv(KIN, index_col=0); K.index = K.index.astype(str); K.columns = K.columns.astype(str)
    K = K.loc[FX, FX].to_numpy(float); K = (K + K.T) / 2
    C = pd.read_csv(f"{OUT}/cds_sv_carrier_expression_pairs.csv")
    assert (C.key.to_numpy() == keys).all() and (C.gene.to_numpy() == genes).all(), "pair tables disagree"
    rows = []
    for i in range(len(C)):
        m = mem[i]; ok = m >= 0; nw, no = int((m == 1).sum()), int((m == 0).sum())
        if min(nw, no) < 1 or max(nw, no) < MIN_COMMON:
            continue
        idx = np.flatnonzero(ok)
        row = dict(key=keys[i], gene=genes[i], cls5=C.cls5[i], content=C.content[i], size_bp=C.size_bp[i],
                   n_with=nw, n_without=no, diff_raw=C.diff_pa[i])
        if np.ptp(Y[i, idx]) == 0:                                  # the same expression in every founder (0 CPM in all):
            rows.append(dict(row, beta=0.0, se=np.nan, t=np.nan, p=np.nan, delta=np.nan, testable=False)); continue
        lam, U = np.linalg.eigh(K[np.ix_(idx, idx)]); lam = np.clip(lam, 0, None)
        beta, se, delta, df = reml_gls(Y[i, idx], (m[idx] == 1).astype(float), lam, U)
        t = beta / se
        rows.append(dict(row, beta=beta, se=se, t=t, p=2 * stats.t.sf(abs(t), df), delta=delta, testable=True))
    D = pd.DataFrame(rows); D.to_csv(f"{OUT}/cds_sv_expression_lmm.csv", index=False)
    print(f"pairs fitted: {int(D.testable.sum()):,} of {len(C):,}; not testable (same expression in every founder): "
          f"{int((~D.testable).sum())}; delta at the grid's upper end: {int((np.log(D.delta) > 19.9).sum())}")
    D = D[D.testable]
    print(f"unadjusted vs kinship-adjusted difference: correlation {np.corrcoef(D.diff_raw, D.beta)[0, 1]:.3f}; "
          f"median delta {D.delta.median():.3g}; pairs with delta < 1e-6: {int((D.delta < 1e-6).sum())}")
    print(f"mean difference: unadjusted {D.diff_raw.mean():+.3f}, adjusted {D.beta.mean():+.3f} log2")
    print(f"wrote {OUT}/cds_sv_expression_lmm.csv")


if __name__ == "__main__":
    main()
