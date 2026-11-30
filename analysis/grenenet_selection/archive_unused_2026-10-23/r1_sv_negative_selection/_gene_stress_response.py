#!/usr/bin/env python
"""Which genes respond to abiotic stress in Col-0? One row per gene with a unique ATH1 probe (AtGenExpress, Kilian et al.
2007): a sustained response to heat, cold, drought, osmotic or salt stress, in shoots or roots.

Sustained response, as in the Methods (Gene expression across stress conditions): at least 1.5-fold (|log2 FC| >= 0.58) in
the same direction at three consecutive sampled time points, log2 FC against the time-matched control (nearest control
time where the exact one is missing). Heat pools the heat series and its four recovery series. Probes annotated to more
than one gene are dropped. Series reading and sample parsing are `genes/convergence/atlas_expression.py`'s.

Used by the exploratory burden split cargo12h (`_sv_burden_class_build.py`): an SV event is "heat" when a gene it hits is
heat-responsive here. Env: kmate. Writes results/sv_adaptive/gene_stress_agx.csv (gene, heat, cold, drought, osmotic, salt).
"""
import os, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "genes", "convergence"))
import atlas_expression as AX                                     # noqa: E402

OUT = os.path.join(HERE, "results", "sv_adaptive", "gene_stress_agx.csv")
FC_MIN, RUN = 0.58, 3


def main():
    _, _, Sm, Sx = AX.load()
    L = np.log2(Sx.clip(lower=1))
    mean = {k: L[list(v)].mean(axis=1) for k, v in Sm.groupby(["trt", "organ", "time"]).groups.items()}
    resp = {}
    for trt in sorted({t for t, _, _ in mean if t != "Control"}):
        for organ in ("Shoots", "Roots"):
            times = sorted(h for t, o, h in mean if t == trt and o == organ)
            ctl = sorted(h for t, o, h in mean if t == "Control" and o == organ)
            if not times: continue
            fc = pd.concat({h: mean[(trt, organ, h)] - mean[("Control", organ, min(ctl, key=lambda c: abs(c - h)))]
                            for h in times}, axis=1)
            sustained = lambda hit: hit.astype(int).T.rolling(RUN).sum().ge(RUN).any()
            resp[(trt, organ)] = sustained(fc >= FC_MIN) | sustained(fc <= -FC_MIN)
    R = pd.DataFrame(resp)
    group = {"heat": [c for c in R if c[0].startswith("Heat")]}
    group.update({k.lower(): [c for c in R if c[0] == k] for k in ("Cold", "Drought", "Osmotic", "Salt")})
    S = pd.DataFrame({k: R[cols].any(axis=1) for k, cols in group.items()})
    gene_of = {p[0][0]: g for g, p in AX.probes().items() if len(p) == 1 and p[0][1] == 1}
    S = S[S.index.isin(gene_of)]; S.index = S.index.map(gene_of); S.index.name = "gene"
    S = S[~S.index.duplicated(keep=False)].sort_index()
    S.to_csv(OUT)
    print(f"wrote {os.path.basename(OUT)}: {len(S):,} genes; responsive: " + ", ".join(f"{k} {S[k].mean():.1%}" for k in S))


if __name__ == "__main__":
    main()
