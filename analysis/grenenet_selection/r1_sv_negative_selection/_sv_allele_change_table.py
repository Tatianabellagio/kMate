#!/usr/bin/env python
"""ONE per-allele table of how every passing SV event's MINOR allele changed in frequency in the GrENE-Net gardens, read
by `sv_allele_change_te.ipynb`, `sv_burden_frame.ipynb` and any other allele-level analysis, so none re-derives it.

Rows: passing SV events whose minor allele is carried by >= 2 founders, `garden_af_event.npz` order.
Sources (kMate pool frequencies, `_sv_garden_af.py`): `garden_af_event.npz` (seed-mix p0 and each garden's frequency at
each plot's last sampled generation, plots averaged; carrier summaries of the minor allele) and
`garden_sgslope_event.npz` (per garden, the slope of logit frequency on generation). Minor allele throughout: its
frequency is 1 - p where Col-0's allele is the minor one, and its logit slope minus the non-Col-0 allele's.
Classes from `sv_event_classes.csv` (`_sv_event_classes.py`).

Columns: key, row (row in garden_af_event.npz), minor_nonref, mn (minor-allele carriers), p0, lp0 (logit p0), b1m
(carrier climate: mean home bio1 of the minor allele's carriers), org (origin class of the minor allele), pc1..pc5
(carrier ancestry: mean kinship PCs of its carriers), dp (mean over gardens of the frequency change from the seed mix),
dp_slope (OLS slope of the per-garden change on garden bio1), s, s_slope (the same for the selection coefficient),
and the event classes (kind, size_bp, ls = log10 size, loc, span_te, te, content, cls, large, inframe), plus `context`.
Location: `context` is the six-region location of the location-only burden model (CDS > UTR > intron > reference TE >
promoter > intergenic), copied from its one definition, the event catalogue (sv_event_catalog.csv); use it wherever a
result is set beside that model. `loc` is the content models' cascade (no reference-TE step), from sv_event_classes.csv.
Env: basic. Writes results/sv_adaptive/sv_allele_change.csv and sv_allele_change_gardens.npz (dp and s per garden,
rows as the table; sites, bio1).
"""
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import lib

OUT = lib.SV_ADAPTIVE           # the panel version's SV layer (KMATE_PANEL; arch3: results/sv_adaptive)


def slope_on(x, Y):
    """OLS slope of every row of Y on x (gardens with a value only; >= 6 gardens)."""
    out = np.full(Y.shape[0], np.nan)
    for i in range(Y.shape[0]):
        o = ~np.isnan(Y[i])
        if o.sum() > 5: out[i] = np.polyfit(x[o], Y[i, o], 1)[0]
    return out


def main():
    GA = np.load(f"{OUT}/garden_af_event.npz", allow_pickle=True); GS = np.load(f"{OUT}/garden_sgslope_event.npz", allow_pickle=True)
    for k in ("cat_row", "kind", "n", "minor_nonref"): assert np.array_equal(GS[k], GA[k]), k
    assert not set(GA["sites"].astype(int).tolist()) & lib.EXCLUDED_SITES, "garden_af_event.npz holds an excluded site (lib.EXCLUDED_SITES): rerun _sv_garden_af.py"
    BIO = GA["bio1"].astype(float); assert np.array_equal(BIO, GS["bio1"].astype(float)); BC = BIO - BIO.mean()
    mnr = GA["minor_nonref"].astype(bool)
    ev = np.where(GA["cat_row"] >= 0)[0]
    P = GA["p"][ev].astype(float); P = np.where(mnr[ev, None], P, 1 - P)
    S = GS["p"][ev, 1:].astype(float); S = np.where(mnr[ev, None], S, -S)
    CAT = pd.read_csv(f"{OUT}/sv_event_catalog.csv", usecols=["key", "context"])
    CL = pd.read_csv(f"{OUT}/sv_event_classes.csv").set_index("key")
    D = pd.DataFrame(dict(key=CAT.key.to_numpy()[GA["cat_row"][ev]], row=ev, minor_nonref=mnr[ev], mn=GA["mn"][ev], p0=P[:, 0],
                          b1m=GA["b1m"][ev], org=GA["origin_m"][ev].astype(str)))
    for j in range(GA["pcm"].shape[1]): D[f"pc{j + 1}"] = GA["pcm"][ev, j]
    D = D.join(CL, on="key")
    D["context"] = CAT.context.to_numpy()[GA["cat_row"][ev]]       # the master location (catalogue), not re-derived
    assert ((D["loc"] == "cds") == (D["context"] == "CDS")).all(), "catalogue and class table disagree on CDS"
    keep = (D.passes.astype(bool) & (D.mn >= 2)).to_numpy()
    D, P, S = D[keep].reset_index(drop=True), P[keep], S[keep]
    assert D.span_te.notna().all()
    DP = P[:, 1:] - P[:, :1]
    D["lp0"] = np.log(D.p0 / (1 - D.p0)); D["ls"] = np.log10(D.size_bp)
    D["dp"] = np.nanmean(DP, 1); D["dp_slope"] = slope_on(BC, DP); D["s"] = np.nanmean(S, 1); D["s_slope"] = slope_on(BC, S)
    D = D.drop(columns=["passes"])
    D.to_csv(f"{OUT}/sv_allele_change.csv", index=False)
    np.savez_compressed(f"{OUT}/sv_allele_change_gardens.npz", key=D.key.to_numpy().astype(str), dp=DP.astype(np.float64),
                        s=S.astype(np.float64), sites=GA["sites"], bio1=BIO)
    print(f"wrote {OUT}/sv_allele_change.csv ({len(D):,} alleles) and sv_allele_change_gardens.npz ({DP.shape[1]} gardens)")


if __name__ == "__main__":
    main()
