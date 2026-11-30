#!/usr/bin/env python
"""Where are PanGenie's false SV calls, and which mask would raise precision?

Event-level SV calls (score_events.py, truvari-collapse events, true leave-one-out,
verified founders, production QC). Each called event is true (the founder's assembly carries
that event) or false. Precision is broken down by genomic and graph context, and every
candidate mask is scored as  precision of the calls it KEEPS  vs  share of true calls it drops
-- the project priority is precision; missing data is an accepted cost.

Contexts:
  centromere distance  |pos - TAIR10 centromere midpoint| (the midpoints used downstream)
  TE density           TAIR10 TEs overlapping +-5 kb around the event
  bubble alleles       number of ALT alleles in the graph bubble (complexity)
  GQ                   PanGenie genotype quality of the call

Out: precision_by_context.csv (context, bin, size_class, calls, true, precision),
     mask_tradeoffs.csv (mask, size_class, precision_kept, true_calls_lost, calls_kept)
env: kmate. seconds.
"""
import glob
import os
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
CEN = {1: 15_086_000, 2: 3_607_000, 3: 13_799_000, 4: 3_956_000, 5: 11_725_000}   # as downstream
TE = "/global/home/users/tbellg/ara_key_files/TAIR10_Transposable_Elements.txt"
FLANK = 5_000
SV = ["sv_50_500", "sv_500_5k", "sv_5k"]


def te_density(D: pd.DataFrame) -> np.ndarray:
    T = pd.read_csv(TE, sep="\t")
    T["chrom"] = T.Transposon_Name.str[2].astype(int)
    out = np.zeros(len(D), dtype=int)
    for c, g in D.groupby("chrom"):
        t = T[T.chrom == c]
        s = np.sort(t.Transposon_min_Start.values); e = np.sort(t.Transposon_max_End.values)
        lo, hi = g.pos.values - FLANK, g.pos.values + FLANK
        # TEs overlapping [lo, hi] = starts <= hi minus ends < lo
        out[g.index] = np.searchsorted(s, hi, "right") - np.searchsorted(e, lo, "left")
    return out


def main():
    ID = pd.read_csv(f"{HERE}/founder_identity.csv", dtype={"ecotype": str})
    ver = set(ID.loc[ID.tier == "verified", "ecotype"])
    D = pd.concat([pd.read_csv(f, dtype={"ecotype": str}) for f in glob.glob(f"{HERE}/events/trueloo_*.csv.gz")],
                  ignore_index=True)
    D = D[(D["map"] == "collapse095") & D.ecotype.isin(ver) & D.called].reset_index(drop=True)
    D["true"] = D.truth
    D["cen_mb"] = (D.pos - D.chrom.map(CEN)).abs() / 1e6
    D["te"] = te_density(D)
    print(f"{D.ecotype.nunique()} verified founders, {len(D):,} called SV events, "
          f"precision {D.true.mean():.3f}")

    ctx = {"centromere distance": pd.cut(D.cen_mb, [0, 1, 2, 3, 5, 100], labels=["<1 Mb", "1-2 Mb", "2-3 Mb", "3-5 Mb", ">5 Mb"]),
           "TE density (+-5 kb)": pd.cut(D.te, [-1, 0, 1, 3, 6, 1000], labels=["0", "1", "2-3", "4-6", ">6"]),
           "bubble alleles": pd.cut(D.n_alleles, [0, 1, 2, 5, 20, 10000], labels=["1", "2", "3-5", "6-20", ">20"]),
           "GQ": pd.cut(D.gq, [0, 50, 100, 1000, 100000], labels=["20-50", "50-100", "100-1000", "max"])}
    rows = []
    for name, b in ctx.items():
        for (bn, sc), g in D.groupby([b, "size_class"], observed=True):
            rows.append(dict(context=name, bin=str(bn), size_class=sc, calls=len(g), true=int(g.true.sum()),
                             precision=g.true.mean()))
    P = pd.DataFrame(rows)
    P.to_csv(f"{HERE}/precision_by_context.csv", index=False)

    masks = {"none (production)": np.zeros(len(D), bool),
             "centromere +-1 Mb": D.cen_mb < 1, "centromere +-2 Mb": D.cen_mb < 2, "centromere +-3 Mb": D.cen_mb < 3,
             "TE-dense (>3 TEs +-5 kb)": D.te > 3, "TE-dense (>6 TEs +-5 kb)": D.te > 6,
             "bubble >5 alleles": D.n_alleles > 5, "bubble >20 alleles": D.n_alleles > 20,
             "GQ < 100": D.gq < 100}
    M = []
    for name, m in masks.items():
        for sc in SV:
            s = (D.size_class == sc).values
            keep, drop = s & ~m.values, s & m.values
            M.append(dict(mask=name, size_class=sc, precision_kept=D.true[keep].mean(),
                          true_calls_lost=D.true[drop].sum() / max(D.true[s].sum(), 1),
                          calls_kept=keep.sum() / max(s.sum(), 1)))
    M = pd.DataFrame(M)
    M.to_csv(f"{HERE}/mask_tradeoffs.csv", index=False)
    pd.set_option("display.width", 200)
    for name in ctx:
        print(f"\n== precision by {name} (calls)")
        x = P[P.context == name]
        print(x.pivot(index="bin", columns="size_class", values="precision").reindex(columns=SV).round(3)
              .join(x.pivot(index="bin", columns="size_class", values="calls").reindex(columns=SV), rsuffix=" n")
              .to_string())
    print("\n== masks: precision of kept calls / share of TRUE calls lost")
    print(M.pivot(index="mask", columns="size_class", values="precision_kept").reindex(columns=SV).round(3)
          .join(M.pivot(index="mask", columns="size_class", values="true_calls_lost").reindex(columns=SV).round(3),
                rsuffix=" lost").to_string())


if __name__ == "__main__":
    main()
