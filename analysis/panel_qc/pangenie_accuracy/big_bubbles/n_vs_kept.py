#!/usr/bin/env python
"""N bubbles against kept bubbles of the same size, for SVs per event (the paper's unit), on N-masked leave-one-out calls.

score_events.py is run unchanged, with its output redirected here. Events are binned by their bubble's longest allele. Filter: event in
the panel with >= 2 carriers; the call-rate part of the baseline cannot be used, because N-bubble events are long-read-only in arch3v2.
Carriers are 2 of about 78 against 2 of about 231, so an event-frequency stratum is reported too. Uncertainty resamples bubbles and
founders. Founders: the N-masked runs available (12, chosen partly as hard cases at FLC), verified ones reported apart.
Steps: score <ecotype> <vcf>; report. env: kmate."""
import glob, os, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE)); sys.path.insert(0, HERE)
import score_events as SE                                          # noqa: E402
import bubble_map as M                                             # noqa: E402

assert SE.VSUF == "_arch3v2"
OUT = f"{M.RESULTS}/events_masked"


def score(eco, vcf):
    os.makedirs(OUT, exist_ok=True)
    SE.OUT = OUT
    SE.main(eco, vcf, "masked")


def report():
    B = M.load_bubbles()
    stats = pd.read_csv(f"{os.path.dirname(HERE)}/event_stats_arch3v2.csv").query("map == 'collapse095'")[["chrom", "event", "n_carriers", "n_called"]]
    rows = []
    for f in sorted(glob.glob(f"{OUT}/masked_*.csv.gz")):
        x = pd.read_csv(f, dtype={"ecotype": str})
        x = x[(x["map"] == "collapse095") & x.in_panel & (x.chrom == 5)].merge(stats, on=["chrom", "event"], how="left", validate="many_to_one")
        x = x[x.n_carriers >= 2].copy()
        x["bubble"] = M.bubble_of(x.chrom.to_numpy(), x.pos.to_numpy(), B)
        assert (x.bubble >= 0).all()
        rows.append(x)
    X = pd.concat(rows, ignore_index=True)
    X["len_bin"] = B.len_bin.to_numpy()[X.bubble]
    X["group"] = np.where(B.is_n.to_numpy()[X.bubble], "N", "kept")
    X["tp"] = X.called & X.truth; X["fp"] = X.called & ~X.truth
    X["cf"] = pd.cut(X.n_carriers / X.n_called, [0, .05, .2, 1.01], labels=["<5%", "5-20%", ">=20%"], right=False).astype(str)
    X.to_csv(f"{M.RESULTS}/n_vs_kept_events.csv.gz", index=False)
    V = M.verified_founders()
    pd.set_option("display.width", 200); pd.set_option("display.max_rows", 100)

    def show(Y, name):
        print(f"\n===== {name}: founders {Y.ecotype.nunique()}, N-bubble events {Y[Y.group == 'N'].groupby('event').ngroups}, N bubbles {Y[Y.group == 'N'].bubble.nunique()}")
        print("truth fates, shares\n", Y[Y.truth].groupby("group").fate.value_counts(normalize=True).unstack(0).round(3).to_string())
        big = Y[Y.len_bin.isin(M.LEN_LABELS[4:])]
        for scope, Z in (("all sizes", Y), ("bubbles >= 5 kb", big)):
            print(f"\n{scope}: same-size and same-founder standardisation")
            for sc, y in list(Z.groupby("size_class")) + [("all SV events", Z)]:
                for keys in (["len_bin"], ["len_bin", "ecotype"], ["len_bin", "ecotype", "cf"]):
                    N = y[y.group == "N"].groupby(keys)[["truth", "tp", "fp"]].sum(); K = y[y.group == "kept"].groupby(keys)[["truth", "tp", "fp"]].sum().reindex(N.index)
                    wc, wt = N.tp + N.fp, N.truth
                    pk, rk = K.tp / (K.tp + K.fp), K.tp / K.truth
                    a, b = pk.notna() & (wc > 0), rk.notna() & (wt > 0)
                    print(f"  {sc:14s} {'+'.join(keys):22s} precision N {N.tp.sum() / max(wc.sum(), 1):.3f} kept {(pk[a] * wc[a]).sum() / max(wc[a].sum(), 1):.3f} | recall N {N.tp.sum() / max(wt.sum(), 1):.3f} "
                          f"kept {(rk[b] * wt[b]).sum() / max(wt[b].sum(), 1):.3f} | N calls {int(wc.sum())} truth {int(wt.sum())} | coverage {wc[a].sum() / max(wc.sum(), 1):.2f} {wt[b].sum() / max(wt.sum(), 1):.2f}")
            for g, gg in Z.groupby("group"):
                d = gg.groupby(["bubble", "ecotype"])[["tp", "fp", "truth"]].sum().reset_index()
                pl, ph, rl, rh, nb, ne = M.crossed_ci(d)
                tp, fp, tr = d.tp.sum(), d.fp.sum(), d.truth.sum()
                print(f"  bootstrap {g:5s} unstandardised: precision {tp / max(tp + fp, 1):.3f} [{pl:.3f}, {ph:.3f}], recall {tp / max(tr, 1):.3f} [{rl:.3f}, {rh:.3f}], bubbles {nb}, founders {ne}")
    show(X, "all founders with masked runs")
    show(X[X.ecotype.isin(V)], "verified founders only")


if __name__ == "__main__":
    if sys.argv[1] == "score":
        score(sys.argv[2], sys.argv[3])
    else:
        report()
