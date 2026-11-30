#!/usr/bin/env python
"""How does PanGenie's accuracy change with bubble size, genome-wide? The evidence for a bubble-size quality rule.

Every founder's true leave-one-out production call set (panel version arch3v2) is scored per bubble, on the units of the paper's
accuracy figure: SNPs and short variants per atomic variant, SVs per Truvari event (events_arch3v2/, score_events.py; an event's
carriers and called founders from event_stats_arch3v2.csv). Filters: >= 2 carriers with call rate >= 50% (baseline, the GEA) and
>= 90% (cr90, the burden). 73 founders are scored and the 60 verified ones are reported, as the paper does; all 73 as a check.

Bubble size is the longest allele (n_gaps/results/bubble_sizes_chr*.csv.gz), crossed with allele count because a length rule could be
a proxy for it. Accuracy is on records that pass the filters, so a bin's survivors are also shown. N bubbles have no short-read calls
here and fail both filters; n_vs_kept.py compares them. A rule's scope: long-read founders, leave-one-out, but it would act on 231.
Steps: intervals; atoms <chrom>; events; report. env: kmate."""
import os, pickle, sys
from multiprocessing import Pool
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE)); sys.path.insert(0, HERE)
import score_loo_arch3 as S                                       # noqa: E402
import bubble_map as M                                            # noqa: E402

assert S.PANEL == "arch3v2"
OUT = M.RESULTS; os.makedirs(OUT, exist_ok=True)
NG = f"{os.path.dirname(HERE)}/n_gaps/results"
PANG_VCF = "/global/scratch/users/tbellg/pang/pang_1001gplus/pang_all/output/pang_1001gplus_all.vcf.gz"
TRUELOO = f"{S.PROJ}/panel/pangenie_genotyping/data/trueloo_genotyped"
FOUNDERS = f"{S.PROJ}/panel/pangenie_genotyping/data/trueloo_founders.tsv"
BASE, CR90 = int(np.ceil(.5 * S.N_FOUNDERS)), int(np.ceil(.9 * S.N_FOUNDERS))
PER_BUBBLE_MIN = 1_000                                            # per-bubble counts for bubbles at least this long


def intervals():
    rows = []
    for c in range(1, 6):
        B = pd.read_csv(f"{NG}/bubble_sizes_chr{c}.csv.gz")
        assert B.pos.is_unique
        r = pd.DataFrame(S.stream(["-r", f"Chr{c}", "-f", "%POS\t%REF\n", PANG_VCF]), columns=["pos", "ref"])
        r["pos"] = r.pos.astype(int); r["ref_len"] = r.ref.str.len()
        B = B.merge(r[["pos", "ref_len"]], on="pos", how="left", validate="one_to_one")
        assert B.ref_len.notna().all(), f"Chr{c}: bubble table positions missing from the graph VCF"
        rows.append(B.assign(chrom=c))
    B = pd.concat(rows, ignore_index=True)
    B["end"] = B.pos + B.ref_len.astype(int)
    B["len_bin"] = pd.cut(B.max_allele_len, M.LEN_EDGES, labels=M.LEN_LABELS, right=False).astype(str)
    B["alt_bin"] = pd.cut(B.n_alts, M.ALT_EDGES, labels=M.ALT_LABELS, right=True).astype(str)
    B["is_n"] = B.group.str.startswith("N bubble")
    B.to_csv(f"{OUT}/bubble_intervals.csv.gz", index=False)
    print(B.groupby(["len_bin", "is_n"]).size().unstack(fill_value=0).reindex(M.LEN_LABELS).to_string())


_G = {}


def _one(e):
    K, bub = _G["K"], _G["bub"]
    t = K["truth"][:, K["samples"].index(e)]
    raw, gq, _ = S.pg_doses(_G["c"], f"{TRUELOO}/{e}_genotyping.vcf.gz", K["amap"], len(K["cls"]))
    d = S.prod_qc(raw, gq)
    out = []
    for tier, F in _G["tiers"].items():
        keep = (K["cls"] < 2) & F & (t >= 0) & (bub >= 0)
        x = pd.DataFrame(dict(cls=K["cls"][keep], bubble=bub[keep], truth=t[keep] == 1, tp=((t == 1) & (d == 2))[keep], fp=((t == 0) & (d == 2))[keep],
                              called_ref=((t == 1) & (d == 0))[keep], no_call=((t == 1) & (d == -1))[keep], not_genotyped=((t == 1) & (raw == -9))[keep]))
        g = x.groupby(["cls", "bubble"]).sum().reset_index()
        out.append(g.assign(tier=tier))
    return pd.concat(out, ignore_index=True).assign(ecotype=e)


def atoms(c):
    with open(f"{S.CACHE}/chr{c}.pkl", "rb") as fh:
        K = pickle.load(fh)
    B = M.load_bubbles()
    row = {int(p): i for p, i in zip(B.pos[B.chrom == c], B.index[B.chrom == c])}
    bub = np.full(len(K["cls"]), -1, np.int64)
    miss = 0
    for (p, _), rec in K["amap"].items():
        if p not in row:
            miss += 1
            continue
        for v in rec.values():
            bub[v] = row[p]
    print(f"Chr{c}: catalogue bubbles without a size {miss}; atomic variants with a bubble {(bub >= 0).mean():.4f}", flush=True)
    R = np.load(f"{S.CACHE}/records_chr{c}.npz")
    inp = R["col"] >= 0
    base = inp & (R["n_carriers"] >= 2)
    tiers = {"baseline": base & (R["n_called"] >= BASE), "cr90": base & (R["n_called"] >= CR90)}
    assert np.array_equal(tiers["baseline"], S.filter_masks(c)["baseline"])
    survivors = pd.DataFrame(dict(cls=K["cls"], bubble=bub, in_panel=inp, baseline=tiers["baseline"], cr90=tiers["cr90"]))
    survivors = survivors[survivors.bubble >= 0].groupby(["cls", "bubble"]).sum().reset_index()
    survivors.to_csv(f"{OUT}/survivors_chr{c}.csv.gz", index=False)
    ecos = pd.read_csv(FOUNDERS, sep="\t", dtype=str).ecotype.tolist()
    _G.update(c=c, K=K, bub=bub, tiers=tiers)
    with Pool(8) as pool:
        rows = pool.map(_one, ecos)
    pd.concat(rows, ignore_index=True).to_csv(f"{OUT}/atoms_chr{c}.csv.gz", index=False)
    print(f"Chr{c} done", flush=True)


def events():
    B = M.load_bubbles()
    stats = pd.read_csv(f"{os.path.dirname(HERE)}/event_stats_arch3v2.csv").query("map == 'collapse095'")[["chrom", "event", "n_carriers", "n_called"]]
    rows = []
    for e in pd.read_csv(FOUNDERS, sep="\t", dtype=str).ecotype:
        x = pd.read_csv(f"{os.path.dirname(HERE)}/events_arch3v2/trueloo_{e}.csv.gz")
        x = x[(x["map"] == "collapse095") & x.in_panel].merge(stats, on=["chrom", "event"], how="left", validate="many_to_one")
        assert x.n_called.notna().all()
        x = x[x.n_carriers >= 2].copy()
        x["bubble"] = M.bubble_of(x.chrom.to_numpy(), x.pos.to_numpy(), B)
        assert (x.bubble >= 0).all()
        x["tp"] = x.called & x.truth; x["fp"] = x.called & ~x.truth
        for f in ("called_ref", "no_call", "skipped", "absent"):
            x[f] = x.truth & (x.fate == f)
        for tier, cut in (("baseline", BASE), ("cr90", CR90)):
            g = x[x.n_called >= cut].groupby(["size_class", "bubble"])[["truth", "tp", "fp", "called_ref", "no_call", "skipped", "absent"]].sum().reset_index()
            rows.append(g.assign(tier=tier, ecotype=e))
    pd.concat(rows, ignore_index=True).to_csv(f"{OUT}/events.csv.gz", index=False)


def report():
    B = M.load_bubbles()
    A = pd.concat([pd.read_csv(f"{OUT}/atoms_chr{c}.csv.gz", dtype={"ecotype": str}) for c in range(1, 6)], ignore_index=True)
    A["size_class"] = np.array(S.CLS)[A.cls]
    E = pd.read_csv(f"{OUT}/events.csv.gz", dtype={"ecotype": str})
    V = M.verified_founders()
    for X in (A, E):
        X["len_bin"] = pd.Categorical(B.len_bin.to_numpy()[X.bubble], M.LEN_LABELS, ordered=True)
        X["alt_bin"] = pd.Categorical(B.alt_bin.to_numpy()[X.bubble], M.ALT_LABELS, ordered=True)
    pd.set_option("display.width", 240); pd.set_option("display.max_rows", 400); pd.set_option("display.max_columns", 40)
    A["unit"] = A.size_class; E["unit"] = E.size_class + " event"
    D = pd.concat([A, E], ignore_index=True)
    UNITS = ["SNP", "small", "sv_50_500 event", "sv_500_5k event", "sv_5k event"]
    assert set(D.ecotype) >= V

    def tab(g, keys):
        s = g.groupby(keys, observed=True)[["truth", "tp", "fp", "called_ref", "no_call"]].sum()
        s["calls"] = s.tp + s.fp; s["precision"] = s.tp / s.calls.where(s.calls > 0); s["recall"] = s.tp / s.truth.where(s.truth > 0)
        return s
    for fset, F in (("verified", D[D.ecotype.isin(V)]), ("all 73", D)):
        for tier in ("baseline", "cr90"):
            t = tab(F[F.tier == tier], ["unit", "len_bin"]).reindex(UNITS, level=0)
            t[["called_ref", "no_call"]] = t[["called_ref", "no_call"]].div(t.truth.where(t.truth > 0), axis=0)
            print(f"\n== {fset}, {tier}: by longest allele (called_ref and no_call as shares of truth)\n", t[["truth", "calls", "precision", "recall", "called_ref", "no_call"]].round(3).to_string())
            t.to_csv(f"{OUT}/by_bin_{tier}_{fset.replace(' ', '')}.csv")
    F = D[D.ecotype.isin(V) & (D.tier == "baseline")]
    print("\n== verified, baseline: bubble-and-founder bootstrap, bubbles of >= 1 kb")
    rows = []
    for u in UNITS:
        for b in M.LEN_LABELS[3:]:
            d = F[(F.unit == u) & (F.len_bin == b)]
            if not len(d):
                continue
            pl, ph, rl, rh, nb, ne = M.crossed_ci(d)
            tp, fp, tr = d.tp.sum(), d.fp.sum(), d.truth.sum()
            rows.append(dict(unit=u, bin=b, bubbles=nb, founders=ne, calls=int(tp + fp), precision=tp / max(tp + fp, 1), p_lo=pl, p_hi=ph, recall=tp / max(tr, 1), r_lo=rl, r_hi=rh))
    C = pd.DataFrame(rows); C.to_csv(f"{OUT}/bootstrap_baseline.csv", index=False)
    print(C.round(3).to_string(index=False))
    x = tab(F, ["unit", "len_bin", "alt_bin"]).reindex(UNITS, level=0)
    print("\n== verified, baseline: length x allele count (is it length or complexity?)")
    for u in UNITS:
        y = x.loc[u]
        print(f"\n{u} precision\n", y.precision.unstack("alt_bin").round(3).to_string(), f"\n{u} recall\n", y.recall.unstack("alt_bin").round(3).to_string(), f"\n{u} calls\n", y.calls.unstack("alt_bin").fillna(0).astype(int).to_string())
    x.to_csv(f"{OUT}/by_len_alt_baseline.csv")
    print("\n== verified, baseline: keep only bubbles below a cut, by unit (not pooled across SV size classes)")
    for u in UNITS:
        g = F[F.unit == u]
        for i, l in enumerate(M.LEN_LABELS[3:7], 3):
            k = g[g.len_bin.isin(M.LEN_LABELS[:i + 1])]
            tp, fp = k.tp.sum(), k.fp.sum()
            print(f"  {u:16s} drop bubbles above {l:6s} precision {tp / max(tp + fp, 1):.3f} | all {g.tp.sum() / max(g.tp.sum() + g.fp.sum(), 1):.3f} | correct calls kept {tp / max(g.tp.sum(), 1):.3f} | truth kept {k.truth.sum() / max(g.truth.sum(), 1):.3f}")
    print("\n== surviving the filters, per bin (atomic records in the panel)")
    Sv = pd.concat([pd.read_csv(f"{OUT}/survivors_chr{c}.csv.gz") for c in range(1, 6)], ignore_index=True)
    Sv["size_class"] = np.array(S.CLS)[Sv.cls]; Sv["len_bin"] = pd.Categorical(B.len_bin.to_numpy()[Sv.bubble], M.LEN_LABELS, ordered=True)
    s = Sv.groupby(["size_class", "len_bin"], observed=True)[["in_panel", "baseline", "cr90"]].sum()
    s["baseline_share"] = s.baseline / s.in_panel; s["cr90_share"] = s.cr90 / s.in_panel
    print(s.reindex(S.CLS, level=0).round(3).to_string())


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "atoms":
        atoms(int(sys.argv[2]))
    else:
        {"intervals": intervals, "events": events, "report": report}[cmd]()
