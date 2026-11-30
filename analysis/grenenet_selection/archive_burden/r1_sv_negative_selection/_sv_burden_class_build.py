#!/usr/bin/env python
"""Founder burden tables for burden models 2 and 3 and every variant built on them, ALL from the same master inputs
(2026-10-14: the one place a content burden table is made; `_sv_burden_cargo_build.py` / `_cargo_export.py` retired):

  sv_event_carriers.npz   who carries each passing event's minor allele, who is called      (`_sv_event_carriers.py`)
  sv_event_classes.csv    what each event is: TE content, content class, TE superfamily / family, size, frame
                                                                                              (`_sv_event_classes.py`)
  sv_event_catalog.csv    where each event is: `context`, the six locations of burden model 1 (`--loc6`)

A burden term = a set of events (and, for the continuous model and the size covariates, a weight per event); per founder
and kind (insertion / deletion): carried = sum over the term's events of weight x [founder carries the minor allele],
called = number of the term's events the founder is called at (for the mean-size covariates cdssz / ncdssz: the number
of the term's events it carries, so carried / called is the founder's mean log10 size). Columns `{kind}_all_{term}_all`
and `called_{kind}_all_{term}_all`, as `_sv_burden_pooled_models.R` reads them; insertions and deletions are summed there.

Locations. With `--loc6` every variant uses the six locations of burden model 1 (catalog `context`: CDS > UTR > intron >
reference TE `rte` > promoter > intergenic) -- the paper's rule. Without it, the content models' original five
(`loc` of sv_event_classes.csv, reference TE folded into promoter / intergenic), kept only to reproduce the retired fits
(`--validate`). CDS is the same set under both, so only the non-coding terms move. Outputs: `founder_burden_event_<variant>
_loc6_minor.csv` (fitted with LOC6=1, tagged `_loc6`); burden models 2 and 3 themselves (`cargo10` / `gte15 --loc6`) are written as
founder_burden_event_cargo12t_minor.csv / _gte18_minor.csv, the names they were first fitted under (one file each).

Variants (POOL_SET of the R script):
  cargo12h  coding TE / non-TE x hits a heat-responsive gene or not (exploratory, 2026-10-16)
  cargo11a  coding TE young (< 2% divergent from the consensus) / older; non-TE coding unsplit (exploratory, 2026-10-16)
  all6      location only (`--loc6`), burden model 1's six terms; used by the equal-size refits (`_sv_burden_cargo_thin.py`)
  cargo10   TE (>= 50% TE) / non-TE x location                          burden model 2 (`--loc6`; = cargo12t)
  gte15     any TE (TE + partial TE, no gene) / carries a gene / other x location   burden model 3 (`--loc6`; = gte18)
  cargo11   coding TE split LTR (superfamily LTR*) / other TE, rest as cargo10
  cargo11n  as cargo11 with ONSEN (family ATCOPIA78) events left out of the LTR coding term
  cargo12f  coding TE / non-TE split rare (minor-allele count <= 5 among called founders) / common
  cargo12s  coding TE / non-TE split small (< 500 bp) / large (>= 500 bp)
  cargo11z  cargo10 + cdssz (founder's mean log10 size of its carried coding events)
  cargo12z  cargo11z + ncdssz (the same for its carried non-coding events)
  size10    small / large x location (content ignored)
  cdssz10   coding small / large (content ignored) + the non-coding content terms
  cont      coding SVs by continuous TE fraction and log10 size (cdsN, cdsT, cdsS, cdsTS) + the non-coding content terms
  frame     coding TE / non-TE x in-frame / frameshift (cargo12r) + the non-coding content terms
  frame3    coding TE / non-TE x frame state I / F / U (cargo14r) + the non-coding content terms
Checks: every variant's terms add up to model 2's burdens per founder (except cargo11n, which leaves ONSEN coding events
out, and the weighted / mean-size columns); `--loc6` cargo10 / gte15 equal the cargo12t / gte18 tables;
`--validate` (five locations) reproduces every column of the retired tables (founder_burden_event_cargo_minor.csv for
cargo10 / 11 / 11n / 12f / 12s / 11z / 12z, and the existing class-variant tables).
Size-conditioned TE-label shuffle (`--loc6 --shuffle N`): the null of the TE . CDS terms given size. Each replicate keeps
every coding event, its carriers, minor allele and size, and reassigns the TE / non-TE label at random among coding events
of the same kind and the same size bin (20 quantile bins of log10 size over the passing coding events); model 2's table
is rebuilt with those labels (only TEcds / nTEcds change). Seed 0 = the real labels and must equal model 2's table.
Writes te_shuffle/founder_burden_event_cargo10_loc6_minor_shuf<seed>.csv (seeds 0..N) and te_shuffle/te_shuffle_size_balance_loc6.csv.
Usage: python _sv_burden_class_build.py [variant ...] [--loc6] [--validate] [--write] [--shuffle N]. Env: basic.
"""
import os, sys, re
import numpy as np, pandas as pd
import scipy.sparse as sp

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results", "sv_adaptive")
LOC5 = ["cds", "utr", "intron", "promoter", "intergenic"]
LOC6 = ["cds", "utr", "intron", "rte", "promoter", "intergenic"]
GTE = {"TE": "aTE", "partialTE": "aTE", "gene": "gn", "geneTE": "gn", "other": "oth"}
SIZE_CUT, MAC_CUT, DIV_YOUNG = 500, 5, 2.0
# exploratory (2026-10-16): CARRIERS=sv_event_carriers_mac1.npz builds from the matrix that also holds private events
# (`_sv_event_carriers.py` MIN_MAC=1); OUTTAG (e.g. _mac1) is inserted before _minor so no reported table is overwritten.
CARRIERS = os.environ.get("CARRIERS", "sv_event_carriers.npz"); OUTTAG = os.environ.get("OUTTAG", "")
ALL = ["cargo10", "gte15", "cargo11", "cargo11n", "cargo12f", "cargo12s", "cargo11z", "cargo12z", "size10", "cdssz10",
       "cont", "frame", "frame3"]
FILE5 = {"cargo10": "cargo", "cargo11": "cargo", "cargo11n": "cargo", "cargo12f": "cargo", "cargo12s": "cargo",
         "cargo11z": "cargo", "cargo12z": "cargo"}       # retired tables the five-location build must reproduce (--validate)


def load(loc6):
    Z = np.load(f"{OUT}/{CARRIERS}", allow_pickle=True); shp = tuple(Z["shape"])
    Mn = sp.csr_matrix((Z["minor_data"].astype(np.float64), Z["minor_indices"], Z["minor_indptr"]), shape=shp)
    Qf = sp.csr_matrix((Z["called_data"].astype(np.float64), Z["called_indices"], Z["called_indptr"]), shape=shp)
    E = pd.read_csv(f"{OUT}/sv_event_classes.csv").set_index("key").loc[Z["key"]].reset_index()
    assert (E.kind.to_numpy() == Z["kind"]).all() and (E.passes.astype(bool).all() or CARRIERS != "sv_event_carriers.npz")
    ctx = pd.read_csv(f"{OUT}/sv_event_catalog.csv", usecols=["key", "context"]).set_index("key").context.reindex(E.key)
    assert ctx.notna().all() and ((E["loc"] == "cds").to_numpy() == (ctx == "CDS").to_numpy()).all()
    # the location every term uses: catalog `context` (burden model 1's six) or the retired five-location cascade
    E["L"] = np.where(ctx.to_numpy() == "TE", "rte", E["loc"].to_numpy()) if loc6 else E["loc"].to_numpy()
    E["mac"] = np.asarray(Mn.sum(1)).ravel()                   # minor-allele count among called founders
    E["ltr"] = E.te_superfamily.fillna("").astype(str).str.startswith("LTR")
    E["onsen"] = E.te_family.fillna("").astype(str).str.startswith("ATCOPIA78")
    # exploratory splits (2026-10-16): does the event hit a heat-responsive gene (catalog `gene`, AtGenExpress sustained heat
    # response, `_gene_stress_response.py`; genes off the array count as not heat), and its divergence from the TE consensus
    E["heat"] = np.nan                                         # only cargo12h needs it, and refuses to build without it
    if os.path.exists(f"{OUT}/gene_stress_agx.csv"):
        heat = pd.read_csv(f"{OUT}/gene_stress_agx.csv", index_col="gene").heat
        gn = pd.read_csv(f"{OUT}/sv_event_catalog.csv", usecols=["key", "gene"]).set_index("key").gene.reindex(E.key).fillna("")
        E["heat"] = [any(heat.get(g, False) for g in re.split(r"[;,|]", s) if g) for s in gn]
    dv = pd.read_csv(f"{OUT}/graffite/sv_repeat_class_events.csv", usecols=["rep_key", "top_div"]).set_index("rep_key").top_div
    E["young"] = (dv.reindex(E.key) < DIV_YOUNG).to_numpy()
    return E, Mn, Qf, Z["founder"].astype(str), (LOC6 if loc6 else LOC5)


def terms(E, variant, LOCS):
    """[(term, mask, weight or None, called = 'called' | 'carried')]"""
    L, te, cds = E["L"], E.te.astype(bool), E["L"] == "cds"
    T = lambda name, m, w=None, c="called": (name, pd.Series(np.asarray(m, bool), index=E.index), w, c)
    content = lambda locs: [T(f"{c}{l}", (te == (c == "TE")) & (L == l)) for c in ("TE", "nTE") for l in locs]
    nc = content(LOCS[1:])                                     # the non-coding content terms of model 2
    lsz = np.log10(E.size_bp.to_numpy().astype(float))
    if variant == "cargo10": return content(LOCS)
    if variant == "cargo12h":                                  # coding TE / non-TE x hits a heat-responsive gene (H) or not (O)
        assert E.heat.notna().all(), "gene_stress_agx.csv missing: run _gene_stress_response.py first"
        return [T(f"{c}cds{h}", cds & (te == (c == "TE")) & (E.heat == (h == "H"))) for c in ("TE", "nTE") for h in ("H", "O")] + nc
    if variant == "cargo11a":                                  # coding TE young (Y, < 2% divergent) / older (A); non-TE coding unsplit
        return [T(f"TEcds{a}", cds & te & (E.young == (a == "Y"))) for a in ("Y", "A")] + [T("nTEcds", cds & ~te)] + nc
    if variant == "all6":                                      # burden model 1: one term per location (--loc6 only),
        assert LOCS == LOC6                                    # named as the R script's POOL_SET=all6 reads them
        NM = {"cds": "CDS", "utr": "UTR", "intron": "intron", "rte": "TE", "promoter": "promoter", "intergenic": "intergenic"}
        return [T(NM[l], L == l) for l in LOCS]
    if variant == "gte15":
        g = E.content.map(GTE)
        return [T(f"{x}{l}", (g == x) & (L == l)) for x in ("aTE", "gn", "oth") for l in LOCS]
    if variant == "cargo11":
        return [T("TEltrcds", cds & te & E.ltr), T("TEothcds", cds & te & ~E.ltr), T("nTEcds", cds & ~te)] + nc
    if variant == "cargo11n":
        return [T("TEltrNoOnsencds", cds & te & E.ltr & ~E.onsen), T("TEothcds", cds & te & ~E.ltr), T("nTEcds", cds & ~te)] + nc
    if variant == "cargo12f":
        return [T(f"{c}cds{f}", cds & (te == (c == "TE")) & ((E.mac <= MAC_CUT) == (f == "R"))) for c in ("TE", "nTE") for f in ("R", "C")] + nc
    if variant == "cargo12s":
        return [T(f"{c}cds{s}", cds & (te == (c == "TE")) & ((E.size_bp >= SIZE_CUT) == (s == "L"))) for c in ("TE", "nTE") for s in ("S", "L")] + nc
    if variant in ("cargo11z", "cargo12z"):
        z = [T("cdssz", cds, np.where(cds, lsz, 0.0), "carried")]
        if variant == "cargo12z": z.append(T("ncdssz", ~cds, np.where(~cds, lsz, 0.0), "carried"))
        return content(LOCS) + z
    if variant == "size10":
        return [T(f"{s}{l}", ((E.size_bp >= SIZE_CUT) == (s == "L")) & (L == l)) for s in ("S", "L") for l in LOCS]
    if variant == "cdssz10":
        return [T(f"cds{s}", cds & ((E.size_bp >= SIZE_CUT) == (s == "L"))) for s in ("S", "L")] + nc
    if variant == "frame":
        return [T(f"{c}cds{f}", cds & (te == (c == "TE")) & (E.inframe.astype(bool) == (f == "I"))) for c in ("TE", "nTE") for f in ("I", "F")] + nc
    if variant == "frame3":
        return [T(f"{c}cds{f}", cds & (te == (c == "TE")) & (E.frame == f)) for c in ("TE", "nTE") for f in ("I", "F", "U")] + nc
    if variant == "cont":
        tf = E.span_te.fillna(0).to_numpy(); ls0 = float(np.median(lsz[cds.to_numpy()])); ls = lsz - ls0
        print(f"  cont: log10 size centred at the median passing coding SV, {10 ** ls0:.0f} bp")
        return [T("cdsN", cds), T("cdsT", cds, tf), T("cdsS", cds, ls), T("cdsTS", cds, tf * ls)] + nc
    raise SystemExit(f"unknown variant {variant}")


def build(E, Mn, Qf, founders, variant, LOCS):
    R = pd.read_csv(f"{OUT}/founder_burden_event_minor.csv", dtype={"founder": str})
    assert R.founder.tolist() == list(founders)
    B = {}
    for name, mask, w, cmode in terms(E, variant, LOCS):
        for kind in ("ins", "del"):
            m = (mask & (E.kind == kind)).to_numpy()
            ww = np.where(m, 1.0 if w is None else w, 0.0)
            B[f"{kind}_all_{name}_all"] = np.asarray(Mn.T @ ww).ravel()
            B[f"called_{kind}_all_{name}_all"] = np.asarray((Qf if cmode == "called" else Mn).T @ m.astype(np.float64)).ravel()
    return pd.concat([R[["founder", "bio1", "callrate_sv", "is_cactus"]].reset_index(drop=True), pd.DataFrame(B)], axis=1)


def check_totals(D, M2, variant):
    if variant == "cargo11n": return "ONSEN coding events left out by design (totals not checked)"
    skip = {"cont": {"cdsT", "cdsS", "cdsTS"}, "cargo11z": {"cdssz"}, "cargo12z": {"cdssz", "ncdssz"}}.get(variant, set())   # weighted / mean-size
    mine = [c[len("ins_all_"):-len("_all")] for c in D.columns if c.startswith("ins_all_")]
    ref = [c[len("ins_all_"):-len("_all")] for c in M2.columns if c.startswith("ins_all_")]
    for pre in ("", "called_"):
        tot = lambda T, cols: sum(T[f"{pre}{k}_all_{x}_all"] for k in ("ins", "del") for x in cols)
        assert np.allclose(tot(D, [x for x in mine if x not in skip]), tot(M2, ref)), f"{variant}: terms do not add up"
    return "terms add up to model 2's burdens, per founder"


def same(old, D):
    return set(old.columns) == set(D.columns) and all(
        np.allclose(old[c], D[c]) if old[c].dtype.kind in "fi" else (old[c].astype(str) == D[c].astype(str)).all() for c in old.columns)


def shuffle(E, Mn, Qf, founders, LOCS, n):
    os.makedirs(f"{OUT}/te_shuffle", exist_ok=True)
    cds = (E["L"] == "cds").to_numpy(); ix = np.where(cds)[0]
    lsz = np.log10(E.size_bp.to_numpy()[ix].astype(float))
    st = E.kind.to_numpy()[ix] + "_" + pd.qcut(lsz, 20, labels=False, duplicates="drop").astype(str)
    strata = [np.where(st == s_)[0] for s_ in pd.unique(st)]
    real = E.te.astype(bool).to_numpy().copy(); bal = []
    M2 = build(E, Mn, Qf, founders, "cargo10", LOCS)
    for seed in range(n + 1):
        lab = real[ix].copy()
        if seed:
            rng = np.random.default_rng(seed)
            for k in strata: lab[k] = rng.permutation(lab[k])
        E2 = E.copy(); te = real.copy(); te[ix] = lab; E2["te"] = te
        D = build(E2, Mn, Qf, founders, "cargo10", LOCS)
        if seed == 0: assert same(M2, D), "seed 0 (real labels) does not reproduce model 2's table"
        bal.append(dict(seed=seed, mean_log10_size_TE=lsz[lab].mean(), mean_log10_size_nTE=lsz[~lab].mean()))
        D.to_csv(f"{OUT}/te_shuffle/founder_burden_event_cargo10_loc6_minor_shuf{seed:04d}.csv", index=False)
    pd.DataFrame(bal).to_csv(f"{OUT}/te_shuffle/te_shuffle_size_balance_loc6.csv", index=False)
    print(f"shuffle: {len(ix):,} coding events in {len(strata)} kind x size strata; wrote seeds 0-{n} (seed 0 = model 2's table)")


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if "--shuffle" in sys.argv:
        n = int(sys.argv[sys.argv.index("--shuffle") + 1]); assert "--loc6" in sys.argv, "the shuffle is built on six locations"
        E, Mn, Qf, founders, LOCS = load(True); shuffle(E, Mn, Qf, founders, LOCS, n); return
    loc6, validate, force = "--loc6" in sys.argv, "--validate" in sys.argv, "--write" in sys.argv
    E, Mn, Qf, founders, LOCS = load(loc6)
    M2 = build(E, Mn, Qf, founders, "cargo10", LOCS)           # the content model on these locations: every check's reference
    for v in (args or ALL):
        D = build(E, Mn, Qf, founders, v, LOCS); msg = check_totals(D, M2, v)
        if validate:                                           # five locations: reproduce the retired tables
            assert not loc6, "--validate reproduces the five-location tables"
            f = f"{OUT}/founder_burden_event_{FILE5.get(v, v)}_minor.csv"
            old = pd.read_csv(f, dtype={"founder": str})
            cols = [c for c in D.columns if c in old.columns]
            MS = ("cdssz", "ncdssz")                           # mean-size covariates: the model uses (ins + del) / (called ins + del)
            bad = [c for c in cols if c not in ("founder",) and D[c].dtype.kind in "fi" and not any(f"_{m}_" in c for m in MS)
                   and not np.allclose(old[c], D[c])]
            for m in MS:
                if f"ins_all_{m}_all" in D:
                    r = lambda T: (T[f"ins_all_{m}_all"] + T[f"del_all_{m}_all"]) / (T[f"called_ins_all_{m}_all"] + T[f"called_del_all_{m}_all"])
                    if not np.allclose(r(old), r(D)): bad.append(f"{m} (founder mean log10 size)")
            missing = [c for c in D.columns if c not in old.columns]
            print(f"{v}: {msg}; vs {os.path.basename(f)}: {len(cols) - 1} columns compared, "
                  f"{'ALL EQUAL' if not bad and not missing else f'DIFFER {bad[:6]} missing {missing[:6]}'}")
            continue
        if loc6 and v in ("cargo10", "gte15"):
            ref = f"{OUT}/founder_burden_event_{'cargo12t' if v == 'cargo10' else 'gte18'}{OUTTAG}_minor.csv"
            if os.path.exists(ref):
                assert same(pd.read_csv(ref, dtype={"founder": str}), D), f"{v} --loc6 differs from {os.path.basename(ref)}"
                print(f"{v} --loc6: equals {os.path.basename(ref)} (burden model {'2' if v == 'cargo10' else '3'})")
        # burden models 2 and 3 keep the one file each was first fitted from (cargo12t / gte18), no second copy
        f = f"{OUT}/founder_burden_event_{ {'cargo10': 'cargo12t', 'gte15': 'gte18'}.get(v, v + '_loc6') if loc6 else v}{OUTTAG}_minor.csv"
        if not loc6:
            raise SystemExit("five-location tables are retired; build with --loc6 (or --validate to check against them)")
        if os.path.exists(f) and not force:
            if same(pd.read_csv(f, dtype={"founder": str}), D): print(f"{v}: {msg}; identical to the existing {os.path.basename(f)}"); continue
            raise SystemExit(f"{v}: not overwriting a table that differs -- inspect, then rerun with --write")
        D.to_csv(f, index=False); print(f"{v}: {msg}; wrote {os.path.basename(f)}")


if __name__ == "__main__":
    main()
