#!/usr/bin/env python
"""What does a pangenome-derived TE library add to our classification? (see `_kang_lib_prep.py`)

For each of the 18,418 passing SV events (representative record; ALT of insertions, REF of deletions):
  old   TE-class hits of our classification (raw RepeatMasker .out, combined TAIR10 + RepBase, -s),
        exactly as `_te_classify.py` counts them
  new   hits of the 276 Kang et al. 2023 de novo families (same protocol)
  both  union of the two
TE classes exclude simple repeat / low complexity / satellite, plus the Kang library's own non-TE classes
(Satellite, Cent, rDNA, repeat/unknown). Spans are unions of hit intervals over the sequence length;
`cargo` uses the classification's cut-offs. Reports: added TE bp outside the old coverage, cargo transitions
overall / by location / by direction, the contributing de novo families, and the coding events whose TE
call changes.

Env: basic. Writes results/sv_adaptive/kang_lib_test/{event_compare.csv,family_contrib.csv}.
"""
import os
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SA = f"{HERE}/results/sv_adaptive"
D = f"{SA}/kang_lib_test"
RM_SUB = os.environ.get("RM_SUB", "rm")            # another library's run on the same queries (_submit_kang_lib.sh)
TAG = "" if RM_SUB == "rm" else "_" + RM_SUB.replace("rm_", "")
CHROMS = [f"Chr{i}" for i in range(1, 6)]
NONTE_OLD = {"Simple_repeat", "Low_complexity", "Satellite"}
NONTE_NEW_PREFIX = ("Satellite", "Cent", "rDNA", "repeat", "Simple_repeat", "Low_complexity")


def read_out(path):
    rows = []
    for line in open(path):
        f = line.split()
        if len(f) < 11 or not f[0].isdigit():
            continue
        rows.append((f[4], int(f[5]), int(f[6]), f[9], f[10]))
    return pd.DataFrame(rows, columns=["id", "qs", "qe", "family", "cls"])


def union_len(iv):
    if not iv:
        return 0
    iv = sorted(iv); tot = 0; s0, e0 = iv[0]
    for s, e in iv[1:]:
        if s <= e0 + 1: e0 = max(e0, e)
        else: tot += e0 - s0 + 1; s0, e0 = s, e
    return tot + e0 - s0 + 1


def lab(f):
    return "te_full" if f >= .8 else "te_most" if f >= .5 else "te_partial" if f >= .2 else "te_trace" if f > 0 else "non_te"


def main():
    ids, L = [], {}
    for c in CHROMS:
        for line in open(f"{D}/{c}/query.fa"):
            if line[0] == ">": cur = line[1:].strip(); ids.append(cur); L[cur] = 0
            else: L[cur] += len(line.strip())
    want = set(ids)
    old = pd.concat([read_out(f"{SA}/graffite/{src}/{c}/repeatmasker_dir/indels.fa.out")
                     for c in CHROMS for src in ("raw", "skipped")], ignore_index=True)
    old = old[old.id.isin(want) & ~old.cls.isin(NONTE_OLD)]
    new = pd.concat([read_out(f"{D}/{c}/{RM_SUB}/query.fa.out") for c in CHROMS], ignore_index=True)
    new = new[~new.cls.str.startswith(NONTE_NEW_PREFIX)]
    OI = old.groupby("id").apply(lambda d: list(zip(d.qs, d.qe))).to_dict()
    NI = new.groupby("id").apply(lambda d: list(zip(d.qs, d.qe))).to_dict()
    rows = []
    for i in ids:
        o, n = OI.get(i, []), NI.get(i, [])
        bo, bb = union_len(o), union_len(o + n)
        rows.append(dict(id=i, seq_len=L[i], te_bp_old=bo, te_bp_both=bb, added_bp=bb - bo,
                         span_old=min(bo / L[i], 1), span_both=min(bb / L[i], 1)))
    E = pd.DataFrame(rows)
    E["cargo_old"] = E.span_old.map(lab); E["cargo_both"] = E.span_both.map(lab)
    E["key"] = E.id.str.replace("_", "|", n=1)
    R = pd.read_csv(f"{SA}/graffite/sv_repeat_class_records.csv", usecols=["key", "span_te", "cargo", "kind"])
    E = E.merge(R, on="key")
    agree = (E.cargo_old == E.cargo).mean()
    print(f"events {len(E):,}; reproduces the classification's cargo for {100 * agree:.2f}% (sanity check)")
    C = pd.read_csv(f"{SA}/sv_event_catalog.csv", usecols=["key", "L_CDS", "L_UTR", "L_intron", "L_promoter"])
    E = E.merge(C, on="key")
    E["loc"] = np.select([E.L_CDS, E.L_UTR, E.L_intron, E.L_promoter], ["CDS", "UTR", "intron", "promoter"], "intergenic")
    E["TE_old"] = E.cargo_old.isin(["te_full", "te_most"]); E["TE_both"] = E.cargo_both.isin(["te_full", "te_most"])
    E.to_csv(f"{D}/event_compare{TAG}.csv", index=False)

    tot = E.seq_len.sum(); un = (E.seq_len - E.te_bp_old).sum()
    print(f"\nsequence: {tot / 1e6:.1f} Mb; TE-masked by our library {E.te_bp_old.sum() / 1e6:.2f} Mb "
          f"({100 * E.te_bp_old.sum() / tot:.1f}%); unmasked {un / 1e6:.2f} Mb")
    print(f"added by the tested library ({RM_SUB}): {E.added_bp.sum() / 1e6:.3f} Mb = {100 * E.added_bp.sum() / un:.2f}% of the "
          f"previously unmasked sequence; events gaining any TE bp: {int((E.added_bp > 0).sum()):,}")
    order = ["te_full", "te_most", "te_partial", "te_trace", "non_te"]
    print("\ncargo transitions (rows = our library, columns = with the de novo families added):")
    print(pd.crosstab(E.cargo_old, E.cargo_both).reindex(index=order, columns=order).fillna(0).astype(int).to_string())
    print("\nat-least-half-TE calls, by location and direction:  our library -> with de novo  (gained)")
    for (k, l), d in E.groupby(["kind", "loc"]):
        print(f"  {k} {l:11s} {int(d.TE_old.sum()):5d} -> {int(d.TE_both.sum()):5d}   (+{int((d.TE_both & ~d.TE_old).sum())})  of {len(d):,}")
    # which de novo families add sequence outside the old coverage
    contrib = []
    for fam, d in new.groupby(["family", "cls"]):
        add = 0; ev = 0
        for i, g in d.groupby("id"):
            o = OI.get(i, []); a = union_len(o + list(zip(g.qs, g.qe))) - union_len(o)
            add += a; ev += a > 0
        contrib.append(dict(family=fam[0], cls=fam[1], events_hit=d.id.nunique(), events_gaining=ev, added_bp=add))
    F = pd.DataFrame(contrib).sort_values("added_bp", ascending=False)
    F.to_csv(f"{D}/family_contrib{TAG}.csv", index=False)
    print(f"\ntested-library families with any hit: {len(F)}; adding any new bp: {int((F.added_bp > 0).sum())}")
    print(F.head(15).to_string(index=False))
    g = E[(E["loc"] == "CDS") & (E.TE_both != E.TE_old)]
    print(f"\nCODING events whose TE call changes: {len(g)} (of {int((E['loc'] == 'CDS').sum())})")
    if len(g):
        nh = new[new.id.isin(g.id)].groupby("id").agg(families=("family", lambda s: ";".join(sorted(set(s)))),
                                                     classes=("cls", lambda s: ";".join(sorted(set(s)))))
        print(g.merge(nh, left_on="id", right_index=True, how="left")[
            ["id", "kind", "seq_len", "span_old", "span_both", "families", "classes"]].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
