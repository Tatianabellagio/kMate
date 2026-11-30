#!/usr/bin/env python
"""Turn RepeatMasker output on the inserted sequences into a per-insertion cargo table.

Replaces the best-single-HSP call in `_insertion_vs_tair10.py`. Three differences that matter:

  GRADED, NOT BINARY   the old call labelled an insertion `te_derived` if the midpoint of its best
                       dc-megablast hit fell inside a TAIR10 transposable_element. Here we keep the
                       FRACTION of the insertion covered by TE, which separates a whole element from a
                       sequence that merely carries a fragment of one.
  UNION OF HITS        an LTR element is reported by RepeatMasker as separate 5' LTR / internal / 3' LTR
                       hits. Coverage is computed on the UNION of hit intervals, so the element is scored
                       once rather than three times, and overlapping hits are not double counted.
  LIBRARY, NOT LOCUS   the question is "is this sequence a TE" (RepeatMasker against a curated library),
                       not "is this sequence present elsewhere in Col-0" (the old blast-vs-TAIR10 test).
                       On the model's insertions the combined TAIR10+RepBase library masks 76.8% of
                       inserted bases, against 61.0% for the TAIR10-only library.

Classes, by the fraction of the insertion masked as TE:
  te_full     >= 0.80   a whole mobile element -- the same threshold GraffiTE uses to call a pME
  te_most     >= 0.50
  te_partial  >= 0.20
  te_trace     > 0
  non_te      == 0

Env: basic. Reads results/sv_adaptive/rm_cargo/<tag>/*.out, writes rm_cargo_<tag>.csv next to them.
"""
import os, sys, glob
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = f"{HERE}/results/sv_adaptive"
TAG = os.environ.get("RM_TAG", "combined")
SRC = os.environ.get("RM_OUT", f"{OUT}/rm_cargo/{TAG}")


def parse(path):
    """RepeatMasker .out -> (query, qstart, qend, family, class, divergence)"""
    rows = []
    with open(path) as fh:
        for line in fh:
            f = line.split()
            if len(f) < 11 or not f[0].isdigit():
                continue                                  # header and blank lines
            q, qs, qe = f[4], int(f[5]), int(f[6])
            rows.append((q, qs, qe, f[9], f[10], float(f[1])))
    return rows


def union_len(iv):
    iv = sorted(iv)
    tot, cur_s, cur_e = 0, None, None
    for s, e in iv:
        if cur_s is None:
            cur_s, cur_e = s, e
        elif s <= cur_e + 1:
            cur_e = max(cur_e, e)
        else:
            tot += cur_e - cur_s + 1
            cur_s, cur_e = s, e
    if cur_s is not None:
        tot += cur_e - cur_s + 1
    return tot


def main():
    outs = sorted(glob.glob(f"{SRC}/**/*.out", recursive=True))
    outs = [o for o in outs if not o.endswith(".out.gff")]
    print(f"[{TAG}] {len(outs)} RepeatMasker .out files", flush=True)
    hits = []
    for o in outs:
        r = parse(o)
        print(f"  {os.path.basename(o)}: {len(r):,} hits", flush=True)
        hits += r
    H = pd.DataFrame(hits, columns=["key", "qs", "qe", "family", "rmclass", "div"])
    H["len"] = H.qe - H.qs + 1

    # insertion lengths come from the catalogue, not the hits: an insertion with no hit at all must
    # still appear, with masked fraction 0
    cat = pd.read_csv(f"{OUT}/sv_event_catalog.csv")
    size = dict(zip(cat.key, cat.size_bp))
    ctx = pd.read_csv(f"{OUT}/insertion_context.csv")
    ctx["key"] = ctx.chrom + "|" + ctx.rec.astype(str)
    size.update(dict(zip(ctx.key, ctx["size"])))

    # only the sequences actually submitted to RepeatMasker belong in the table. Taking the key list
    # from the catalogue instead would silently add every insertion that was never masked as "non_te".
    qglob = os.environ.get("RM_FASTA", f"{SRC}/query.fa")
    qfiles = sorted(glob.glob(qglob))
    assert qfiles, f"no query FASTA matched {qglob}"
    analysed = set()
    for q in qfiles:
        for line in open(q):
            if line[0] == ">":
                analysed.add(line[1:].strip())
    print(f"  sequences submitted to RepeatMasker: {len(analysed):,}", flush=True)
    H = H[H.key.isin(analysed)]

    rows = []
    for k, g in H.groupby("key", sort=False):
        L = size.get(k, np.nan)
        cov = union_len(list(zip(g.qs, g.qe)))
        fam = g.groupby("family")["len"].sum().idxmax()   # the family covering the most of this insertion
        gf = g[g["family"] == fam]
        rows.append(dict(key=k, size=L, te_bp=cov,
                         te_frac=min(cov / L, 1.0) if L and L > 0 else np.nan,
                         family=fam, cls=gf["rmclass"].iloc[0], div=float(gf["div"].min()),
                         n_families=g.family.nunique(), n_hits=len(g)))
    R = pd.DataFrame(rows)
    # insertions with no hit at all
    seen = set(R.key)
    miss = [k for k in analysed if k not in seen]
    print(f"  insertions with at least one hit: {len(R):,}", flush=True)
    R = pd.concat([R, pd.DataFrame(dict(key=miss, size=[size[k] for k in miss], te_bp=0,
                                        te_frac=0.0, family="", cls="", div=np.nan,
                                        n_families=0, n_hits=0))], ignore_index=True)

    def lab(f):
        if f >= 0.80: return "te_full"
        if f >= 0.50: return "te_most"
        if f >= 0.20: return "te_partial"
        if f > 0:     return "te_trace"
        return "non_te"
    R["cargo"] = R.te_frac.map(lab)
    dst = f"{OUT}/rm_cargo_{TAG}.csv"
    R.to_csv(dst, index=False)
    print(f"\nwrote {dst}  ({len(R):,} insertions)\n")
    print(R.cargo.value_counts().to_string())
    print(f"\nmasked fraction of inserted sequence: "
          f"{100*R.te_bp.sum()/R['size'].sum():.2f}%")


if __name__ == "__main__":
    main()
