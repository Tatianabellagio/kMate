#!/usr/bin/env python
"""Benchmark of A. thaliana TE libraries -- scoring (inputs: `_bench_te_libs_prep.py`, runs: `_submit_bench_te_libs.sh`).

Same queries, same RepeatMasker protocol for every library. TE hits = every RepeatMasker hit whose class is not
Simple_repeat / Low_complexity / Satellite / rDNA / Cent (the classification's rule); coverage is the union of
hit intervals.

On the 18,418 passing SV events (insertions: ALT; deletions: REF):
  te_Mb            sequence masked as TE                                         sensitivity
  pct_ge50         events at least half TE
  added_vs_comb    TE bp the library masks that the combined (TAIR10 + RepBase) library does not, % of the
                   sequence the combined library leaves unmasked                  what it would add
  recall_rep       of insertions with >= 5 near-full copies elsewhere in Col-0 (`insertion_gene_cargo.csv`,
                   copies50; a repeat by copy number, whatever any library says), % called at least half TE
  pct_unknown      % of TE-masked bp whose hit class is unknown (no superfamily)   labelling
  pct_whole        of events the library calls >= 80% TE, % where ONE family covers >= 80% of the event --
                   an element called whole rather than as fragments of several entries   consensus quality
  div_median       bp-weighted median divergence of the hits from the library sequence  consensus quality
On the negative control (3,000 TE-free Col-0 protein-coding CDS):
  cds_pct_bp       % of CDS bp masked as TE                                         false positives
  cds_genes_ge20   CDS with >= 20% masked as TE

Env: basic. Writes results/sv_adaptive/te_lib_bench/benchmark.csv and prints the table.
"""
import os
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SA = f"{HERE}/results/sv_adaptive"
BD = f"{SA}/te_lib_bench"
LIBS = ["tair10_longest", "repbase", "combined", "kang_full", "kang_denovo", "splitreader", "tair10_copies",
        "repbase_app", "combined_app"]
CHR = [f"Chr{i}" for i in range(1, 6)]
NONTE = ("Simple_repeat", "Low_complexity", "Satellite", "rDNA", "Cent", "repeat/unknown")


def read_out(path):
    rows = []
    for line in open(path):
        f = line.split()
        if len(f) < 11 or not f[0].isdigit():
            continue
        rows.append((f[4], int(f[5]), int(f[6]), float(f[1]), f[9], f[10]))
    D = pd.DataFrame(rows, columns=["id", "qs", "qe", "div", "fam", "cls"])
    return D[~D.cls.str.startswith(NONTE)]


def lens(path):
    L = {}; cur = None
    for line in open(path):
        if line[0] == ">": cur = line[1:].strip(); L[cur] = 0
        else: L[cur] += len(line.strip())
    return L


def union(iv):
    iv = sorted(iv); out = []
    for s, e in iv:
        if out and s <= out[-1][1] + 1: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return out


def ulen(iv):
    return sum(e - s + 1 for s, e in union(iv))


def per_seq(D):
    return {i: list(zip(d.qs, d.qe)) for i, d in D.groupby("id")}


def main():
    L = {}
    for c in CHR: L.update(lens(f"{BD}/queries/{c}.fa"))
    LC = lens(f"{BD}/queries/cds.fa")
    tot = sum(L.values())
    G = pd.read_csv(f"{SA}/insertion_gene_cargo.csv", usecols=["key", "copies50", "passes"])
    rep = set(G[(G.copies50 >= 5) & G.passes].key.str.replace("|", "_", regex=False)) & set(L)
    H = {}
    for lb in LIBS:
        H[lb] = pd.concat([read_out(f"{BD}/{lb}/{c}/{c}.fa.out") for c in CHR], ignore_index=True)
    comb = per_seq(H["combined"])
    comb_bp = {i: ulen(v) for i, v in comb.items()}
    unmasked = tot - sum(comb_bp.values())
    rows = []
    for lb in LIBS:
        D = H[lb]; S = per_seq(D)
        cov = {i: ulen(v) for i, v in S.items()}
        frac = {i: cov.get(i, 0) / L[i] for i in L}
        added = sum(ulen(S.get(i, []) + comb.get(i, [])) - comb_bp.get(i, 0) for i in L)
        D = D.assign(bp=D.qe - D.qs + 1)
        unk = D.cls.str.contains("nknown") | ~D.cls.str.contains("/")
        whole = []
        for i, d in D.groupby("id"):
            if frac[i] >= .8:
                top = max(ulen(list(zip(x.qs, x.qe))) for _, x in d.groupby("fam"))
                whole.append(top / L[i] >= .8)
        dv = D.sort_values("div"); cw = dv.bp.cumsum()
        C = read_out(f"{BD}/{lb}/cds/cds.fa.out"); SC = per_seq(C)
        cc = {i: ulen(v) for i, v in SC.items()}
        rows.append(dict(library=lb, te_Mb=sum(cov.values()) / 1e6, pct_bp=100 * sum(cov.values()) / tot,
                         pct_ge50=100 * np.mean([v >= .5 for v in frac.values()]),
                         added_vs_comb=100 * added / unmasked,
                         recall_rep=100 * np.mean([frac[i] >= .5 for i in rep]),
                         pct_unknown=100 * D.bp[unk].sum() / D.bp.sum(),
                         pct_whole=100 * np.mean(whole) if whole else np.nan,
                         div_median=float(dv["div"].iloc[np.searchsorted(cw, cw.iloc[-1] / 2)]),
                         cds_pct_bp=100 * sum(cc.values()) / sum(LC.values()),
                         cds_genes_ge20=int(sum(cc.get(i, 0) / LC[i] >= .2 for i in LC))))
    R = pd.DataFrame(rows).set_index("library")
    R.to_csv(f"{BD}/benchmark.csv")
    print(f"queries: {len(L):,} passing SV events ({tot / 1e6:.1f} Mb); library-free repeat set (>= 5 Col-0 copies): "
          f"{len(rep):,} insertions; CDS negative control: {len(LC):,} genes ({sum(LC.values()) / 1e6:.2f} Mb)\n")
    pd.set_option("display.width", 200)
    print(R.round(2).to_string())


if __name__ == "__main__":
    main()
