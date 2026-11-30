#!/usr/bin/env python
"""Follow-up to _cds_genes_classes.py, the checks a reader would ask for once F-box genes stand out.

  thinned     tandem clusters reduced to ONE RANDOM member (keeping that gene's own hit status, 500 random thinnings), so a cluster has
              no larger target than a single gene.
  subfamily   the F-box signal, split: the whole class, PANTHER family PTHR31111 alone, and the class without it, under every null.
  within      inside a class, do the genes that carry an SV differ from those that do not? Rosette expression and piN/piS, with a
              Mann-Whitney test. If carriers look like the rest of the family, those signatures belong to the family and not to carrying
              an SV.
  who         what the TE-content coding SV genes are: PANTHER family ranks, annotation status, TE-like coding sequence, biotype.

Env: basic. Writes results/sv_adaptive{VSUF}/gene_classes/. Compute node, minutes.
"""
import os, sys
import numpy as np, pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(HERE))
import lib
import _cds_genes_classes as C

N_THIN, SEED, SETS = 500, 1, ("TE", "non-TE", "TE, common", "non-TE, common")


def clusters_of(G, members, gap=10):
    order = G.assign(_i=np.arange(len(G))).sort_values("gene")
    idx = order._i.to_numpy(); mem = members[idx]; pos = np.flatnonzero(mem); ids = idx[mem]; chrom = order.gene.str[:3].to_numpy()
    out, cur = [], []
    for k in range(len(pos)):
        if cur and (pos[k] - pos[k - 1] > gap + 1 or chrom[pos[k]] != chrom[pos[k - 1]]):
            out.append(cur); cur = []
        cur.append(ids[k])
    return out + ([cur] if cur else [])


def main():
    G, _ = C.gene_table(); go_depth = C.load_go(G)[3]; ST = C.strata(G, go_depth)
    ip, pf, pt, annotated = C.load_xrefs(G)
    u = G.gene.isin(annotated).to_numpy()
    end = lambda *ids: [k for k in ip if k.endswith(ids)]
    M = {lab: G.gene.isin(set().union(*[ip[k] for k in end(*ids)])).to_numpy() & u for lab, ids in
         {"F-box": ("IPR001810", "IPR036047"), "NB-ARC": ("IPR002182",), "LRR": ("IPR001611", "IPR032675", "IPR003591"), "protein kinase": ("IPR000719", "IPR011009")}.items()}
    rng = np.random.default_rng(SEED)
    rows = []
    for lab, m in (M.items() if "--who-only" not in sys.argv else ()):
        cl = clusters_of(G, m)
        sizes = np.array([len(c) for c in cl])
        for s in SETS:
            hit = G[f"hit:{s}"].to_numpy()
            ncl_hit = sum(hit[c].any() for c in cl)
            for nl in ("length", "length_expr_te"):
                st = ST[nl]; res = []
                for _ in range(N_THIN):
                    keep = u.copy()
                    for c in cl:
                        if len(c) > 1:
                            keep[c] = False; keep[rng.choice(c)] = True
                    o, e, p = C.exact(m[keep], hit[keep], st[keep]); res.append((o, e, p))
                r = np.array(res)
                rows.append(dict(cls=lab, set=s, null=nl, genes=int(m.sum()), clusters=len(cl), largest=int(sizes.max()), multi_gene_clusters=int((sizes > 1).sum()),
                                 hit_genes=int((m & hit).sum()), hit_clusters=int(ncl_hit), obs_median=np.median(r[:, 0]), exp_median=np.median(r[:, 1]),
                                 ratio_median=np.median(r[:, 0] / r[:, 1]), ratio_lo=np.quantile(r[:, 0] / r[:, 1], .025), ratio_hi=np.quantile(r[:, 0] / r[:, 1], .975),
                                 p_median=np.median(r[:, 2]), frac_p05=(r[:, 2] < 0.05).mean()))
        print(lab, "done", flush=True)
    if rows:
        pd.DataFrame(rows).to_csv(f"{C.OUT}/cds_class_thinned.csv", index=False)

    # the F-box signal, split by the PANTHER family that dominates it
    P1 = next(k for k in pt if k.endswith("PTHR31111"))
    pm = G.gene.isin(pt[P1]).to_numpy() & u
    F = M["F-box"]
    sub = {"F-box": F, "PTHR31111": pm, "F-box in PTHR31111": F & pm, "F-box without PTHR31111": F & ~pm}
    rows = []
    for lab, m in sub.items():
        cl = clusters_of(G, m)
        for s in SETS:
            hit = G[f"hit:{s}"].to_numpy()
            for nl in ("length", "length_expr", "length_expr20", "length_expr_te"):
                o, e, p = C.exact(m[u], hit[u], ST[nl][u])
                rows.append(dict(cls=lab, set=s, null=nl, genes=int(m.sum()), clusters=len(cl), hit_clusters=int(sum(hit[c].any() for c in cl)), obs=o, exp=e, ratio=o / e, p=p))
    pd.DataFrame(rows).to_csv(f"{C.OUT}/cds_class_subfamily.csv", index=False)
    print("PANTHER family:", P1, "genes", int(pm.sum()), "of them F-box", int((pm & F).sum()), flush=True)
    E = pd.read_csv(f"{C.SA}/cds_sv_event_genes.csv").merge(pd.read_csv(f"{C.SA}/sv_event_classes.csv", usecols=["key", "te", "kind", "size_bp", "te_superfamily", "te_family"]), on="key", validate="m:1")
    E = E.merge(pd.read_csv(f"{C.SA}/sv_event_catalog.csv", usecols=["key", "n_carriers", "n_called"]), on="key", validate="m:1")
    E = E[E.te & E.gene.isin(G.gene[pm])]
    E.sort_values("gene").to_csv(f"{C.OUT}/cds_class_pthr31111_te_events.csv", index=False)
    print("TE events in the family:", len(E), "genes", E.gene.nunique(), "by superfamily", E.te_superfamily.value_counts().to_dict(), flush=True)
    print(E.sort_values("gene")[["gene", "kind", "size_bp", "te_superfamily", "te_family", "n_carriers"]].to_string(index=False), flush=True)

    # inside a class: carriers vs the rest
    EV = pd.read_csv(f"{C.SA}/cds_gene_evolution.csv")[["gene", "pnps", "pi_syn", "te_prot_cov", "cds_frac_in_te"]]
    D = G.merge(EV, on="gene", how="left", validate="1:1")
    D.loc[D.pi_syn <= 0, "pnps"] = np.nan
    rows = []
    for lab, m in list(M.items()) + [("all annotated genes", u)]:
        for s in ("TE", "non-TE", "any"):
            h = D[f"hit:{s}"].to_numpy()
            for v in ("mean_log2", "pnps"):
                a, b = D.loc[m & h, v].dropna(), D.loc[m & ~h, v].dropna()
                if len(a) >= 5 and len(b) >= 5:
                    rows.append(dict(cls=lab, set=s, measure=v, n_with=len(a), n_without=len(b), median_with=a.median(), median_without=b.median(), p=stats.mannwhitneyu(a, b).pvalue))
    pd.DataFrame(rows).to_csv(f"{C.OUT}/cds_class_within.csv", index=False)

    # who they are
    T = D[D["hit:TE"]].copy()
    bt = pd.read_csv(f"{lib.ARA_KEYS}/Araport11_Ensembl63_gene_biotype.tsv", sep="\t", header=None, names=["gene", "biotype"]).drop_duplicates("gene").set_index("gene").biotype
    famname = {}
    for k, v in pt.items():
        for g in v:
            famname.setdefault(g, []).append(k)
    T["panther"] = T.gene.map(lambda g: ";".join(famname.get(g, ["(none)"])))
    tab = T.panther.value_counts().head(40).rename_axis("panther").reset_index(name="te_genes")
    tab.to_csv(f"{C.OUT}/cds_class_who_panther.csv", index=False)
    W = dict(te_genes=len(T), no_name=int(T.name.isna().sum()), no_go=int((T.n_go == 0).sum()), te_like_cds=int(((T.te_prot_cov > 0) | (T.cds_frac_in_te > 0)).sum()),
             barely_expressed=int((T.mean_log2 < 1).sum()), expression_missing=int(T.mean_log2.isna().sum()), in_interpro=int(T.gene.isin(annotated).sum()))
    for lab, m in M.items():
        W[f"in_{lab}"] = int((m & G["hit:TE"].to_numpy()).sum())
    print(W); print("biotype of TE genes:", T.gene.map(bt).fillna("(not listed)").value_counts().to_dict()); print("biotype of all genes:", G.gene.map(bt).fillna("(not listed)").value_counts().to_dict())
    pd.Series(W).to_csv(f"{C.OUT}/cds_class_who_summary.csv", header=["n"])
    print(tab.head(25).to_string(index=False))


if __name__ == "__main__":
    main()
