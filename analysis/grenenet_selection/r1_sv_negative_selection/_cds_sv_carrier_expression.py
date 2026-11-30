#!/usr/bin/env python
"""Expression of genes with a coding SV, measured in the accessions that do and do not carry it.

`sv_cds_genes.ipynb` §2 compared each gene's mean expression over all 1001 Genomes rosette samples. That mean
includes the accessions carrying the SV, where the gene may be deleted or broken. This uses the founders whose
expression was measured, with their genotypes, to separate the two:

  clean metric   per gene, mean log2 expression over the founders that do NOT carry the event's MINOR allele (a gene
                 with a coding SV), or over all founders with expression (every other protein-coding gene)
  presence test  per (gene, SV event) pair, mean log2 expression of founders WITH the segment minus founders WITHOUT
                 it (diff_pa). An SV is a presence/absence polymorphism; nothing here uses Col-0.
  membership     cds_sv_pair_membership.npz: per pair, the expression of every founder and whether it has the segment
                 (1), lacks it (0) or is not used (-1), for the kinship-adjusted test (`_cds_sv_expression_lmm.py`).

Expression: 1001 Genomes rosette transcriptome by the project's one rule (`lib.expression`: the lab's length-normalised,
batch-corrected CPM, batch MU dropped, 0 CPM kept, replicates averaged per accession on the CPM scale; `_export_1001t_cpm.R`),
as log2(CPM + 1). 107 of the 231 founders have expression.
Events: the burden model's passing SV events (called in >= 90% of founders, >= 2 carriers of the minor allele) located in
CDS (catalogue `context`), assigned to every gene whose CDS contains one of their flanking bases (the pairs of
`_sv_cds_genes.py`, cds_sv_event_genes.csv).
Carriers / called: the master founder x event matrix sv_event_carriers.npz (`_sv_event_carriers.py`: union over the event's
alleles; minor allele = the non-Col-0 allele if its frequency among the called founders is <= 0.5, else Col-0's), as the
burden build. Presence = the non-Col-0 allele of an insertion, the Col-0 allele of a deletion.
Content from the master tables: TE = sv_event_classes.csv `te` (at least half of the segment masked as TE); cls5 = the 5
groups of sv_event_gcargo.csv.

Env: basic. Compute node. Writes results/sv_adaptive/cds_sv_carrier_expression_pairs.csv (one row per gene x event)
and cds_sv_gene_expression_noncarriers.csv (one row per protein-coding gene).
"""
import os, sys
import numpy as np, pandas as pd, scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import lib

SA = lib.SV_ADAPTIVE                     # the panel version's SV layer (KMATE_PANEL; arch3: results/sv_adaptive)
OUT = SA


def main():
    # ---- expression, accession means, founders only --------------------------------------------------------
    # the project's one expression rule (`lib.expression`), log2(CPM + 1)
    fo = [str(x) for x in np.load(f"{lib.var_pa_prefix('chr1')}.meta.npz", allow_pickle=True)["founders"]]
    X = np.log2(lib.expression(accessions=fo) + 1); FX = list(X.columns)
    print(f"expression: {X.shape[0]:,} genes x {len(FX)} founders with 1001T rosette expression", flush=True)
    # ---- passing coding events -> genes ----------------------------------------------------------------------
    C = pd.read_csv(f"{SA}/sv_event_catalog.csv")
    C = C[C.passes & (C.context == "CDS")]
    E = C.merge(pd.read_csv(f"{SA}/sv_event_classes.csv", usecols=["key", "te"]), on="key", how="left", validate="1:1") \
         .merge(pd.read_csv(f"{SA}/sv_event_gcargo.csv", usecols=["key", "cls5"]), on="key", how="left", validate="1:1")
    assert len(E) == len(C) and E.te.notna().all() and E.cls5.notna().all(), "passing CDS events without a class"
    E["content"] = np.where(E.te.astype(bool), "TE", "non-TE")
    P = pd.read_csv(f"{SA}/cds_sv_event_genes.csv").merge(E[["key", "chrom", "kind", "content", "cls5", "size_bp"]], on="key")   # `_sv_cds_genes.py`
    GN = set(pd.read_csv(f"{SA}/cds_sv_genes.csv", usecols=["gene"]).gene)
    assert P.key.nunique() == len(E) and P.gene.isin(GN).all(), "event x gene pairs differ from this script's events / genes"
    print(f"passing coding events {len(E):,}; gene x event pairs {len(P):,} in {P.gene.nunique():,} genes", flush=True)
    # ---- minor-allele carriers / called per event: the master matrix (events x founders) ----------------------
    Z = np.load(f"{SA}/sv_event_carriers.npz", allow_pickle=True)
    shape = tuple(Z["shape"]); zrow = pd.Series(np.arange(shape[0]), index=Z["key"])
    MN = sp.csr_matrix((Z["minor_data"], Z["minor_indices"], Z["minor_indptr"]), shape=shape)
    CL = sp.csr_matrix((Z["called_data"], Z["called_indices"], Z["called_indptr"]), shape=shape)
    zf = pd.Series(np.arange(shape[1]), index=Z["founder"].astype(str)).reindex(fo).to_numpy(); assert not np.isnan(zf).any()
    minor, cal, car = {}, {}, {}
    for k in E.key:
        i = zrow[k]; mn = MN[i].toarray().ravel()[zf] > 0; cl = CL[i].toarray().ravel()[zf] > 0
        minor[k], cal[k] = mn, cl
        car[k] = mn if Z["minor_nonref"][i] else (cl & ~mn)              # carriers of the non-Col-0 allele
    fidx = {f: i for i, f in enumerate(fo)}; xi = np.array([fidx[f] for f in FX])
    kind_of = dict(zip(E.key, E.kind))
    def presence(k):                                                # founders with the segment: ins carriers, del non-carriers
        return car[k] if kind_of[k] == "ins" else (cal[k] & ~car[k])
    # ---- presence test ---------------------------------------------------------------------------------------
    rows, MEM, YY = [], [], []
    for r in P.itertuples():
        if r.gene not in X.index:
            continue
        v = X.loc[r.gene].to_numpy(float); pr = presence(r.key)[xi]; ab = cal[r.key][xi] & ~pr
        ok = ~np.isnan(v)
        pv, av = v[pr & ok], v[ab & ok]
        mem = np.full(len(FX), -1, np.int8); mem[pr & ok] = 1; mem[ab & ok] = 0
        MEM.append(mem); YY.append(v)
        rows.append(dict(key=r.key, gene=r.gene, kind=r.kind, content=r.content, cls5=r.cls5, size_bp=r.size_bp,
                         n_pres_expr=len(pv), n_abs_expr=len(av),
                         mean_pres=pv.mean() if len(pv) else np.nan, mean_abs=av.mean() if len(av) else np.nan,
                         off_pres=(pv < 1).mean() if len(pv) else np.nan, off_abs=(av < 1).mean() if len(av) else np.nan,
                         pres_freq=presence(r.key).sum() / cal[r.key].sum()))
    T = pd.DataFrame(rows); T["diff_pa"] = T.mean_pres - T.mean_abs
    T["minor_is_presence"] = T.pres_freq <= 0.5
    os.makedirs(OUT, exist_ok=True); T.to_csv(f"{OUT}/cds_sv_carrier_expression_pairs.csv", index=False)
    np.savez_compressed(f"{OUT}/cds_sv_pair_membership.npz", founders=np.array(FX), member=np.array(MEM), expr=np.array(YY),
                        key=T.key.to_numpy(), gene=T.gene.to_numpy())
    # ---- clean gene-level metric -----------------------------------------------------------------------------
    hitcar = {}
    for gid, d in P.groupby("gene"):
        m = np.zeros(len(FX), bool)
        for k in d.key:
            m |= minor[k][xi]
        hitcar[gid] = m
    G = pd.read_csv(f"{SA}/cds_sv_genes.csv", usecols=["gene", "cds_len", "n_events", "n_TE", "n_nonTE"])
    G = G[G.gene.isin(X.index)].copy()
    XX = X.loc[G.gene].to_numpy(float)
    nc = np.array([np.nanmean(np.where(hitcar[gid], np.nan, row)) if gid in hitcar else np.nanmean(row)
                   for gid, row in zip(G.gene, XX)])
    G["mean_noncarrier_founders"] = nc
    G["mean_all_founders"] = np.nanmean(XX, axis=1)
    G["hit"] = G.gene.isin(hitcar)
    G.to_csv(f"{OUT}/cds_sv_gene_expression_noncarriers.csv", index=False)
    v = T.dropna(subset=["diff_pa"])
    print(f"\ngene x event pairs with expression in >= 1 founder with and >= 1 without the segment: {len(v):,}")
    print(f"founders with the segment express less: {100 * (v['diff_pa'] < 0).mean():.1f}% of pairs; median difference {v['diff_pa'].median():.3f} log2")
    print(f"clean metric: hit genes, mean over non-carrier founders {G[G.hit].mean_noncarrier_founders.mean():.3f}; "
          f"other genes {G[~G.hit].mean_noncarrier_founders.mean():.3f}")


if __name__ == "__main__":
    main()
