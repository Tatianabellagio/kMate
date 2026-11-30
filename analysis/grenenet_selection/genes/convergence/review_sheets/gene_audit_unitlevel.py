#!/usr/bin/env python
"""Read-only, explicit arch3v2 paths. The audit table's GEA fields came from gene-level columns of the v2 list; here they are per unit, the row's own variant.
Also founder carriers and called as the union over the event's records from var_pa (positional), the carrier-expression row for that exact
variant where one exists, and the unit's garden gradient on its own best axis. Writes audit/gene_audit_unitlevel.csv."""
import numpy as np, pandas as pd, scipy.sparse as sp
G = "/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection"; GN = f"{G}/genes"; H = f"{GN}/convergence/review_sheets/audit"
T = pd.read_csv(f"{H}/gene_audit_table_ordered.csv")
Pl = pd.read_csv(f"{GN}/convergence/results_arch3v2/candidate_list_v2_events_cr50/gea_pool.csv", low_memory=False).drop_duplicates("unit").set_index("unit")
E = f"{GN}/convergence/event_gea/cr50_arch3v2"
Un = pd.read_csv(f"{E}/nonsnp_gen9_units.csv"); col = pd.Series(Un.index, index=Un.unit)
dp = np.load(f"{E}/nonsnp_gen9_dp.npy", mmap_mode="r")
Pm = pd.read_csv(f"{G}/r2_gea_nonsnp/phase1_replication/results/class_matrices_cr50_arch3v2/gen9.pools.csv")
Uz = np.load(f"{G}/r1_sv_negative_selection/results/sv_adaptive_arch3v2/nonsnp_event_units.npz"); idx = np.load(f"{G}/common/results/af_store_arch3v2/index_nonsnp.npz", allow_pickle=True)
ch = idx["chrom"].astype(str)
CE = pd.read_csv(f"{GN}/convergence/results_arch3v2/carrier_expression_test.csv")
panel = {}
def pan(c):
    if c not in panel:
        b = f"/global/scratch/projects/fc_moilab/tbellg/kmate/panel/arch3v2/chr{c[3:]}/var_pa_231_arch3v2_chr{c[3:]}"
        m = np.load(f"{b}.meta.npz", allow_pickle=True); rl, al = m["ref_len"].astype(int), m["alt_len"].astype(int)
        w = np.where(ch == c)[0]; ns = np.where(~((rl == 1) & (al == 1)))[0]; assert len(w) == len(ns)
        panel[c] = (w[0], ns, sp.load_npz(f"{b}.var_pa.npz").tocsc(), sp.load_npz(f"{b}.var_called.npz").tocsc())
    return panel[c]
rows = []
for r in T.itertuples():
    d = dict(name=r.name)
    if pd.isna(r.unit):
        rows.append(d); continue
    u = int(r.unit)
    if u in Pl.index:
        p = Pl.loc[u]
        d.update(u_nlp=p.best_nlp, u_axis=p.best_axis, u_n_axes=p.n_axes, u_clusters=p.n_clusters, u_has_clean=p.has_clean_axis, u_lam=p.best_lam, u_MAF=p.MAF, u_axes=p.sig_axes, u_vclass=p.vclass, u_size=p.size)
    rep = int(Uz["rep"][u]); c = ch[rep]; off, ns, PA, CA = pan(c)
    recs = ns[Uz["indices"][Uz["indptr"][u]:Uz["indptr"][u + 1]] - off]
    a = np.asarray(PA[:, recs].sum(1)).ravel() > 0; k = np.asarray(CA[:, recs].sum(1)).ravel() > 0
    d.update(u_carriers=int(a.sum()), u_called=int(k.sum()), u_records=len(recs), u_chrom=c, u_pos=int(idx["pos"][rep]))
    ce = CE[(CE.gene == r.gene) & (CE.pos == d["u_pos"])]
    if len(ce):
        e = ce.iloc[0]; d.update(ce_n_car=e.n_car_expr, ce_n_ref=e.n_ref_expr, ce_fold=e.fold, ce_p=e.p_gene, ce_p_emp=e.p_emp, ce_status=e.status)
    ax = d.get("u_axis")
    if u in col.index and ax in Pm.columns:
        g = Pm.assign(x=np.asarray(dp[:, col[u]], float)).groupby("site").agg(x=("x", "mean"), a=(ax, "first"))
        d["u_r"] = np.corrcoef(g.x, g.a)[0, 1]
        d["u_r_loo"] = min((np.corrcoef(g.x.drop(s), g.a.drop(s))[0, 1] for s in g.index), key=abs)
    rows.append(d)
pd.DataFrame(rows).to_csv(f"{H}/gene_audit_unitlevel.csv", index=False)
print(pd.DataFrame(rows).describe().T.round(2).to_string())
