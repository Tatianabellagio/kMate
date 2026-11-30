"""Read-only, explicit arch3v2 paths. Every gene folder under top_candidates, ranked and unranked, with its audit numbers from the production tables.
Unit of the audit = the gene's best unit on the v2 list, or the folder's own candidate.json unit. Writes gene_audit_table.csv to the scratchpad."""
import glob, json, os, re, sys
import numpy as np, pandas as pd
OUT = sys.argv[1]
G = "/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection"
GN = f"{G}/genes"
L = pd.read_csv(f"{GN}/convergence/results_arch3v2/candidate_list_v2_events_cr50/v2_candidate_list.csv", low_memory=False)
bysym = {str(s).upper(): i for i, s in L.symbol.items()}; bygene = {g.upper(): i for i, g in L.gene.items()}
skip = {"presentation_examples", "selection_coef", "scripts", "__pycache__", "plots", "old", "top_top_candidates", "secondary", "results", "tmp"}
rows = []
def is_gene_folder(p):
    n = os.path.basename(p)
    return os.path.isdir(p) and not n.startswith(("_", ".", "old_")) and n not in skip
for tier, root in (("top_top", f"{GN}/top_candidates/top_top_candidates"), ("top_top_secondary", f"{GN}/top_candidates/top_top_candidates/secondary"), ("top", f"{GN}/top_candidates"), ("ranked", f"{GN}/ranked"), ("unranked", f"{GN}/unranked")):
    for p in sorted(glob.glob(f"{root}/*")):
        if not is_gene_folder(p) or not re.match(r"^\d+_", os.path.basename(p)):
            continue
        rows.append(dict(tier=tier, folder=p, name=os.path.basename(p)))
# nested: the CRK cluster members and SIG5
for p in sorted(glob.glob(f"{GN}/top_candidates/top_top_candidates/013_CRK_cluster/CRK*")) + [f"{GN}/top_candidates/top_top_candidates/073_MLE8.5/SIG5"]:
    if os.path.isdir(p):
        rows.append(dict(tier="top_top_nested", folder=p, name=os.path.basename(p)))
M = pd.DataFrame(rows).drop_duplicates("folder")
E = f"{GN}/convergence/event_gea/cr50_arch3v2"
Un = pd.read_csv(f"{E}/nonsnp_gen9_units.csv"); col = pd.Series(Un.index, index=Un.unit)
dp = np.load(f"{E}/nonsnp_gen9_dp.npy", mmap_mode="r")
Pm = pd.read_csv(f"{G}/r2_gea_nonsnp/phase1_replication/results/class_matrices_cr50_arch3v2/gen9.pools.csv")
Uz = np.load(f"{G}/r1_sv_negative_selection/results/sv_adaptive_arch3v2/nonsnp_event_units.npz")
out = []
for r in M.itertuples():
    tok = r.name.split("_", 1)[1] if re.match(r"^\d+_", r.name) else r.name
    cj = f"{r.folder}/candidate.json"; c = json.load(open(cj)) if os.path.exists(cj) else {}
    i = bygene.get(str(c.get("gene", "")).upper(), bysym.get(tok.upper(), bygene.get(tok.upper())))
    row = dict(tier=r.tier, folder=r.folder, name=r.name, token=tok, on_v2_list=i is not None)
    row["n_files"] = len(os.listdir(r.folder)); row["has_sheet"] = os.path.exists(f"{r.folder}/evidence.pdf"); row["has_notes"] = os.path.exists(f"{r.folder}/gene_notes.txt")
    row["user_txt"] = ";".join(f for f in os.listdir(r.folder) if f.endswith(".txt") and f != "gene_notes.txt")
    if i is None:
        row.update(gene=c.get("gene", ""), symbol=c.get("sym", tok)); out.append(row); continue
    x = L.loc[i]
    u = int(c.get("unit", x.best_unit)) if str(c.get("unit", "")) not in ("", "nan") else int(x.best_unit)
    row.update(gene=x.gene, symbol=x.symbol, list_rank=x["rank"], section=x.section, tier_f=x.best_ftier, unit=u, unit_class=x.best_unit_class, unit_size=x.best_unit_size, te=x.best_unit_te_overlap, axis=x.best_unit_best_axis, sig_axes=x.gea_sig_axes, nlp=x.gea_nlp, n_axes=x.gea_n_axes, clusters=x.gea_n_clusters, clean_axis=x.E2_gea_clean_axis, min_lam=x.gea_min_lam,
               expr_fold=x.best_fold, expr_p=x.best_p_emp, atac=x.best_in_atac, r2_short=x.best_r2_shortread, snp_blind=x.best_U_snp_blind, snp_cosig_2kb=x.best_snp_cosig_2kb, consequence=x.best_consequence, protein_effect=x.best_protein_effect, lit=x.lit_level, themes=x.themes, protein=x.protein_name)
    row["carriers"] = int(Uz["n"][u]); row["called"] = int(Uz["ncal"][u])
    ax = c.get("axis") or x.best_unit_best_axis
    row["sheet_axis"] = ax
    if u in col.index and ax in Pm.columns:
        d = Pm.assign(d=np.asarray(dp[:, col[u]], float)).groupby("site").agg(d=("d", "mean"), a=(ax, "first"))
        row["garden_r"] = np.corrcoef(d.d, d.a)[0, 1]
        lo = [np.corrcoef(d.d.drop(s), d.a.drop(s))[0, 1] for s in d.index]
        row["garden_r_weakest_loo"] = min(lo, key=abs); row["top_garden"] = int(d.d.abs().idxmax()); row["max_abs_change"] = d.d.abs().max()
    ne = f"{r.folder}/neighbours.csv"
    if os.path.exists(ne):
        try:
            n = pd.read_csv(ne); nf = n[~n.focal.astype(bool)]
            if len(nf):
                b = nf.sort_values("p").iloc[0]; row["best_neighbour"] = f"{b.gene} {b.dist_kb}kb fold={b.fold:.2f} p={b.p:.2g}"
        except Exception:
            pass
    fl = f"{r.folder}/flowering.csv"
    if os.path.exists(fl):
        try:
            row["flowering_p_emp"] = pd.read_csv(fl).p_emp.min()
        except Exception:
            pass
    out.append(row)
T = pd.DataFrame(out); T.to_csv(f"{OUT}/gene_audit_table.csv", index=False)
print(T.groupby("tier").size().to_string()); print("folders", len(T), "unique genes", T.gene.nunique(), "not on list", (~T.on_v2_list).sum(), "with sheet", T.has_sheet.sum())
print(T[~T.on_v2_list][["tier", "name", "gene"]].to_string(index=False))
print(T[T.gene.duplicated(keep=False) & T.gene.notna() & (T.gene != "")].sort_values("gene")[["tier", "name", "gene"]].to_string(index=False))
print(T[["garden_r"]].describe().round(2).T.to_string())
