#!/usr/bin/env python
"""Summary table of the exploratory burden arms of 2026-10-16 (`_submit_explore_heat_age_private.sh`) next to the reported
model 2: per class, the main effect and the garden-temperature interaction in % fitness per carried event (estimate x 100 /
SD of the count), and the interaction permutation p. Read by burden/README_exploratory_2026-10-16.md. Env: basic."""
import pandas as pd, numpy as np, glob, os
B="/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection/results/sv_adaptive"
pre="x_obio1cobio1cbio1c_re0obio1cgarden_"
arms={"reported m2":("final_models_cargo","cargo12t_refid_count_intall_minor","founder_burden_event_cargo12t_minor.csv",None),
 "h heat":("final_models_cargo","cargo12h_loc6_refid_count_intall_minor","founder_burden_event_cargo12h_loc6_minor.csv",None),
 "a age":("final_models_cargo","cargo11a_loc6_refid_count_intall_minor","founder_burden_event_cargo11a_loc6_minor.csv",None),
 "p2 private":("final_models_cargo","cargo12t_refid_count_intall_mac1_minor","founder_burden_event_cargo12t_mac1_minor.csv",None),
 "p2_lr private LR":("final_models_cargo","cargo12t_cactus_refid_count_intall_mac1_minor","founder_burden_event_cargo12t_mac1_minor.csv","cactus"),
 "reported m2 LR":("final_models_cargo","cargo12t_cactus_refid_count_intall_minor","founder_burden_event_cargo12t_minor.csv","cactus"),
 "p1 private":("final_models_pooled_all","all6_refid_count_intall_mac1_minor","founder_burden_event_all6_loc6_mac1_minor.csv",None),
 "p1_lr private LR":("final_models_pooled_all","all6_cactus_refid_count_intall_mac1_minor","founder_burden_event_all6_loc6_mac1_minor.csv","cactus")}
for arm,(d,tag,bf,sub) in arms.items():
    M="M1p" if d=="final_models_pooled_all" else "M2p"
    f=f"{B}/{d}/coef_{M}_reml_{pre}{tag}.csv"
    if not os.path.exists(f): print("MISSING",arm,f); continue
    C=pd.read_csv(f); C=C.set_index(C.columns[0]) if "term" not in C else C.set_index("term")
    T=pd.read_csv(f"{B}/{bf}")
    if sub: T=T[T.is_cactus]
    P=glob.glob(f"{B}/{d}/perm/perm_{M}_reml_{pre}{tag}_*.csv")
    PZ=pd.concat([pd.read_csv(p) for p in P]) if P else None
    rows=[]
    for t in C.index:
        if not t.startswith("sv_") or ":" in t: continue
        cls=t[3:]
        cols=[c for c in T if c.split("_")[0] in("ins","del") and c.split("_")[2]==cls and not c.startswith("called")]
        sd=T[cols].sum(axis=1).std(ddof=1) if cols else np.nan
        it=[x for x in C.index if x.startswith(t+":")]
        r=dict(term=cls, mean_n=T[cols].sum(axis=1).mean() if cols else np.nan, sd=sd,
               est=C.loc[t,"Estimate"] if "Estimate" in C else C.loc[t].iloc[0])
        se=C.loc[t].iloc[1]; r["z"]=r["est"]/se; r["pct_ev"]=100*r["est"]/sd
        if it:
            ie=C.loc[it[0]].iloc[0]; iz=ie/C.loc[it[0]].iloc[1]; r["int_pct_ev"]=100*ie/sd; r["int_z"]=iz
            if PZ is not None:
                nz=PZ[PZ.term==it[0]].z.dropna().abs(); r["int_perm_p"]=(1+(nz>=abs(iz)).sum())/(1+len(nz)); r["n_perm"]=len(nz)
        rows.append(r)
    print(f"\n=== {arm}  ({len(T)} founders; {C.columns.tolist()[:3]})"); print(pd.DataFrame(rows).round(4).to_string(index=False))
