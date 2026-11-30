#!/usr/bin/env python
"""Build+execute `onsen_private_tes.ipynb`: how to read private (single-carrier) TE families -- ONSEN above all --
that the GEA's MAF >= 0.05 / call rate >= 0.5 floor cannot see.

Two group-level tests, each against a null of other TE-class events matched on carrier count:
  1. founder level (panel genotypes): a founder's load of a family's presence alleles against its home bio1, kinship LMM;
  2. pool level (kMate gen-9 pool frequencies, `_onsen_private_pool_af.py`): the family's summed frequency in each
     garden relative to the seed mix, against garden bio1.
Needs results/sv_adaptive/onsen_private_pool_af.npz. `basic` env.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _main_fig_common import build, new_markdown_cell, new_code_cell, code_setup_burden as code_setup

md_intro = """# Private TE families under a GEA floor

ONSEN (ATCOPIA78) and the other young TE families are known to matter for climate response, yet most of their copies are
**private to one founder** (`sv_insertion_cargo_repeatmasker.ipynb`, 7.2: 50% of ONSEN events have a minor-allele count of 1).
The production GEA keeps a variant only if MAF ≥ 0.05 and call rate ≥ 0.5, which needs ≥ 12 carriers among the 231
founders, so those copies are not tested at all. Lowering the floor is not the answer: a variant carried by one accession
cannot be told apart from that accession's ancestry and home climate. The way round is to test the **family**, whose
total load is not rare even when every copy is, and to do it beside the production GEA rather than inside it.

1. **What the floor sees.** Events per family, split by how the floor treats them.
2. **Founder level.** Does a founder's load of a family's presence alleles track its home temperature?
3. **Pool level.** Does a family's summed frequency, relative to the seed mix, change with the garden's temperature?
4. **Reading it.**

Every test is against a null of **other TE-class events with the same carrier count** (same tier), so "ONSEN is young and
private" is not mistaken for "ONSEN is special"."""

md_defs = """## Definitions

- **Events and polarity**: Truvari SV events (`sv_event_catalog.csv`); the allele analysed is the **presence allele of
  an event whose presence allele is the minor one** (an insertion's non-Col-0 allele, a deletion's Col-0 allele), as in
  the cargo notebook 6.x. Only TE-class events (≥ 50% TE, no gene; `sv_event_gcargo.csv`) called in ≥ 50% of founders.
- **Family**: the TE family covering most of the event's sequence, library entries merged; ONSEN = `ATCOPIA78`. Other groups
  are the TE superfamilies, with ONSEN taken out of Copia.
- **Tier** (by minor-allele count *mac* and MAF among called founders): **private** (mac = 1), **below the floor**
  (mac ≥ 2, MAF < 0.05), **GEA-eligible** (MAF ≥ 0.05, call rate ≥ 0.5 -- what `tile_cr50` keeps).
- **Founder load** of a group in a tier: copies the founder carries / events of that group-tier it is called at.
- **Pool load change** of a group in a garden: Σ over the group's events of the garden's mean pool frequency (gen 9,
  mean over the garden's plots) / Σ of the seed-mix frequency p0, minus 1.
- **Null**: for every event of the group, one event drawn (with replacement) from the other TE-class events of the same tier with
  the same minor-allele count (exact up to 10, then bins), repeated 500 times (founder level) and 1,000 times (pool level; there also a second null that additionally matches the carriers' mean origin climate, quintiles).
  The statistic is recomputed on each draw; p is the two-sided empirical rank, (1 + #|null| ≥ |obs|) / (1 + draws).

**Exact models.**
*Founder level*: load_f = β0 + β1·bio1_f + β2·long-read_f + u_f + ε_f, u ~ N(0, σ²·h²·K), ε ~ N(0, σ²·(1 − h²)·I), K the burden models'
kinship matrix over the founders with a home climate (n shown below), h² by maximum likelihood per fit (profile over h², fixed effects by
generalised least squares); the statistic is z = β̂1 / se(β̂1), positive = warmer-origin founders carry more. The same model is refitted on every null draw.
*Pool level*: R_g = Σ_e p̄_{g,e} / Σ_e p0_e − 1 per garden g; statistic = OLS slope of R_g on garden bio1 (31 gardens, per °C), and the mean of R_g.
Per-event pool frequencies of rare events are noisy (section 3a), which is why only sums over many events are used."""

code_load = r'''import re, scipy.sparse as sp
from scipy import optimize
EV=pd.read_csv(f"{G}/sv_event_catalog.csv",usecols=["key","kind","size_bp","n_carriers","n_called"])
n0=len(EV)
EV=EV.merge(pd.read_csv(f"{G}/graffite/sv_repeat_class_events.csv",usecols=["rep_key","top_family","top_superfamily","top_div"]).rename(columns={"rep_key":"key"}),on="key",how="left")
EV=EV.merge(pd.read_csv(f"{G}/sv_event_gcargo.csv",usecols=["key","cls"]),on="key",how="left")
EV=EV.merge(pd.read_csv(f"{G}/sv_event_polarity.csv",usecols=["key","presence_n","maf","minor_allele","call_rate","presence_bio1"]),on="key",how="left")
assert len(EV)==n0
def fam(f):
    f=re.sub(r"_AT\dTE\d+$","",str(f)); return re.sub(r"(_I|-I|_LTR|-LTR|LTR|_INT)$","",f)
EV["fam"]=EV.top_family.map(fam)
def grp(r):
    if r.fam=="ATCOPIA78": return "ONSEN"
    s=str(r.top_superfamily)
    return {"LTR/Copia":"other Copia","LTR/Gypsy":"Gypsy","RC/Helitron":"Helitron","LINE/L1":"LINE/L1"}.get(s,"DNA transposon" if s.startswith("DNA") else "other TE")
EV["grp"]=[grp(r) for r in EV.itertuples()]
EV["mac"]=np.rint(EV.maf*EV.n_called).astype(int)
EV["tier"]=np.select([EV.mac==1,EV.maf<0.05],["private","below the floor"],"GEA-eligible")
EV["row"]=np.arange(len(EV))
TE=EV[(EV.cls=="TE")&(EV.minor_allele=="presence")&(EV.call_rate>=0.5)].copy()
TIERS=["private","below the floor","GEA-eligible"]; GRPS=["ONSEN","other Copia","Gypsy","Helitron","DNA transposon","LINE/L1"]
TC={"private":"#B04A00","below the floor":"#E0A458","GEA-eligible":"0.45"}
print(f"{len(TE):,} TE-class events with the presence allele as minor allele, called in >= 50% of founders (of {n0:,} SV events)")
'''

md_s1 = """# 1 · What the floor sees

Events per group and tier. **a** the number of events; **b** the share of each group that is GEA-eligible. ONSEN and the
other young families sit largely in the private tier, which the floor discards whole."""

code_s1 = r'''T1=TE.groupby(["grp","tier"]).size().unstack(fill_value=0).reindex(index=GRPS+["other TE"],columns=TIERS,fill_value=0)
T1["total"]=T1.sum(1); T1["% GEA-eligible"]=(100*T1["GEA-eligible"]/T1.total).round(1); T1["% private"]=(100*T1["private"]/T1.total).round(1)
print(T1.to_string())
fig,axs=plt.subplots(1,2,figsize=(10.5,3.2),gridspec_kw=dict(wspace=0.35))
yy=np.arange(len(T1)); a=axs[0]; style(a,"x"); left=np.zeros(len(T1))
for t in TIERS:
    a.barh(yy,T1[t],left=left,color=TC[t],height=0.7,label=t); left+=T1[t].to_numpy()
a.set_yticks(yy); a.set_yticklabels(T1.index,fontsize=8); a.invert_yaxis(); a.set_xlabel("TE-class events",fontsize=8.5); a.legend(fontsize=7)
a.annotate("a",xy=(-0.30,1.04),xycoords="axes fraction",fontsize=11)
a=axs[1]; style(a,"x"); a.barh(yy,100*T1["GEA-eligible"]/T1.total,color="0.45",height=0.7)
a.set_yticks(yy); a.set_yticklabels(T1.index,fontsize=8); a.invert_yaxis(); a.set_xlabel("% of events GEA-eligible (MAF >= 0.05)",fontsize=8.5)
a.annotate("b",xy=(-0.30,1.04),xycoords="axes fraction",fontsize=11)
save(fig,"onsen_private_floor",nb=True); plt.show()
'''

md_s2 = """# 2 · Founder level: does a founder's family load track its home temperature?

Panel genotypes only, no pool data, so singletons are fully visible. For each group and tier, every founder's load
(copies carried / events called) is regressed on its home bio1 with the kinship random effect and a long-read-assembly
covariate (model in Definitions). A private copy carries no ancestry information by construction, so the kinship term mainly
matters for the GEA-eligible tier.

**a** observed z for each group and tier (dot) against the null (bar: 50% and 95% of 500 matched draws). **b**, **c**
ONSEN: each founder's load against home bio1, private tier and GEA-eligible tier."""

code_s2 = r'''FZ=np.load(f"{G}/sv_founder_presence.npz",allow_pickle=True); fo=[str(x) for x in FZ["founders"]]
Pm=sp.csr_matrix((FZ["P_data"],FZ["P_indices"],FZ["P_indptr"]),shape=tuple(FZ["P_shape"]))
Qm=sp.csr_matrix((FZ["Q_data"],FZ["Q_indices"],FZ["Q_indptr"]),shape=tuple(FZ["Q_shape"]))
rowof=pd.Series(np.arange(len(FZ["keys"])),index=[str(k) for k in FZ["keys"]])
TE["prow"]=rowof.reindex(TE.key).to_numpy(); assert not np.isnan(TE.prow.to_numpy(float)).any(); TE["prow"]=TE.prow.astype(int)
KK=pd.read_csv(f"{G}/onestage_all/kinship.csv",index_col=0); KK.index=KK.index.astype(str); KK.columns=KK.columns.astype(str)
FT=pd.read_csv(f"{G}/founder_burden_event.csv",usecols=["founder","bio1","is_cactus"],dtype={"founder":str}).set_index("founder")
fk=[i for i,f in enumerate(fo) if f in KK.index and f in FT.index and not np.isnan(FT.bio1[f])]; fof=[fo[i] for i in fk]
bio=FT.bio1.reindex(fof).to_numpy(float); cac=FT.is_cactus.reindex(fof).to_numpy(float)
Xf=np.column_stack([np.ones(len(fof)),(bio-bio.mean())/bio.std(),cac-cac.mean()])
evK,UK=np.linalg.eigh(KK.loc[fof,fof].to_numpy()); UX=UK.T@Xf; nF=len(fof)
print(f"founders with a home climate and kinship: {nF} of {len(fo)}; long-read (cactus) {int(cac.sum())}")
def lmm_z(y):
    # kinship LMM, h2 by ML (profile), fixed effects by GLS; returns z of the bio1 coefficient and the slope per degree
    if np.nanstd(y)==0: return np.nan,np.nan
    Uy=UK.T@y
    def fit(h):
        d=h*evK+(1-h); W=1/d; Am=UX.T@(UX*W[:,None]); b=np.linalg.solve(Am,UX.T@(Uy*W)); r=Uy-UX@b; s2=float(r@(r*W))/nF
        return 0.5*(np.sum(np.log(d))+nF*np.log(max(s2,1e-300))),b,Am,s2
    h=optimize.minimize_scalar(lambda h:fit(h)[0],bounds=(1e-4,1-1e-4),method="bounded").x
    _,b,Am,s2=fit(h); se=np.sqrt(np.diag(np.linalg.inv(Am))*s2); return b[1]/se[1],b[1]/bio.std()
def load_of(rows):
    car=np.asarray(Pm[rows].sum(0)).ravel()[fk]; cal=np.asarray(Qm[rows].sum(0)).ravel()[fk]; return car/np.maximum(cal,1),car
STRAT=lambda n: np.digitize(n,[2,3,4,5,6,7,8,10,13,17,25,40,70,120])
TE["strat"]=STRAT(TE.presence_n.to_numpy())
CQ=np.quantile(TE.presence_bio1,[0.2,0.4,0.6,0.8]); TE["strat2"]=TE.strat*10+np.digitize(TE.presence_bio1,CQ)      # carrier count x carrier-mean-origin quintile
def null_draw(g,B,rng):
    # one background event per group event: same tier, same carrier-count stratum, drawn with replacement
    bg=TE[(TE.grp!=g.grp.iloc[0])&(TE.tier==g.tier.iloc[0])]; pools={s:d.prow.to_numpy() for s,d in bg.groupby("strat")}
    cnt=g.strat.value_counts(); out=np.empty((B,2))
    for b in range(B):
        rows=np.concatenate([rng.choice(pools[s],k) if s in pools else np.array([],int) for s,k in cnt.items()])
        out[b]=lmm_z(load_of(rows)[0])
    return out
rng=np.random.default_rng(1); B1=500; R1=[]
for gname in GRPS:
    for t in TIERS:
        g=TE[(TE.grp==gname)&(TE.tier==t)]
        if len(g)<5: continue
        ld,car=load_of(g.prow.to_numpy()); z,sl=lmm_z(ld); nl=null_draw(g,B1,rng); nz=nl[:,0]; nz=nz[~np.isnan(nz)]
        R1.append(dict(group=gname,tier=t,events=len(g),mean_copies_per_founder=round(float(car.mean()),2),z=z,slope_per_C=sl,
                       null_median=np.median(nz),null_lo=np.percentile(nz,2.5),null_hi=np.percentile(nz,97.5),null_q25=np.percentile(nz,25),null_q75=np.percentile(nz,75),
                       p_emp=(1+np.sum(np.abs(nz)>=abs(z)))/(1+len(nz))))
R1=pd.DataFrame(R1); print(R1[["group","tier","events","mean_copies_per_founder","z","null_lo","null_hi","p_emp"]].round(3).to_string(index=False))
print(f"\n{len(R1)} group x tier cells tested; at p < 0.05 about {0.05*len(R1):.1f} would be expected by chance. Observed: {int((R1.p_emp<0.05).sum())}.")
# is a tier's ONSEN signal carried by a few founders? (copies are not independent when a lineage carries a burst)
def lmm_z_sub(y,keep):
    Xs=Xf[keep]; Xs=np.column_stack([Xs[:,0],(Xs[:,1]-Xs[:,1].mean())/Xs[:,1].std(),Xs[:,2]-Xs[:,2].mean()])
    ev_,U_=np.linalg.eigh(KK.loc[[fof[i] for i in np.where(keep)[0]],[fof[i] for i in np.where(keep)[0]]].to_numpy()); UXs=U_.T@Xs; Uy=U_.T@y[keep]; n_=int(keep.sum())
    def fit(h):
        d=h*ev_+(1-h); W=1/d; Am=UXs.T@(UXs*W[:,None]); b=np.linalg.solve(Am,UXs.T@(Uy*W)); r=Uy-UXs@b; s2=float(r@(r*W))/n_
        return 0.5*(np.sum(np.log(d))+n_*np.log(max(s2,1e-300))),b,Am,s2
    h=optimize.minimize_scalar(lambda h:fit(h)[0],bounds=(1e-4,1-1e-4),method="bounded").x; _,b,Am,s2=fit(h); return b[1]/np.sqrt(np.diag(np.linalg.inv(Am))[1]*s2)
CONC=[]
for t in TIERS:
    g=TE[(TE.grp=="ONSEN")&(TE.tier==t)]; ld,car=load_of(g.prow.to_numpy()); order=np.argsort(-car); top10=car[order[:10]].sum()/max(car.sum(),1)
    keep=np.ones(nF,bool); keep[order[:10]]=False
    CONC.append(dict(tier=t,events=len(g),founders_carrying=int((car>0).sum()),share_in_top10_founders=round(float(top10),2),z_all=round(float(lmm_z(ld)[0]),2),z_without_top10=round(float(lmm_z_sub(ld,keep)),2)))
print("\nONSEN: how concentrated is the load, and does z survive dropping the 10 most-loaded founders?"); print(pd.DataFrame(CONC).to_string(index=False)); print()
fig=plt.figure(figsize=(14,3.9)); gs=fig.add_gridspec(1,3,width_ratios=[1.5,1,1],wspace=0.42); a=fig.add_subplot(gs[0]); style(a,"x")
off={"private":-0.26,"below the floor":0,"GEA-eligible":0.26}
for t in TIERS:
    d=R1[R1.tier==t]; y=np.array([GRPS.index(g) for g in d.group])+off[t]
    a.hlines(y,d.null_lo,d.null_hi,color=TC[t],lw=1.2,alpha=0.55); a.hlines(y,d.null_q25,d.null_q75,color=TC[t],lw=4.5,alpha=0.55)
    a.scatter(d.z,y,color=TC[t],edgecolor="k",lw=0.7,s=34,zorder=3,label=t)
a.axvline(0,color="0.5",lw=0.6); a.set_yticks(range(len(GRPS))); a.set_yticklabels(GRPS,fontsize=8); a.invert_yaxis()
a.set_xlabel("z of the bio1 slope (positive = warmer-origin founders carry more)",fontsize=8.5); a.legend(fontsize=7,loc="upper left",bbox_to_anchor=(0.0,-0.14),ncol=3); a.annotate("a",xy=(-0.30,1.04),xycoords="axes fraction",fontsize=11)
for i,(t,L) in enumerate((("private","b"),("GEA-eligible","c"))):
    a=fig.add_subplot(gs[i+1]); style(a,"both"); g=TE[(TE.grp=="ONSEN")&(TE.tier==t)]; ld,car=load_of(g.prow.to_numpy())
    rr=np.random.default_rng(2); a.scatter(bio+rr.normal(0,0.08,nF),car+rr.normal(0,0.04,nF) if t=="private" else ld,s=12,color=TC[t],alpha=0.7,lw=0)
    ok=~np.isnan(ld); xs=np.linspace(bio.min(),bio.max(),50)
    from statsmodels.nonparametric.smoothers_lowess import lowess
    lw_=lowess(car if t=="private" else ld,bio,frac=0.6); a.plot(lw_[:,0],lw_[:,1],color="k",lw=1.2)
    a.set_xlabel("founder home bio1 (C)",fontsize=8.5); a.set_ylabel("private ONSEN copies carried" if t=="private" else "ONSEN load (copies / events called)",fontsize=8.5)
    a.annotate(L,xy=(-0.22,1.04),xycoords="axes fraction",fontsize=11); a.annotate(f"ONSEN, {t}: {len(g)} events",xy=(0.04,0.93),xycoords="axes fraction",fontsize=8)
save(fig,"onsen_private_founder",nb=True); plt.show()
'''

md_s3 = """# 3 · Pool level: does the family's frequency move with the garden's temperature?

Founder-level load asks where ONSEN is *carried from*. The gardens ask a different question: whether, once founders are
mixed and left to evolve, a family's total frequency rises or falls differently from comparable TE events, and whether that
depends on garden temperature. This does not need the founder's home climate. It does need kMate pool frequencies for
events the GEA never saw, so they are extracted for every TE-class event, singletons included
(`_onsen_private_pool_af.py`, same matrix and construction as `_sv_garden_af.py`).

**a** can a rare event's pool frequency be read at all? Seed-mix frequency (and the generation-9 garden mean) over the
expected frequency, carriers / called founders, by carrier count, all TE-class events. A ratio near 1 means the pools are unbiased
in aggregate even though single events are noisy. **b** ONSEN's pool load change R_g against garden bio1, per tier (dots) against the
null matched on carrier count **and** carrier-origin climate (bar: 95%; line: median). **c** the slope of R_g on garden bio1 against both nulls.

**Why two nulls.** ONSEN's rare copies are carried by cold-origin founders, so a fall in warm gardens could be the general fate of cold-origin
genomes rather than anything about ONSEN. The second null redraws each event from TE events with the same carrier count *and* the same
carrier-origin climate quintile (quintile edges from all TE-class events), which absorbs that. (The founder-level test of section 2 is not climate-matched: whose home it is carried from is the question there.)
**Noise floor.** For single events the pool frequency is almost uninformative (table, last column), and the aggregate sits above the expected frequency; only
sums over many events, compared with the null that shares that noise, can be read."""

code_s3 = r'''PZ=np.load(f"{G}/onsen_private_pool_af.npz"); AFp=PZ["af"].astype(np.float64); P0=PZ["p0"].astype(np.float64); crow=PZ["cat_row"]
ps=PZ["pool_site"]; sites=np.unique(ps); sb=np.array([PZ["pool_bio1"][ps==s].mean() for s in sites]); o=np.argsort(sb); sites=sites[o]; sb=sb[o]
GM=np.vstack([AFp[ps==s].mean(0) for s in sites])                                   # gardens x events
loc=pd.Series(np.arange(len(crow)),index=crow); TE["loc"]=loc.reindex(TE.row).to_numpy(); assert not np.isnan(TE["loc"].to_numpy(float)).any(); TE["loc"]=TE["loc"].astype(int)
print(f"pool frequencies: {AFp.shape[1]:,} events x {AFp.shape[0]} pools, {len(sites)} gardens, bio1 {sb.min():.1f}-{sb.max():.1f} C")
# a: measurability by carrier count
M_=TE.copy(); M_["exp"]=M_.presence_n/M_.n_called; M_["p0"]=P0[M_["loc"]]; M_["g9"]=GM[:,M_["loc"].to_numpy()].mean(0); M_["bin"]=pd.cut(M_.presence_n,[0,1,2,3,5,11,20,50,500],labels=["1","2","3","4-5","6-11","12-20","21-50","51+"])
MA=M_.groupby("bin",observed=True).agg(events=("p0","size"),expected=("exp","mean"),seed=("p0","mean"),garden9=("g9","mean"))
MA["seed/expected"]=MA.seed/MA.expected; MA["garden9/expected"]=MA.garden9/MA.expected
cc=M_.groupby("bin",observed=True).apply(lambda d: np.corrcoef(d.p0,d.exp)[0,1] if len(d)>3 else np.nan); MA["per-event corr(seed, expected)"]=cc
print(MA.round(3).to_string())
R0=lambda idx: GM[:,idx].sum(1)/P0[idx].sum()-1
def slope_(R): return np.polyfit(sb,R,1)[0]
def null_pool(g,B,rng,col="strat",chunk=200):
    # col="strat": same tier and carrier count.  col="strat2": also the same carrier-origin climate quintile (falls back to the count stratum if that cell is empty)
    bg=TE[(TE.grp!=g.grp.iloc[0])&(TE.tier==g.tier.iloc[0])]; pools={s:d["loc"].to_numpy() for s,d in bg.groupby(col)}; pc={s:d["loc"].to_numpy() for s,d in bg.groupby("strat")}
    cnt=g.groupby(col).strat.agg(["size","first"]); num=np.zeros((B,len(sites))); den=np.zeros(B)
    for s,(k,s1) in zip(cnt.index,cnt.to_numpy()):
        pl=pools.get(s,pc.get(s1))
        if pl is None: continue
        for c0 in range(0,B,chunk):
            n=min(chunk,B-c0); ix=rng.choice(pl,(n,int(k))); num[c0:c0+n]+=GM[:,ix].sum(2).T; den[c0:c0+n]+=P0[ix].sum(1)
    return num/den[:,None]-1
rng=np.random.default_rng(3); B2=1000; R2=[]; BAND={}
for gname in GRPS:
    for t in TIERS:
        g=TE[(TE.grp==gname)&(TE.tier==t)]
        if len(g)<5: continue
        R=R0(g["loc"].to_numpy()); sl=slope_(R); m=R.mean(); row=dict(group=gname,tier=t,events=len(g),mean_R=m,slope_pct_per_C=100*sl)
        for tag,col in (("","strat"),("_clim","strat2")):
            N_=null_pool(g,B2,rng,col); nsl=np.array([slope_(r) for r in N_]); nm=N_.mean(1)
            if col=="strat2": BAND[(gname,t)]=(R,N_)
            row.update({f"null_mean_R{tag}":nm.mean(),f"p_mean{tag}":(1+np.sum(np.abs(nm-nm.mean())>=abs(m-nm.mean())))/(1+B2),
                        f"null_lo{tag}":100*np.percentile(nsl,2.5),f"null_hi{tag}":100*np.percentile(nsl,97.5),f"null_q25{tag}":100*np.percentile(nsl,25),f"null_q75{tag}":100*np.percentile(nsl,75),
                        f"p_slope{tag}":(1+np.sum(np.abs(nsl-nsl.mean())>=abs(sl-nsl.mean())))/(1+B2)})
        R2.append(row)
R2=pd.DataFrame(R2); print("null = same tier and carrier count (cols without suffix) | + same carrier-origin climate quintile (_clim)")
print(R2[["group","tier","events","mean_R","null_mean_R","p_mean","null_mean_R_clim","p_mean_clim"]].round(4).to_string(index=False))
print(R2[["group","tier","slope_pct_per_C","null_lo","null_hi","p_slope","null_lo_clim","null_hi_clim","p_slope_clim"]].round(4).to_string(index=False))
print(f"\n{len(R2)} cells; p < 0.05 observed (slope): count-matched {int((R2.p_slope<0.05).sum())}, climate-matched {int((R2.p_slope_clim<0.05).sum())}; expected by chance about {0.05*len(R2):.1f}")
fig=plt.figure(figsize=(14,3.9)); gs=fig.add_gridspec(1,3,width_ratios=[1,1.5,1],wspace=0.42)
a=fig.add_subplot(gs[0]); style(a,"y"); xx=np.arange(len(MA)); a.axhline(1,color="0.5",lw=0.6)
a.plot(xx,MA["seed/expected"],marker="o",ms=4,color="0.15",lw=1.2,label="seed mix"); a.plot(xx,MA["garden9/expected"],marker="s",ms=4,color="#B04A00",lw=1.2,label="garden mean, gen 9")
a.set_xticks(xx); a.set_xticklabels(MA.index,fontsize=7.5); a.set_xlabel("carrier count of the event",fontsize=8.5); a.set_ylabel("pool frequency / expected (carriers / called)",fontsize=8.5); a.legend(fontsize=7)
a.annotate("a",xy=(-0.25,1.04),xycoords="axes fraction",fontsize=11)
a=fig.add_subplot(gs[1]); style(a,"both"); a.axhline(0,color="0.5",lw=0.6)
for t,dx in zip(TIERS,(-0.12,0,0.12)):
    if ("ONSEN",t) not in BAND: continue
    R,N_=BAND[("ONSEN",t)]; lo,hi=np.percentile(N_,[2.5,97.5],axis=0); x=sb+dx
    a.vlines(x,100*lo,100*hi,color=TC[t],lw=2.2,alpha=0.35); a.scatter(x,100*R,color=TC[t],s=16,zorder=3,edgecolor="k",lw=0.4,label=f"ONSEN, {t}"); a.plot(sb,100*np.median(N_,0),color=TC[t],lw=0.8,ls="--")
a.set_ylim(-60,100); a.set_xlabel("garden bio1 (C)  [y clipped to -60..100%; the null bar at one garden near 17.5 C reaches > 600%]",fontsize=7.5); a.set_ylabel("change in summed frequency vs seed mix (%)",fontsize=8.5); a.legend(fontsize=7,loc="upper left"); a.annotate("b",xy=(-0.14,1.04),xycoords="axes fraction",fontsize=11)
a=fig.add_subplot(gs[2]); style(a,"x"); off={"private":-0.26,"below the floor":0,"GEA-eligible":0.26}
for t in TIERS:
    d=R2[(R2.tier==t)&(R2.group=="ONSEN")]
    if not len(d): continue
    y=0+off[t]; a.hlines(y-0.05,d.null_lo,d.null_hi,color=TC[t],lw=1.2,alpha=0.55); a.hlines(y-0.05,d.null_q25,d.null_q75,color=TC[t],lw=4.5,alpha=0.55)
    a.hlines(y+0.05,d.null_lo_clim,d.null_hi_clim,color="k",lw=1.2,alpha=0.45); a.hlines(y+0.05,d.null_q25_clim,d.null_q75_clim,color="k",lw=4.5,alpha=0.3)
    a.scatter(d.slope_pct_per_C,y,color=TC[t],edgecolor="k",lw=0.7,s=34,zorder=3)
a.axvline(0,color="0.5",lw=0.6); a.set_yticks([]); a.set_ylim(0.5,-0.5); a.set_xlabel("slope on garden bio1 (% per C), ONSEN\ncolour: count null; black: + carrier climate",fontsize=8); a.annotate("c",xy=(-0.14,1.04),xycoords="axes fraction",fontsize=11)
save(fig,"onsen_private_pool",nb=True); plt.show()
'''

md_s3b = """## 3b · The other groups

The same two statistics for every group, each against its own matched null. **a** founder-level z (section 2), **b** pool-level slope
(section 3). Bars: 50% and 95% of the null; dots: observed. Groups that sit inside their null are what "no signal beyond a matched TE" looks like."""

code_s3b = r'''fig,axs=plt.subplots(1,2,figsize=(12,3.8),gridspec_kw=dict(wspace=0.35))
for a,Rt,xc,xl,L in ((axs[0],R1,"z","z of the bio1 slope of founder load","a"),(axs[1],R2,"slope_pct_per_C","slope of pool load change on garden bio1 (% per C)","b")):
    style(a,"x")
    for t in TIERS:
        d=Rt[Rt.tier==t]; y=np.array([GRPS.index(g) for g in d.group])+off[t]
        lo,hi,q1,q3=("null_lo","null_hi","null_q25","null_q75") if xc=="z" else ("null_lo_clim","null_hi_clim","null_q25_clim","null_q75_clim")
        a.hlines(y,d[lo],d[hi],color=TC[t],lw=1.2,alpha=0.55); a.hlines(y,d[q1],d[q3],color=TC[t],lw=4.5,alpha=0.55); a.scatter(d[xc],y,color=TC[t],edgecolor="k",lw=0.7,s=30,zorder=3,label=t)
    a.axvline(0,color="0.5",lw=0.6); a.set_yticks(range(len(GRPS))); a.set_yticklabels(GRPS,fontsize=8); a.invert_yaxis(); a.set_xlabel(xl,fontsize=8.5); a.annotate(L,xy=(-0.28,1.04),xycoords="axes fraction",fontsize=11)
axs[0].legend(fontsize=7,loc="upper left",bbox_to_anchor=(0.0,-0.14),ncol=3); save(fig,"onsen_private_groups",nb=True); plt.show()
'''

md_tail = """# Reading it

Numbers from the run that built this notebook; 18 group × tier cells per test, so about one cell at p < 0.05 is expected by chance.

**What the floor discards (section 1).** Only 9% of ONSEN events (20 of 217) are GEA-eligible, and 48% are private, against 14% and 43% for other Copia and 23–27%
eligible for Helitrons, Gypsy, DNA transposons and L1. ONSEN is the family the floor sees least of.

**Founder level (section 2).** Three of 18 cells are at p < 0.05 where about one is expected, so this is a weak overall excess, not a pattern. ONSEN's one
nominal hit is the below-the-floor tier: warmer-origin founders carry **fewer** of its rare copies (z = −2.66, p = 0.012, 93 events), in the direction of 7.3's cold
enrichment. It is not driven by a few founders (the 10 most loaded carry 17% of the copies; z without them −3.03). ONSEN's private and GEA-eligible tiers are inside their nulls.
The private tier of *every* family leans positive (null medians z ≈ +1 to +2: warm-origin founders carry more private TE copies in general), so a private-tier z
means little until it is set against that null, which is why every dot is shown with one.

**Pool level (section 3).** Read this part with its caveat first. A single rare event's pool frequency is almost uninformative (per-event correlation of the seed frequency
with the carrier fraction 0.01 for single carriers, 0.08 at 6–11 carriers) and its aggregate sits 1.3–1.8× above the expected frequency, so what is measured is how a family's
*summed* frequency moves relative to events that share that noise floor. Against matched nulls, ONSEN below the floor falls in warm gardens (slope −1.8 % per °C, null −0.4 to +2.7, p = 0.008; −0.34 to +2.7, p = 0.007
with carrier climate also matched) and ONSEN private is flat (−0.04) where the null slopes up (+1.5 to +11.5, p = 0.011). The same tier is the one that shows the founder-level excess, so
the two views agree in sign. ONSEN's GEA-eligible tier (20 events) shows nothing. Other groups: one nominal hit (Gypsy below the floor, mean change p = 0.025), the rest inside their nulls.
Matching the carriers' origin climate barely moves any p-value, so the ONSEN result is not the generic fate of cold-origin genomes by this test; but see the caveats.

**What this does and does not support.**
- It is a candidate, not a result: two tiers of one family, in two tests that share their events (not independent), under a multiplicity of 18 cells per test.
- ONSEN is a multi-copy family, so the k-mers of a rare ONSEN copy are shared with every other copy in the genome; kMate's frequency for such an event may behave unlike a unique-sequence TE
  event. The nulls (other Copia, Gypsy) are repeats too, but not as extreme. The private tier's null slope is itself strongly positive, which looks like a measurement property of near-zero frequencies, not biology.
- The matched null removes carrier count and carrier-origin climate, not copy number, size or age; those differ between ONSEN and other TEs.

**What would firm it up.** (1) the founder-by-founder version of the pool test: the frequency trajectory of each ONSEN-carrying founder's *haplotype* (the kMate founder mixture **h**) in cold against warm gardens, which uses the
well-measured founder frequencies instead of single-event ones; (2) a size- and copy-number-matched null; (3) the same test on the independent long-read-only founders (80), to see
whether it holds in either assembly technology."""


def main():
    cells = [new_markdown_cell(md_intro), new_markdown_cell(md_defs), new_code_cell(code_setup), new_code_cell(code_load),
             new_markdown_cell(md_s1), new_code_cell(code_s1), new_markdown_cell(md_s2), new_code_cell(code_s2),
             new_markdown_cell(md_s3), new_code_cell(code_s3), new_markdown_cell(md_s3b), new_code_cell(code_s3b),
             new_markdown_cell(md_tail)]
    build("onsen_private_tes.ipynb", cells)


if __name__ == "__main__":
    main()
