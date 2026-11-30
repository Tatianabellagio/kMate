"""Shared notebook code for the TE-content / size / frame analyses (`sv_allele_change_te`, `sv_burden_frame`,
`sv_burden_size_vs_te`, `sv_burden_size`): one copy of each helper, run inside the notebooks after `code_setup_burden`.

  code_fit      read a pooled-model fit (coefficients, vcov, per-term scale to % per carried event, interaction LRTs)
  code_alleles  load the per-allele garden table (`_sv_allele_change_table.py`) -- D, DP, SS, BIO
  code_shuffle  the stratified label shuffle (strata of size x starting frequency x carrier climate [x kind, ancestry])
  code_traj     per-generation plot pools, matching weights, temperature-group trajectories and the matched-SNP
                baseline (p0 x carrier climate x carrier ancestry); needs code_alleles. `excess_traj` / `garden_excess` are the
                pooled version that preceded Fig. 2E; Fig. 2E itself (per-SV excess) is `burden/allele_change.py`.
"""

code_fit = r"""
PA=f"{G}/final_models_cargo"; MT="_minor"
MODE="rate"; MS="_count" if MODE=="count" else ""   # rate: carried / called (reported); count: z(carried), fits tagged _count
def fit(ps,sub="",tag=MT,d=PA):
    # one M2p fit: coefficients, vcov, the per-term scale to % per carried event, interaction LRTs, ML logLik
    s_=f"_x_obio1cobio1cbio1c_re0obio1cgarden_{ps}{'_'+sub if sub else ''}_refid{MS}_intall{tag}"
    C=pd.read_csv(f"{d}/coef_M2p_reml{s_}.csv").set_index("term"); V=pd.read_csv(f"{d}/vcov_M2p_reml{s_}.csv",index_col=0)
    SC=pd.read_csv(f"{d}/pooled_rate_scale_x_obio1cobio1cbio1c_{ps}{'_'+sub if sub else ''}{MS}{tag}.csv").set_index("context")
    k=lambda t: 100/(SC.loc[t.split(":")[0][3:],"sd_rate"]*SC.loc[t.split(":")[0][3:],"med_called"])
    def ll(n):
        f_=f"{d}/loglik_{n}{s_}.csv"; return pd.read_csv(f_).iloc[0] if os.path.exists(f_) else None
    full=ll("M2p_ml"); terms=[t for t in C.index if t.startswith("sv_") and ":" not in t]; LRT={}
    for t in terms:
        dr=ll(f"M2p_ml_drop_{t}"); LRT[t]=stats.chi2.sf(2*(full.logLik-dr.logLik),1) if (full is not None and dr is not None) else np.nan
    return dict(C=C,V=V,SC=SC,k=k,LRT=LRT,ml=full,terms=terms,name=ps+(f"_{sub}" if sub else ""))
def pct(F,t,suf=""):
    # (estimate, se) in % per carried event (suf="") or % per event per degC (suf=":bio1c")
    return F["C"].loc[t+suf,"estimate"]*F["k"](t),F["C"].loc[t+suf,"se"]*F["k"](t)
def diff(F,a,b,suf=""):
    ka,kb=F["k"](a),F["k"](b); ta,tb=a+suf,b+suf; V=F["V"]
    d=F["C"].loc[ta,"estimate"]*ka-F["C"].loc[tb,"estimate"]*kb; se=np.sqrt(V.loc[ta,ta]*ka**2+V.loc[tb,tb]*kb**2-2*V.loc[ta,tb]*ka*kb)
    return d,se,2*stats.norm.sf(abs(d/se))
def aic(F): return 2*F["ml"].df-2*F["ml"].logLik
def row(F,t,lab):
    m,ms=pct(F,t); i,is_=pct(F,t,":bio1c")
    return dict(model=F["name"],term=lab,pct_per_event=m,se=ms,p=F["C"].loc[t,"p"],pct_per_event_per_degC=i,se_degC=is_,LRT_p=F["LRT"][t])
"""

code_alleles = r"""
# the per-allele garden table (`_sv_allele_change_table.py`): one row per passing SV event whose minor allele is carried by >= 2 founders
D=pd.read_csv(f"{G}/sv_allele_change.csv"); Z_=np.load(f"{G}/sv_allele_change_gardens.npz",allow_pickle=True)
assert (Z_["key"]==D.key.to_numpy()).all()
DP=Z_["dp"]; SS=Z_["s"]; BIO=Z_["bio1"].astype(float); BC=BIO-BIO.mean()
D["TE"]=D.te.astype(bool); D["cont"]=np.where(D.TE,"TE","non-TE")
LOCS=["cds","utr","intron","promoter","intergenic"]; LOCL=dict(cds="CDS",utr="UTR",intron="intron",promoter="promoter",intergenic="intergenic")
"""

code_shuffle = r"""
NSH=5000
def strata(d,nsize=10,nfreq=5,nclim=3,kind=False,anc=False):
    s=(pd.qcut(d.ls,nsize,labels=False,duplicates="drop").astype(str)+"_"+pd.qcut(d.lp0,nfreq,labels=False,duplicates="drop").astype(str)
       +"_"+pd.qcut(d.b1m,nclim,labels=False,duplicates="drop").astype(str))
    if kind: s=s+"_"+d.kind.astype(str)
    if anc: s=s+"_"+pd.qcut(d.pc1,3,labels=False,duplicates="drop").astype(str)+"_"+pd.qcut(d.pc2,3,labels=False,duplicates="drop").astype(str)
    return pd.factorize(s)[0]
def shuffle_null(lab,st,V,B=NSH,seed=1):
    # V: alleles x statistics. returns observed (stats,) and null (B, stats) differences of class means, labels permuted within strata
    r=np.random.default_rng(seed); base=np.lexsort((np.arange(lab.size),st)); Vz=np.nan_to_num(V); ok=(~np.isnan(V)).astype(float)
    def diff_(L): return (L@Vz)/(L@ok)-((~L)@Vz)/((~L)@ok)
    obs=diff_(lab); nl=np.empty((B,V.shape[1]))
    for b in range(B):
        o=np.lexsort((r.random(lab.size),st)); L=np.empty_like(lab); L[base]=lab[o]; nl[b]=diff_(L)
    return obs,nl
def summarise(name,obs,nl,cols):
    out=[]
    for j,c in enumerate(cols):
        m=nl[:,j].mean(); ex=obs[j]-m; p=(np.abs(nl[:,j]-m)>=abs(ex)).mean()
        out.append(dict(contrast=name,statistic=c,observed_x1e3=1e3*obs[j],null_mean_x1e3=1e3*m,excess_x1e3=1e3*ex,
                        null_sd_x1e3=1e3*nl[:,j].std(),p=max(p,1/len(nl))))
    return out
"""

code_traj = r"""
import matplotlib.colors as mcolors
# per-generation plot pools (`_sv_garden_af.py` GARDEN_STAT=gen): SV events and the 10% SNP sample, minor allele throughout
GA=np.load(f"{G}/garden_af_event.npz",allow_pickle=True); AG=np.load(f"{G}/garden_afgen_event.npz",allow_pickle=True)
assert np.array_equal(AG["sites"],GA["sites"]) and np.allclose(AG["bio1"].astype(float),BIO)
pos=pd.Series(np.arange(len(AG["cat_row"])),index=AG["cat_row"]); ir=pos.reindex(GA["cat_row"][D.row]).to_numpy(); assert not np.isnan(ir).any(); ir=ir.astype(int)
mn_=D.minor_nonref.to_numpy(bool); P0g=np.where(mn_,AG["p0"][ir].astype(float),1-AG["p0"][ir].astype(float))
assert np.allclose(P0g,D.p0.to_numpy(),atol=1e-5), "per-generation file and the allele table disagree on p0"
GENS=[int(g) for g in AG["gens"]]
POOL={g:(np.where(mn_[None,:],AG[f"af_gen{g}"][:,ir].astype(float),1-AG[f"af_gen{g}"][:,ir].astype(float)),
         AG[f"site_gen{g}"].astype(int),AG[f"plot_gen{g}"].astype(int)) for g in GENS}          # pools x alleles
s_=GA["kind"].astype(str)=="snp"
assert np.allclose(AG["snp_p0"],GA["p"][s_,0]) and np.array_equal(AG["snp_mn"],GA["mn"][s_]), "SNP rows of the two files differ"
SM=AG["snp_minor_nonref"].astype(bool); SP0=np.where(SM,AG["snp_p0"],1-AG["snp_p0"]).astype(float)
SB1=AG["snp_b1m"].astype(float); SPC=AG["snp_pcm"].astype(float); keep=(AG["snp_mn"]>=2)&(SP0>0)&(SP0<1)
SPOOL={g:np.where(SM[None,:],AG[f"snp_af_gen{g}"].astype(np.float32),1-AG[f"snp_af_gen{g}"].astype(np.float32))[:,keep] for g in GENS}
SP0,SB1,SPC=SP0[keep],SB1[keep],SPC[keep]; SLP0=np.log(SP0/(1-SP0))
SITE_B1=dict(zip(GA["sites"].astype(int),BIO)); GRP6=pd.qcut(pd.Series(SITE_B1),6,labels=False)
GL6={q:f"{min(v for k,v in SITE_B1.items() if GRP6[k]==q):.1f}–{max(v for k,v in SITE_B1.items() if GRP6[k]==q):.1f} °C" for q in range(6)}
CMAPG=mcolors.LinearSegmentedColormap.from_list("gardens",["#123f6d","#2166ac","#3d90b8","#5aa9a0","#c08a2e","#d1603c","#b02418","#6e0f0f"])
NORM=mcolors.Normalize(BIO.min(),BIO.max())
print("plot pools per generation:",{g:POOL[g][0].shape[0] for g in GENS},"; gardens sampled:",{g:len(np.unique(POOL[g][1])) for g in GENS},
      f"; SNP baseline pool: {keep.sum():,} SNPs")
def match_weights(ref,x,by):
    # weights for the alleles of mask x so their joint distribution over `by` [(column, n quantile bins of ref)] equals mask ref's
    code_r=np.zeros(ref.sum(),int); code_x=np.zeros(x.sum(),int); mult=1
    for col,nb in by:
        e=np.unique(np.quantile(D.loc[ref,col],np.linspace(0,1,nb+1))); e[0],e[-1]=-np.inf,np.inf
        code_r=code_r+mult*np.digitize(D.loc[ref,col],e[1:-1]); code_x=code_x+mult*np.digitize(D.loc[x,col],e[1:-1]); mult*=len(e)
    sr=pd.Series(code_r).value_counts(normalize=True); sx=pd.Series(code_x).value_counts(normalize=True)
    w=sr.reindex(code_x).fillna(0).to_numpy()/sx.reindex(code_x).to_numpy(); return w/w.mean()
def pool_rel(m,w):
    # relative frequency change sum w (p - p0) / sum w p0 of the alleles of mask m in every plot pool
    idx=np.where(m)[0]; p0=P0g[idx]; out=[]
    for g in GENS:
        X,st,pl=POOL[g]; X=X[:,idx]; ok=np.isfinite(X)
        out.append(pd.DataFrame(dict(generation=g,site=st,plot=pl,rel=(np.where(ok,X-p0,0)@w)/(ok@(w*p0)))))
    return pd.concat(out,ignore_index=True)
def group_traj(m,w,B=300,seed=0):
    # [B+1, 6 temperature groups, generation 0..3]: row 0 the estimate, rows 1..B a bootstrap over the alleles (weights held);
    # per group and generation the mean over its gardens of each garden's mean over its plot pools
    idx=np.where(m)[0]; p0=P0g[idx]; r=np.random.default_rng(seed)
    C=np.vstack([np.ones(idx.size)]+[np.bincount(r.integers(0,idx.size,idx.size),minlength=idx.size) for _ in range(B)])
    out=np.full((B+1,6,len(GENS)+1),np.nan); out[:,:,0]=0
    for gi,g in enumerate(GENS):
        X,st,_=POOL[g]; X=X[:,idx]; ok=np.isfinite(X)
        gm=pd.DataFrame((np.where(ok,X-p0,0)@(w[:,None]*C.T))/(ok@((w*p0)[:,None]*C.T))).groupby(st).mean()
        for q in range(6):
            sel=[x for x in gm.index if GRP6[x]==q]
            if sel: out[:,q,gi+1]=gm.loc[sel].mean(0).to_numpy()
    return out
def snp_bins(m):
    # bin codes of mask m's alleles and of the SNP baseline: deciles of logit p0 x terciles of carrier climate x terciles of
    # carrier kinship PC1 and of PC2, edges from the class
    ref=pd.DataFrame(dict(lp0=D.loc[m,"lp0"],b1m=D.loc[m,"b1m"],pc1=D.loc[m,"pc1"],pc2=D.loc[m,"pc2"]))
    snp=pd.DataFrame(dict(lp0=SLP0,b1m=SB1,pc1=SPC[:,0],pc2=SPC[:,1])); cr=np.zeros(len(ref),int); cs=np.zeros(len(snp),int); mult=1
    for col,nb in (("lp0",10),("b1m",3),("pc1",3),("pc2",3)):
        e=np.unique(np.quantile(ref[col],np.linspace(0,1,nb+1))); e[0],e[-1]=-np.inf,np.inf
        cr=cr+mult*np.digitize(ref[col],e[1:-1]); cs=cs+mult*np.digitize(snp[col],e[1:-1]); mult*=len(e)
    return cr,cs
def snp_weights(m):
    # SNP weights so the SNP baseline matches mask m's alleles on the bins of snp_bins
    cr,cs=snp_bins(m)
    sr=pd.Series(cr).value_counts(normalize=True); ss=pd.Series(cs).value_counts()
    w=np.where(pd.Series(cs).isin(sr.index),sr.reindex(cs).fillna(0).to_numpy()/ss.reindex(cs).to_numpy(),0.0)
    cover=sr[sr.index.isin(ss.index)].sum(); return w/w.sum()*len(SLP0),cover,int((w>0).sum())
def snp_garden(w):
    # per garden and generation: the matched SNPs' relative frequency change, mean over the garden's plot pools
    nz=w>0; ww=w[nz]; p0=SP0[nz]; out={}
    for g in GENS:
        X=SPOOL[g][:,nz]; ok=np.isfinite(X); out[g]=pd.Series((np.where(ok,X-p0,0)@ww)/(ok@(ww*p0))).groupby(POOL[g][1]).mean()
    return out
def snp_group_traj(w):
    out=np.full((6,len(GENS)+1),np.nan); out[:,0]=0; gm=snp_garden(w)
    for gi,g in enumerate(GENS):
        for q in range(6):
            sel=[x for x in gm[g].index if GRP6[x]==q]
            if sel: out[q,gi+1]=gm[g].loc[sel].mean()
    return out
def excess_traj(m,B=300,seed=0):
    # the class (unweighted) minus its own matched SNP baseline, per temperature group; [B+1, 6, generation]
    w,cover,nsnp=snp_weights(m); return group_traj(m,np.ones(int(m.sum())),B,seed)-snp_group_traj(w)[None],cover,nsnp
def garden_excess(m):
    # per garden and generation: the class's relative change minus its matched SNPs', each the mean over the garden's plot pools
    w,_,_=snp_weights(m); idx=np.where(m)[0]; p0=P0g[idx]; sg=snp_garden(w); out={}
    for g in GENS:
        X,st,_=POOL[g]; X=X[:,idx]; ok=np.isfinite(X)
        out[g]=pd.Series((np.where(ok,X-p0,0).sum(1))/(ok@p0)).groupby(st).mean()-sg[g]
    E=pd.DataFrame(out); E[0]=0.0; return E[[0]+GENS]
"""
