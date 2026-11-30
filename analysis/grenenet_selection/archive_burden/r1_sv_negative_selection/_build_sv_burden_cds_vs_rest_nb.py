#!/usr/bin/env python
"""Build+execute `sv_burden_cds_vs_rest.ipynb`: coding SVs against every other SV, in one model.

Two questions, both raised because the four context burdens correlate 0.86-0.96:

  1. Are any SVs missing from the model?  YES -- until now. UTR and intron variants are 20% of passing
     events and 24% of a founder's carried events, and they entered NO burden term in the sv4/sv6 arms.
     POOL_SET=all6 gives every context its own term and closes that gap.
  2. Do non-coding SVs really carry a POSITIVE fitness association?  POOL_SET=cds2 collapses the model to
     two burdens -- sv_CDS and sv_nonCDS (UTR + intron + TE + promoter + intergenic) -- so the claim is
     tested directly rather than inferred from four correlated coefficients.

Both on the main model's covariates: SNP coding burden, assembly route, founder origin climate and its
garden-climate interaction, SNP kinship, garden intercept and random garden slopes, fid pruned.

Jackknife and delete-d use the founder-mean GLS reduction, verified against each fitted LMM inside the
notebook. `basic` env.
"""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _main_fig_common import build, new_markdown_cell, new_code_cell, code_setup_burden as code_setup

md_title = """# Coding SVs against every other SV, pooled

The companion to `sv_burden_model.ipynb`. That notebook fits **every genomic context as its own burden**;
this one collapses the model to **two** — coding, and everything else pooled — so the contrast is estimated
directly instead of being read off six collinear coefficients.

**Why pool at all.** The context burdens correlate **0.86–0.96** across founders. With six separate terms,
each coefficient is "this context holding the other five fixed", which is a hard quantity to interpret when
the predictors move together. Two terms make the comparison explicit: coding versus the rest.

## The model

The main model with only the burden terms changed. Every covariate is retained: the matched SNP coding
burden, assembly route, founder origin climate **and its interaction with garden climate**, SNP kinship, a
garden intercept, random garden slopes, and local adaptation fitted **per garden**.

```r
y ~ snp_CDS + sv_CDS + sv_nonCDS + cactus
    + sv_CDS:bio1c + sv_nonCDS:bio1c
    + obio1c + obio1c:bio1c
    + (1 | garden) + (1 | kin) + (0 + obio1c | garden)
    + (0 + sv_CDS | garden) + (0 + sv_nonCDS | garden)
```

`sv_nonCDS` pools UTR + intron + TE + promoter + intergenic into one carried/called rate, so **every
passing SV event is in exactly one burden**. Genomic context is assigned by first match
(CDS > UTR > intron > reference TE > promoter ≤ 1 kb > intergenic), the project-wide rule.

⚠ The two predictors still correlate **r = 0.887** — collapsing to two terms does not remove the
collinearity, it makes what is being contrasted explicit.

⚠ **`sv_nonCDS` pools five contexts, and none of the five is significant when fitted separately**
(see `sv_burden_model.ipynb` §2). A significant pooled term is therefore not evidence that any particular
non-coding context drives it. §5 works out where its sign actually comes from."""

code_load = r"""
PA=f"{G}/final_models_pooled_all"
MT="_minor"                                     # burdens count each event's MINOR allele (CRTAG=_minor), SNPs too
MODE="rate"                                     # rate: carried / called (reported); count: z(carried)
MS="_count" if MODE=="count" else ""            # the fits' file tag for count burdens
bur=lambda car,cal: car if MODE=="count" else car/cal      # a burden as the model enters it (before z-scoring)
CT6=["CDS","UTR","intron","TE","promoter","intergenic"]
CC={"CDS":"#4A3B6B","nonCDS":"#C46A10","UTR":"#6B5A8E","intron":"#7E9B6B","TE":"#6B5A8E",
    "promoter":"#9084AE","intergenic":"#C6BCD8","snp_CDS":"0.25"}
def arm(tag):
    # all6 now carries an interaction on EVERY context (INTER_SET=all); cds2 already did, with two
    S=f"_x_obio1cobio1cbio1c_re0obio1cgarden{tag}_refid" + MS + ("_intall" if tag == "_all6" else "") + MT
    o={"co":pd.read_csv(f"{PA}/coef_M2p_reml{S}.csv").set_index("term"),
       "sc":pd.read_csv(f"{PA}/pooled_rate_scale_x_obio1cobio1cbio1c{tag}{MS}{MT}.csv").set_index("context"),
       "V":pd.read_csv(f"{PA}/vcov_M2p_reml{S}.csv",index_col=0),
       "vc":pd.read_csv(f"{PA}/varcomp_M2p_reml{S}.csv"),
       "gd":pd.read_csv(f"{PA}/garden_M2p_reml{S}.csv"),
       "ll":pd.read_csv(f"{PA}/loglik_M2p_reml{S}.csv").iloc[0],"suf":S}
    o["pv"]={f"sv_{c}":100/(o["sc"].loc[c,"sd_rate"]*o["sc"].loc[c,"med_called"]) for c in o["sc"].index}
    return o
M2,MAIN=arm("_cds2"),arm("_all6")                # MAIN = the reported six-context model
# the burden x garden-temperature interactions, judged by likelihood-ratio test: ML refits with and
# without that single interaction, 1 df. Reported uncorrected.
def lrts(o,terms):
    ll=lambda n: pd.read_csv(f"{PA}/loglik_{n}{o['suf']}.csv").logLik[0]
    return {t: stats.chi2.sf(2*(ll("M2p_ml")-ll(f"M2p_ml_drop_{t}")),1) for t in terms}
M2["LRT"]=lrts(M2,["sv_CDS","sv_nonCDS"])
# PERMUTATION NULL for the interactions, one per arm. Each replicate shuffles which temperature belongs
# to which garden and refits: founders keep their burdens and kinship, gardens keep their own mean
# fitness, and only the garden-identity/temperature pairing is destroyed. Needed because these terms
# carry only 31 gardens of information and their garden random slopes sit at the variance boundary, so
# the Wald/LRT p-values are anti-conservative. Main effects are reported as fitted -- there permutation
# and bootstrap agree with Wald to three decimals.
import glob as _glob
def perm_p(o, terms):
    fs=_glob.glob(f"{PA}/perm/perm_M2p_reml{o['suf']}_*.csv")
    if not fs: return {}, {}, 0
    PR=pd.concat([pd.read_csv(f) for f in fs],ignore_index=True)
    pp,sd={},{}
    for t in terms:
        nm=f"{t}:bio1c"; nz=PR[PR.term==nm].z.to_numpy()
        if not len(nz): continue
        pp[t]=(np.sum(np.abs(nz)>=abs(o["co"].loc[nm,"z"]))+1)/(len(nz)+1); sd[t]=nz.std(ddof=1)
    return pp, sd, int(PR.seed.nunique())
M2["PP"],M2["PSD"],NPERM2=perm_p(M2,["sv_CDS","sv_nonCDS"])
print(f"permutation replicates -- cds2 {NPERM2}")
CAT=pd.read_csv(f"{G}/sv_event_catalog.csv"); AP=CAT[CAT.passes]
B=pd.read_csv(f"{G}/founder_burden_event{MT}.csv",dtype={"founder":str})
car={c:B[f"ins_all_{c}_all"]+B[f"del_all_{c}_all"] for c in CT6}
cal={c:B[f"called_ins_all_{c}_all"]+B[f"called_del_all_{c}_all"] for c in CT6}
IN4={"CDS","TE","promoter","intergenic"}
print("SV events by genomic context, and where each went before these fits:\n")
print(pd.DataFrame([{"context":c,"events":int((AP.context==c).sum()),
                     "median carried per founder":int(car[c].median()),
                     "in the 4-context model":"yes" if c in IN4 else "NO -- entered nothing"}
                    for c in CT6]).to_string(index=False))
mis=int(AP.context.isin({"UTR","intron"}).sum())
print(f"\n  omitted: {mis:,} of {len(AP):,} events = {100*mis/len(AP):.1f}%; "
      f"{int((car['UTR']+car['intron']).median()):,} of {int(sum(car[c] for c in CT6).median()):,} "
      f"carried per founder = {100*(car['UTR']+car['intron']).median()/sum(car[c] for c in CT6).median():.0f}%")
rc=bur(car["CDS"],cal["CDS"]); rn=bur(sum(car[c] for c in CT6 if c!="CDS"),sum(cal[c] for c in CT6 if c!="CDS"))
print(f"\n  correlation of the coding burden with the non-coding burden across founders: "
      f"r = {np.corrcoef(rc,rn)[0,1]:+.3f}")
for nm,o in (("cds2",M2),):
    print(f"  {nm:<6} logLik {o['ll'].logLik:.4f}  df {int(o['ll'].df)}  singular {o['ll'].singular}")
"""

md_cds2 = """## 1 · Coding against everything else

Two burdens only — `sv_CDS` and `sv_nonCDS`, the latter pooling UTR + intron + TE + promoter + intergenic.
Every passing SV event is in exactly one of them, and the contrast the four-context model only implied is
now a single estimable difference.

The two are on very different per-variant scales, so both are reported: **per SD of the burden** (what the
model fits) and **per carried variant** (what is comparable between them). A founder carries a median of
149 coding and 1,827 non-coding events, so one SD of the non-coding burden is ~17× more variants."""

code_cds2 = r"""
T2=["sv_CDS","sv_nonCDS"]
fig,axs=plt.subplots(1,2,figsize=(11.4,2.9),gridspec_kw=dict(wspace=0.42))
for k,(ax,scale,xl) in enumerate(zip(axs,(False,True),
        ("per SD of the burden  (the model's own scale)","% fitness per carried variant"))):
    style(ax); panel(ax,"ab"[k],x=-0.26); ax.axvline(0,color="0.35",lw=1,ls="--")
    for i,t in enumerate(T2):
        kk=M2["pv"][t] if scale else 1.0
        e,se=M2["co"].loc[t,"estimate"]*kk, M2["co"].loc[t,"se"]*kk
        col=CC["CDS"] if t=="sv_CDS" else CC["nonCDS"]
        ax.errorbar(e,i,xerr=1.96*se,fmt="o",color=col,mfc=col,mew=1.2,ms=7.5,capsize=2.5,zorder=3)
        ax.annotate(f"p = {M2['co'].loc[t,'p']:.3g}",xy=(0.985,i),xycoords=("axes fraction","data"),
                    ha="right",va="center",fontsize=7,color="0.35")
        if i<len(T2)-1: ax.axhline(i+0.5,color="0.93",lw=0.8)
    ax.set_yticks(range(2)); ax.set_yticklabels(["coding","everything else"],fontsize=9)
    ax.invert_yaxis(); ax.set_ylim(1.5,-0.5)
    x0,x1=ax.get_xlim(); ax.set_xlim(x0,x1+0.32*(x1-x0)); ax.set_xlabel(xl,fontsize=8.5)
save(fig,"cdsrest_two_term",nb=True); plt.show()
print("CODING vs EVERYTHING ELSE\n")
rows=[]
for t in T2:
    kk=M2["pv"][t]; e,se=M2["co"].loc[t,"estimate"],M2["co"].loc[t,"se"]
    rows.append({"burden":t,"per SD":f"{e:+.4f} ± {se:.4f}","Wald p":f"{M2['co'].loc[t,'p']:.4g}",
                 "1 SD =":f"{100/kk:.0f} variants","median carried":f"{M2['sc'].loc[t[3:],'med_carried']:.0f}",
                 "%/carried variant":f"{e*kk:+.4f}",
                 "95% CI":f"[{(e-1.96*se)*kk:+.3f}, {(e+1.96*se)*kk:+.3f}]"})
print(pd.DataFrame(rows).to_string(index=False))
ka,kb=M2["pv"]["sv_CDS"],M2["pv"]["sv_nonCDS"]
dd=M2["co"].loc["sv_CDS","estimate"]*ka-M2["co"].loc["sv_nonCDS","estimate"]*kb
vv=(M2["V"].loc["sv_CDS","sv_CDS"]*ka**2+M2["V"].loc["sv_nonCDS","sv_nonCDS"]*kb**2
    -2*M2["V"].loc["sv_CDS","sv_nonCDS"]*ka*kb)
zz=dd/np.sqrt(vv)
print(f"\nCONTRAST (per carried variant): coding - non-coding = {dd:+.4f}%   z = {zz:+.2f}   "
      f"p = {2*stats.norm.sf(abs(zz)):.3g}")
print(f"\nthe two burdens correlate r = {np.corrcoef(rc,rn)[0,1]:+.3f} in the design matrix, so this is a")
print("contrast between two strongly collinear predictors -- which is exactly what makes it worth")
print("estimating directly rather than inferring from four separate context coefficients.")
"""

md_int = """## 2 · The garden-temperature interactions

The burden effects above are at a garden of average temperature. Each arm also fits an interaction with
garden temperature for its main burdens, judged by likelihood-ratio test — ML refits with and without that
single interaction, 1 df. Two interactions are fitted in `cds2` and three in `all6`; p-values are reported
as they come, uncorrected.

Filled markers are p < 0.05. **`sv_nonCDS × temperature` is much the strongest, p = 0.003**; `sv_CDS ×
temperature` is 0.026 here and 0.043 in `all6`; the separate TE and promoter interactions are 0.09.

Read the non-coding one cautiously. Pooling five contexts into one term concentrates them: the very same
variants, fitted as separate contexts in `all6`, give 0.093 and 0.095. And it is an interaction on a main
effect whose own interpretation is unresolved (§8)."""

code_int = r'''
fig,a=plt.subplots(figsize=(7.6,2.7)); style(a); a.axvline(0,color="0.35",lw=1,ls="--")
TT=["sv_CDS","sv_nonCDS"]
for i,t in enumerate(TT):
    n=f"{t}:bio1c"; kk=M2["pv"][t]
    e,se=M2["co"].loc[n,"estimate"]*kk, M2["co"].loc[n,"se"]*kk
    col=CC.get(t[3:],"#4A3B6B"); pp=M2["PP"].get(t,M2["LRT"][t])
    a.errorbar(e,i,xerr=1.96*se,fmt="o",color=col,mfc=col if pp<0.05 else "white",
               mew=1.2,ms=7,capsize=2.5,zorder=3)
    a.annotate(f"perm p = {pp:.3g}",xy=(0.985,i),xycoords=("axes fraction","data"),
               ha="right",va="center",fontsize=7,color="0.35")
    if i<len(TT)-1: a.axhline(i+0.5,color="0.93",lw=0.8)
a.set_yticks(range(len(TT))); a.set_yticklabels(["coding","everything else"],fontsize=8.5)
a.set_ylim(len(TT)-0.5,-0.5)
x0,x1=a.get_xlim(); a.set_xlim(x0,x1+0.34*(x1-x0))
a.set_xlabel("change in % fitness per carried variant per degC  (95% CI)",fontsize=8.5)
save(fig,"cdsrest_interactions",nb=True); plt.show()
print(f"POOLED MODEL -- garden-temperature interactions ({NPERM2} permutation replicates)\n")
print(pd.DataFrame([{"interaction":f"{t}:bio1c",
    "%/variant/degC":f"{M2['co'].loc[t+':bio1c','estimate']*M2['pv'][t]:+.5f}",
    "Wald p":f"{M2['co'].loc[t+':bio1c','p']:.3g}","LRT p":f"{M2['LRT'][t]:.3g}",
    "PERMUTATION p":f"{M2['PP'].get(t,float('nan')):.3g}",
    "null SD of z":f"{M2['PSD'].get(t,float('nan')):.2f}",
    "p < 0.05":M2["PP"].get(t,M2["LRT"][t])<0.05} for t in TT]).to_string(index=False))
print("\n  Judged on the permutation null, not the model's own: these terms carry only 31 gardens of")
print("  information and their garden random slopes sit at the variance boundary, so Wald and LRT are")
print("  anti-conservative. Main effects are reported as fitted -- there permutation and bootstrap")
print("  agree with Wald to three decimals.")
_sig=[c for c in ["UTR","intron","TE","promoter","intergenic"] if MAIN["co"].loc[f"sv_{c}","p"]<0.05]
print("\n  sv_nonCDS pools five contexts. Fitted separately (the six-context model), significant main effects: "
      + (", ".join(f"{c} (p {MAIN['co'].loc[f'sv_{c}','p']:.2g})" for c in _sig) if _sig else "none") + ".")
print("  The pooled term is a sum over all five, not evidence that a particular one drives it (see the reading section).")
'''


md_jack = """## 3 · Jackknife — is either coefficient driven by particular ecotypes?

Both burdens refitted 231 times, each leaving out one ecotype. The **y-axis is the coefficient itself**, so
it reads against the two lines that matter: the full-sample estimate and zero.

Leave-one-out is affordable because averaging the response over the 31 gardens reduces the mixed model to a
231-observation GLS. The cell first checks that reduction reproduces the fitted LMM — it does, to machine
precision — so the jackknife is a statement about the real model.

The delete-d panel repeats it dropping a random **10 %** and **20 %** of ecotypes, 600 times each. The
**delete-d jackknife SE** rescales the subsample spread back to full sample size; if it stays flat as more
of the panel is dropped, no subset of ecotypes is holding the estimate up."""

code_jack = r"""
from scipy import linalg
L=pd.read_csv(f"{G}/onestage_all/long.csv",dtype={"founder":str})
K=pd.read_csv(f"{G}/onestage_all/kinship.csv",index_col=0)
K.index=K.index.astype(str); K.columns=K.columns.astype(str)
zz_=lambda v:(v-v.mean())/v.std(ddof=1)
P=pd.DataFrame({"founder":B.founder})
P["sv_CDS"]=zz_(bur(car["CDS"],cal["CDS"]))
P["sv_nonCDS"]=zz_(bur(sum(car[c] for c in CT6 if c!="CDS"),sum(cal[c] for c in CT6 if c!="CDS")))
P["obio1c"]=B.bio1-B.bio1.mean()
P["snp_CDS"]=zz_(bur(B.snp_all_CDS_all,B.called_snp_all_CDS_all))     # as fitted: minor-allele SNP coding count (count mode, 2026-10-16) or rate
P=P.merge(L.drop_duplicates("founder")[["founder","cactus"]],on="founder")
D=P.merge(L.groupby("founder").y.mean().rename("ybar").reset_index(),on="founder").set_index("founder")
fo=D.index.to_list(); n_g=L.garden.nunique()
gv=lambda g: float(M2["vc"][M2["vc"].grp==g].vcov.iloc[0])
V=gv("kin")*K.loc[fo,fo].to_numpy()+(gv("Residual")/n_g)*np.eye(len(D))
Vi=np.linalg.inv(V); Vfull=V
TERMS=["snp_CDS","sv_CDS","sv_nonCDS","cactus","obio1c"]
X=np.column_stack([np.ones(len(D))]+[D[c].to_numpy(float) for c in TERMS]); y=D.ybar.to_numpy(float)
def gls(Xm,ym,Vim):
    A=Xm.T@Vim@Xm; b=np.linalg.solve(A,Xm.T@Vim@ym); return b,np.sqrt(np.diag(np.linalg.inv(A)))
b0,se0=gls(X,y,Vi)
print("VALIDATION -- founder-mean GLS against the fitted mixed model:")
for i,t in enumerate(["(Intercept)"]+TERMS):
    if t in M2["co"].index:
        print(f"  {t:<12} GLS {b0[i]:+.5f}   LMM {M2['co'].loc[t,'estimate']:+.5f}   "
              f"diff {abs(b0[i]-M2['co'].loc[t,'estimate']):.2e}")
n=len(y); JD={}
for t in ("sv_CDS","sv_nonCDS"):
    J=TERMS.index(t)+1; dfb=np.zeros(n)
    for i in range(n):
        m=np.ones(n,bool); m[i]=False
        dfb[i]=gls(X[m],y[m],np.linalg.inv(Vfull[np.ix_(m,m)]))[0][J]-b0[J]
    JD[t]=(J,b0[J]+dfb)
rng=np.random.default_rng(0); R=600; SUB={}
for t in ("sv_CDS","sv_nonCDS"):
    J=JD[t][0]; SUB[t]={}
    for frac,lab in ((0.10,"10%"),(0.20,"20%")):
        d=int(round(frac*n)); bs=[];ps=[]
        for _ in range(R):
            m=np.ones(n,bool); m[rng.choice(n,d,replace=False)]=False
            bb,ss=gls(X[m],y[m],np.linalg.inv(Vfull[np.ix_(m,m)]))
            bs.append(bb[J]); ps.append(2*stats.norm.sf(abs(bb[J]/ss[J])))
        bs=np.array(bs); SUB[t][lab]=(bs,np.array(ps),np.sqrt(((n-d)/d)*np.mean((bs-bs.mean())**2)))
fig,axs=plt.subplots(1,2,figsize=(11.4,3.4),gridspec_kw=dict(wspace=0.30))
for k,t in enumerate(("sv_CDS","sv_nonCDS")):
    a=axs[k]; style(a,axis="x"); panel(a,"ab"[k],x=-0.10)
    J,loo=JD[t]; col=CC["CDS"] if t=="sv_CDS" else CC["nonCDS"]
    lo,hi=b0[J]-1.96*se0[J],b0[J]+1.96*se0[J]
    a.axhspan(lo,hi,color=col,alpha=0.10,lw=0); a.axhline(b0[J],color=col,lw=1.4)
    a.axhline(0,color="0.25",lw=1.5)
    a.scatter(np.zeros(n)+rng.normal(0,0.05,n),loo,s=7,color=col,alpha=0.5,lw=0,zorder=3)
    for j,(lab,xx) in enumerate((("10%",1),("20%",2))):
        bs=SUB[t][lab][0]
        a.scatter(xx+rng.normal(0,0.07,len(bs)),bs,s=4,color=col,alpha=0.25,lw=0,zorder=3)
        a.plot([xx-0.28,xx+0.28],[np.median(bs)]*2,color="0.15",lw=1.5,zorder=5)
    a.set_xticks([0,1,2]); a.set_xticklabels(["1 ecotype","10%","20%"],fontsize=8)
    a.set_xlim(-0.55,2.5); a.set_xlabel("ecotypes dropped at random, per refit",fontsize=8.5)
    a.set_ylabel(f"{t} coefficient",fontsize=8.5)
    a.annotate({"sv_CDS":"coding","sv_nonCDS":"everything else"}[t],xy=(0,1.03),
               xycoords="axes fraction",fontsize=9,color=col,va="bottom")
save(fig,"cdsrest_jackknife",nb=True); plt.show()
print("\nJACKKNIFE and DELETE-d\n")
for t in ("sv_CDS","sv_nonCDS"):
    J,loo=JD[t]
    print(f"  {t}   full-sample {b0[J]:+.5f} ± {se0[J]:.5f}")
    print(f"    leave-one-out : {loo.min():+.5f} to {loo.max():+.5f};  "
          f"{100*(np.sign(loo)==np.sign(b0[J])).mean():.0f}% keep the sign")
    for lab in ("10%","20%"):
        bs,ps,js=SUB[t][lab]
        print(f"    drop {lab:<4}     : {np.percentile(bs,2.5):+.5f} to {np.percentile(bs,97.5):+.5f} (95%);  "
              f"{100*(np.sign(bs)==np.sign(b0[J])).mean():.0f}% keep the sign, "
              f"{100*(ps<0.05).mean():.0f}% p<0.05;  delete-d jack SE {js:.5f}")
    print()
"""

md_gard = """## 4 · Coding and non-coding, garden by garden

Each garden's own effect of the two burdens, **from the full model**: the fixed part, plus its temperature
term, plus that garden's random slope. Every covariate is in simultaneously — kinship, the SNP coding
burden, assembly route, origin climate, local adaptation fitted per garden, and the other burden. These
are not separate per-garden regressions of fitness on burden; the whole point of the covariates is that
the per-garden number is the conditional effect, not a marginal correlation.

**Red** marks gardens where the effect is positive. The line is the model's fitted temperature trend with
its 95 % CI; grey bars are ± 1.96 conditional SD of each garden's slope."""

code_gard = r'''
GDC=M2["gd"]; TT=["sv_CDS","sv_nonCDS"]
LBC={"sv_CDS":"coding","sv_nonCDS":"everything else"}
fig,axs=plt.subplots(1,2,figsize=(9.6,3.6))
for a,T in zip(axs,TT):
    style(a,axis="both"); a.axhline(0,color="0.4",lw=0.9,ls="--")
    sc=M2["pv"][T]; g=GDC[GDC.term==T]; b=sc*g.total.to_numpy(); xg=g.bio1.to_numpy()
    er=1.96*sc*g.cond_sd.to_numpy(); pos=b>0
    a.errorbar(xg,b,yerr=er,fmt="none",ecolor="0.85",elinewidth=0.8,zorder=1)
    a.scatter(xg[~pos],b[~pos],s=36,color=CC[T.split("_")[1]],edgecolor="0.25",linewidth=0.4,zorder=3)
    a.scatter(xg[pos],b[pos],s=36,color="#C0392B",edgecolor="0.25",linewidth=0.4,zorder=3)
    xx=np.linspace(xg.min(),xg.max(),60); xc=xx-xg.mean(); i1=f"{T}:bio1c"
    co,VV2=M2["co"],M2["V"]
    fit=co.loc[T,"estimate"]+co.loc[i1,"estimate"]*xc
    v=VV2.loc[T,T]+xc**2*VV2.loc[i1,i1]+2*xc*VV2.loc[T,i1]
    a.fill_between(xx,sc*(fit-1.96*np.sqrt(v)),sc*(fit+1.96*np.sqrt(v)),
                   color=CC[T.split("_")[1]],alpha=0.15,lw=0)
    a.plot(xx,sc*fit,color=CC[T.split("_")[1]],lw=1.8,zorder=2)
    a.annotate(f"{LBC[T]}\n{(b>0).sum()}/{len(g)} gardens positive\n"
               f"slope {sc*co.loc[i1,'estimate']:+.3f}%/degC, perm p = {M2['PP'].get(T,M2['LRT'][T]):.2g}",
               xy=(0.03,0.97),xycoords="axes fraction",va="top",ha="left",fontsize=7.4,color="0.25")
    y0,y1=a.get_ylim(); a.set_ylim(y0,y1+0.30*(y1-y0))
    a.set_xlabel("garden temperature  bio1 (degC)",fontsize=8)
    a.set_ylabel("% per carried variant, per garden",fontsize=7.5)
fig.subplots_adjust(wspace=0.30)
save(fig,"cdsrest_by_garden",nb=True); plt.show()
for T in TT:
    g=GDC[GDC.term==T]; b=M2["pv"][T]*g.total.to_numpy()
    print(f"{LBC[T]:16s} per garden {b.min():+.3f}% .. {b.max():+.3f}%   "
          f"positive in {(b>0).sum():2d}/{len(g)} gardens")
r=np.corrcoef(GDC[GDC.term=="sv_nonCDS"].slope_blup,GDC[GDC.term=="obio1c"].slope_blup)[0,1]
print(f"\ncorrelation of the per-garden non-coding slope with the per-garden local-adaptation slope "
      f"(random parts only): r = {r:+.3f}")
'''

md_pergarden = """### Garden by garden, as the model fits it

The panel you asked for, one per garden, ordered by garden temperature — but the y axis is **not** raw
ecotype fitness and the line is **not** a per-garden regression of fitness on burden.

Each point is a **partial residual** from the full model: that founder's fitness in that garden with every
other covariate already removed — kinship, the SNP coding burden, assembly route, origin climate, local
adaptation fitted per garden, and the other burden. The coloured line is that garden's **conditional**
effect from the model, fixed part + temperature term + its random slope; by construction it is the slope
through those points. The grey dashed line is the raw within-garden regression of fitness on burden, with
nothing controlled, so the two can be read against each other.

The number in each panel is the model's slope for that garden, in % per carried variant, printed **red**
where it is positive."""

code_pergarden = r'''
MSUF=M2["suf"]
RS=pd.read_csv(f"{PA}/resid_M2p_reml{MSUF}.csv",dtype={"founder":str,"garden":str})
GDX=M2["gd"]; TT=["sv_CDS","sv_nonCDS"]; LBP={"sv_CDS":"coding","sv_nonCDS":"everything else"}
gb=GDX.drop_duplicates("garden")[["garden","bio1"]].copy(); gb["garden"]=gb.garden.astype(str)
order=gb.sort_values("bio1").garden.to_list(); bio=dict(zip(gb.garden,gb.bio1))
NORM=mpl.colors.Normalize(min(bio.values()),max(bio.values())); CM=plt.get_cmap("coolwarm")
NEGC,POSC="#1F4E79","#C0392B"                      # negative slope / positive slope
fig,axs=plt.subplots(len(TT),len(order),figsize=(0.80*len(order),2.0*len(TT)),
                     sharex=True,sharey="row",gridspec_kw=dict(hspace=0.34,wspace=0.05))
axs=np.atleast_2d(axs)
for ri,T in enumerate(TT):
    sc=M2["pv"][T]; tot={str(r.garden):r.total for r in GDX[GDX.term==T].itertuples()}
    pr=RS.resid+RS.garden.map(tot).to_numpy()*RS[T].to_numpy()      # component + residual
    ylo,yhi=np.percentile(pr,[1,99]); xlo,xhi=RS[T].min(),RS[T].max()
    for ci,gname in enumerate(order):
        a=axs[ri,ci]; m=(RS.garden==gname).to_numpy()
        x=RS[T].to_numpy()[m]; yv=pr.to_numpy()[m]
        lc=NEGC if tot[gname]<0 else POSC                # the line is coloured by the SIGN of the slope
        a.scatter(x,yv,s=2.2,color="0.45",alpha=0.13,linewidth=0,rasterized=True)
        xx=np.array([x.min(),x.max()])
        a.plot(xx,tot[gname]*(xx-x.mean())+yv.mean(),color=lc,lw=1.8,zorder=3)
        rw=np.polyfit(x,RS.y.to_numpy()[m],1)[0]                    # raw, nothing controlled
        a.plot(xx,rw*(xx-x.mean())+yv.mean(),color="0.45",lw=0.9,ls="--",zorder=2)
        b=sc*tot[gname]
        a.annotate(f"{b:+.2f}",xy=(0.5,-0.02),xycoords="axes fraction",ha="center",va="top",
                   fontsize=5.8,color=lc)
        a.set_ylim(ylo,yhi); a.set_xlim(xlo-0.15,xhi+0.15)
        a.set_xticks([]); a.set_yticks([]); [sp.set_linewidth(0.4) for sp in a.spines.values()]
        if ri==0: a.annotate(gname,xy=(0.5,1.04),xycoords="axes fraction",ha="center",fontsize=5.8,
                             color=tuple(0.80*np.array(CM(NORM(bio[gname]))[:3])),weight="bold")
        if ci==0: a.set_ylabel(f"partial residual\n{LBP[T]}",fontsize=7)
fig.supxlabel(f"burden (z-scored {'count' if MODE=='count' else 'rate'}) -- one panel per garden, ordered by garden temperature",
              fontsize=8.5,y=0.02)
cb=fig.colorbar(mpl.cm.ScalarMappable(norm=NORM,cmap=CM),ax=axs,pad=0.006,fraction=0.012,aspect=34)
cb.set_label("garden bio1 (degC) -- colour of the garden number",fontsize=7.5)
cb.ax.tick_params(labelsize=6)
save(fig,"cdsrest_per_garden_panels",nb=True); plt.show()
print("per-garden CONDITIONAL slope (full model) vs RAW within-garden slope, % per carried variant\n")
for T in TT:
    sc=M2["pv"][T]; tot={str(r.garden):r.total for r in GDX[GDX.term==T].itertuples()}
    rw=np.array([sc*np.polyfit(RS[T].to_numpy()[(RS.garden==g).to_numpy()],
                               RS.y.to_numpy()[(RS.garden==g).to_numpy()],1)[0] for g in order])
    cd=np.array([sc*tot[g] for g in order])
    print(f"{LBP[T]:18s} conditional {cd.min():+.2f}..{cd.max():+.2f}, positive in {(cd>0).sum():2d}/{len(order)}"
          f"   |   raw {rw.min():+.2f}..{rw.max():+.2f}, positive in {(rw>0).sum():2d}/{len(order)}"
          f"   |   r(raw, conditional) = {np.corrcoef(rw,cd)[0,1]:+.2f}")
'''
md_ladder = """## 5 · Why the non-coding coefficient is positive

The non-coding burden does **not** start out positively associated with fitness. On its own, with nothing
controlled, more non-coding SVs go with **lower** fitness. The positive coefficient in the reported model is
produced by the covariates — and the question worth answering is *which one*.

So each row here adds **exactly one covariate** to the bare model at the top, not one on top of the row
above. Rows are therefore directly comparable to the first row and to each other: whatever moves the
estimate is that covariate's own doing, with nothing else in the way. The last row is all of them together
and **is** the reported model's main effect (the founder-mean GLS reproduces it to ~1e-13, checked below).
One of the rows needs a word. **Climatic distance** is how far a founder's home climate sits from the
gardens it was planted in, averaged over the 31 — the founder-level form of local adaptation. It is not a
relabelling of origin climate: founders from *either* extreme of the range are far from more gardens than
founders from the middle, so it is a curvature in origin climate rather than a copy of it (both
correlations are printed below). The origin × garden-climate *interaction* cannot be shown here at all —
the design is balanced, so it averages to zero in the founder-mean reduction. The fitted model carries it
and the bottom row matches that fit, so it is accounted for but not separable in this figure.

Red is a positive estimate, navy negative; filled markers are p < 0.05. The vertical dashed line marks
the bare estimate, and an arrow is drawn on any row whose single covariate **flips the sign** — that is
the thing to look for.

What it shows: **three covariates each flip the non-coding sign on their own**, and all three are proxies
for coding damage — SNP kinship, the SNP coding burden, and the coding SV burden. The SNP coding burden
does the most of any single one. Assembly route and founder origin climate do not flip it; they push it
further negative. The coding burden in panel (b) never flips under any of them.

That pattern is the interpretation: on its own the non-coding burden is largely a proxy for overall
deleterious load — **74 %** of its variance sits in the top 10 kinship PCs, against **61 %** for the coding
burden — so conditioning on any decent measure of that load leaves a residual that is no longer harmful.

⚠ Read this as an explanation of the parametrisation, not as a menu to choose from. The bottom row is the
model; the rows above it exist to show where its value comes from."""

code_ladder = r'''
CTX6L=["CDS","UTR","intron","TE","promoter","intergenic"]
LL=pd.read_csv(f"{G}/onestage_all/long.csv",dtype={"founder":str})
KK=pd.read_csv(f"{G}/onestage_all/kinship.csv",index_col=0)
KK.index=KK.index.astype(str); KK.columns=KK.columns.astype(str)
BB=pd.read_csv(f"{G}/founder_burden_event{MT}.csv",dtype={"founder":str})
zzl=lambda v:(v-v.mean())/v.std(ddof=1)
carl={c:BB[f"ins_all_{c}_all"]+BB[f"del_all_{c}_all"] for c in CTX6L}
call={c:BB[f"called_ins_all_{c}_all"]+BB[f"called_del_all_{c}_all"] for c in CTX6L}
PP=pd.DataFrame({"founder":BB.founder})
PP["sv_CDS"]=zzl(bur(carl["CDS"],call["CDS"]))
PP["sv_nonCDS"]=zzl(bur(sum(carl[c] for c in CTX6L if c!="CDS"),sum(call[c] for c in CTX6L if c!="CDS")))
PP["obio1c"]=BB.bio1-BB.bio1.mean()
# climatic distance: how far this founder's home climate sits from the gardens it was planted in,
# averaged over the 31 of them. Founders from the extremes of the climate range are far from more
# gardens than founders from the middle, so this is NOT a relabelling of origin climate -- it is
# U-shaped in it (the correlation is printed below). It is the founder-level form of local adaptation.
GBIO=LL.groupby("garden").bio1.first().to_numpy()
PP["cdist"]=zzl(np.array([np.abs(GBIO-o).mean() for o in BB.bio1.to_numpy(float)]))
PP["snp_CDS"]=zzl(bur(BB.snp_all_CDS_all,BB.called_snp_all_CDS_all))   # as fitted: minor-allele SNP coding count (count mode, 2026-10-16) or rate
PP=PP.merge(LL.drop_duplicates("founder")[["founder","cactus"]],on="founder")
DD=PP.merge(LL.groupby("founder").y.mean().rename("ybar").reset_index(),on="founder").set_index("founder")
fol=DD.index.to_list(); ngl=LL.garden.nunique(); yy=DD.ybar.to_numpy(float)
vcl=pd.read_csv(f"{PA}/varcomp_M2p_reml{MSUF}.csv")
gvl=lambda g: float(vcl[vcl.grp==g].vcov.iloc[0]) if (vcl.grp==g).any() else 0.0
Ik=np.eye(len(DD))
VK=gvl("kin")*KK.loc[fol,fol].to_numpy()+(gvl("Residual")/ngl)*Ik      # kinship structure retained
VN=(gvl("kin")+gvl("Residual")/ngl)*Ik                                # same total variance, no structure
def glsl(cols,Vm):
    X=np.column_stack([np.ones(len(DD))]+[DD[c].to_numpy(float) for c in cols])
    Vi=np.linalg.inv(Vm); A=X.T@Vi@X; bb=np.linalg.solve(A,X.T@Vi@yy)
    se=np.sqrt(np.diag(np.linalg.inv(A)))
    return {c:(bb[i+1],se[i+1]) for i,c in enumerate(cols)}
LAD=[("the burden on its own",        [], VN),
     ("+ SNP kinship",                [], VK),
     ("+ SNP coding burden",   ["snp_CDS"], VN),
     ("+ assembly route",       ["cactus"], VN),
     ("+ founder origin climate",["obio1c"],VN),
     ("+ climatic distance",    ["cdist"],  VN),
     ("+ THE OTHER SV BURDEN",  ["OTHER"],  VN),
     ("ALL OF THEM = the model",["snp_CDS","cactus","obio1c","OTHER"], VK)]
fig,axs=plt.subplots(1,2,figsize=(12.8,4.3),gridspec_kw=dict(wspace=1.15))
res={}
for a,T in zip(axs,["sv_nonCDS","sv_CDS"]):
    style(a); a.axvline(0,color="0.35",lw=1,ls="--")
    other="sv_CDS" if T=="sv_nonCDS" else "sv_nonCDS"; k=M2["pv"][T]; rows=[]
    base=None
    for i,(lab,nui,Vm) in enumerate(LAD):
        cols=[T]+[other if c=="OTHER" else c for c in nui]
        e,s=glsl(cols,Vm)[T]; e,s=e*k,s*k
        if i==0:
            base=e
            # the bare estimate, drawn as a reference so every row's movement is read against it
            a.axvline(base,color="0.55",lw=1.0,ls=(0,(2,2)),zorder=1)
            a.annotate("no covariates",xy=(base,len(LAD)-0.45),xycoords=("data","data"),
                       rotation=90,ha="right",va="bottom",fontsize=6.4,color="0.5")
        p=2*stats.norm.sf(abs(e/s)); c=POSC if e>0 else NEGC
        flip=i>0 and np.sign(e)!=np.sign(base)
        if flip:
            a.annotate("",xy=(e,i),xytext=(base,i),
                       arrowprops=dict(arrowstyle="-|>",color=c,lw=1.0,alpha=0.45,
                                       shrinkA=0,shrinkB=7),zorder=2)
        a.errorbar(e,i,xerr=1.96*s,fmt="o",color=c,mfc=c if p<0.05 else "white",
                   mew=1.3,ms=7.5,capsize=2.5,zorder=3)
        if flip:
            a.annotate("sign flips",xy=(e,i-0.30),ha="center",va="bottom",fontsize=6.4,
                       color=c,fontweight="bold")
        if i<len(LAD)-1: a.axhline(i+0.5,color="0.93",lw=0.8)
        rows.append({"added":lab,"%/carried variant":f"{e:+.4f}",
                     "95% CI":f"[{e-1.96*s:+.3f}, {e+1.96*s:+.3f}]","p":f"{p:.4g}",
                     "flips":"yes" if flip else ""})
        a.annotate(f"p = {p:.3g}",xy=(1.03,i),xycoords=("axes fraction","data"),ha="left",
                   va="center",fontsize=7,color="0.35",annotation_clip=False)
    a.annotate("a   non-coding burden" if T=="sv_nonCDS" else "b   coding burden",
               xy=(0,1.06),xycoords="axes fraction",fontsize=9,fontweight="bold",color="0.3")
    a.axhline(0.5,color="0.6",lw=1.0,ls="--")
    a.axhline(len(LAD)-1.5,color="0.6",lw=1.0,ls="--")
    a.set_yticks(range(len(LAD)))
    a.set_yticklabels([l.replace("THE OTHER SV BURDEN",
                       "coding SV burden" if T=="sv_nonCDS" else "non-coding SV burden")
                       for l,_,_ in LAD],fontsize=8)
    a.set_ylim(len(LAD)-0.5,-0.5)
    a.set_xlabel(f"{'non-coding' if T=='sv_nonCDS' else 'coding'} burden, "
                 "% fitness per carried variant  (95% CI)",fontsize=8)
    res[T]=pd.DataFrame(rows)
save(fig,"cdsrest_covariate_one_at_a_time",nb=True); plt.show()
for T in ("sv_nonCDS","sv_CDS"):
    print(f"\n{'NON-CODING' if T=='sv_nonCDS' else 'CODING'} burden, ONE covariate added at a time:")
    print(res[T].to_string(index=False))
    base=float(res[T]["%/carried variant"].iloc[0])
    print(f"  starting point (no covariates): {base:+.4f}")
    for _,r in res[T].iloc[1:-1].iterrows():
        v=float(r["%/carried variant"])
        print(f"    {r['added']:28s} -> {v:+.4f}   moves it {v-base:+.4f}"
              + ("   <- SIGN FLIPS" if np.sign(v)!=np.sign(base) else ""))
    lm=M2["co"].loc[T,"estimate"]*M2["pv"][T]
    print(f"  last row vs the fitted LMM: {float(res[T]['%/carried variant'].iloc[-1]):+.4f} "
          f"vs {lm:+.4f}   diff {abs(float(res[T]['%/carried variant'].iloc[-1])-lm):.2e}")
rc1=stats.pearsonr(DD.cdist,DD.obio1c)[0]
rc2=stats.pearsonr(DD.cdist,DD.obio1c**2)[0]
print(f"\n  climatic distance vs origin climate: r = {rc1:+.3f};  vs origin climate SQUARED: r = {rc2:+.3f}")
print("  -- it is a curvature in origin climate, not a copy of it: founders from either extreme of the")
print("     range sit far from more gardens than founders from the middle do.")
print("\n  NOTE: the origin x garden-climate INTERACTION itself cannot appear in this figure. The design is")
print("  balanced, so averaging over the 31 gardens sends every x bio1c term to zero by construction --")
print("  which is exactly why the founder-mean reduction reproduces the main effects. The fitted LMM does")
print("  carry obio1c:bio1c, and the bottom row matches it, so it is accounted for, just not separable here.")
ev,EV=np.linalg.eigh(KK.loc[fol,fol].to_numpy()); pcs=EV[:,::-1][:,:10]
print()
for nm in ("sv_nonCDS","sv_CDS"):
    v=DD[nm].to_numpy(float)
    print(f"  variance of the {'non-coding' if nm=='sv_nonCDS' else 'coding':10s} burden explained by the "
          f"top 10 kinship PCs: {100*(1-np.var(v-pcs@np.linalg.lstsq(pcs,v,rcond=None)[0])/np.var(v)):.1f}%")
'''
md_lare = """## 6 · Every term of the model, in one figure

The one change under test: local adaptation was a **single** coefficient (`obio1c:bio1c`), forcing it to
scale linearly with garden temperature. It now also gets a **random garden slope**, `(0 + obio1c | garden)`,
so every garden has its own strength of local adaptation. Nothing else about the model changes.

That is a large improvement in fit — **401 log-likelihood points on one parameter** — and it is the right
specification: the per-garden slopes run from −0.15 to +0.19, so one linear term was never going to capture
them.

Below is that model, every term, with 95 % confidence intervals. Filled markers are p < 0.05. Burdens and
their interactions are on the per-carried-variant scale; the local-adaptation terms have no per-variant
scale and are shown on the model's own scale in the table."""

code_lare = r'''
LRS=M2["suf"]
CO2=pd.read_csv(f"{PA}/coef_M2p_reml{LRS}.csv").set_index("term")
VC2=pd.read_csv(f"{PA}/varcomp_M2p_reml{LRS}.csv")
LL2=pd.read_csv(f"{PA}/loglik_M2p_reml{LRS}.csv").iloc[0]
ll2=lambda n: pd.read_csv(f"{PA}/loglik_{n}{LRS}.csv").logLik[0]
LRT2={t: stats.chi2.sf(2*(ll2("M2p_ml")-ll2(f"M2p_ml_drop_{t}")),1) for t in ["sv_CDS","sv_nonCDS"]}
OB2=next(t for t in CO2.index if set(t.split(":"))=={"obio1c","bio1c"})
PVX=M2['pv']; CLX={"sv_CDS":CC["CDS"],"sv_nonCDS":CC["nonCDS"]}
LBL={**{"sv_CDS":"coding","sv_nonCDS":"everything else"},"obio1c":"origin climate","bio1c:obio1c":"origin x garden climate"}
BT=["sv_CDS","sv_nonCDS"]; IT=["sv_CDS","sv_nonCDS"]
BLK=[[(t,t,CO2.loc[t,"p"],PVX[t],CLX[t],LBL[t]) for t in BT],
     [(f"{t}:bio1c",t,M2["PP"].get(t,LRT2[t]),PVX[t],CLX[t],LBL[t]+" x temp.") for t in IT],
     [("obio1c","obio1c",CO2.loc["obio1c","p"],1.0,"#8C6D1F",LBL["obio1c"]),
      (OB2,OB2,CO2.loc[OB2,"p"],1.0,"#8C6D1F",LBL["bio1c:obio1c"])]]
XL=["% fitness per carried variant\nat an average-temperature garden",
    "change in % fitness per carried variant\nper degC of garden temperature",
    "log-fitness per degC"]
NR=max(len(b) for b in BLK)
fig,axs=plt.subplots(1,3,figsize=(14.2,0.42*NR+1.9),
                     gridspec_kw=dict(width_ratios=[1.1,1,0.9],wspace=1.45))
for a,rows,xl,pl in zip(axs,BLK,XL,"abc"):
    style(a); panel(a,pl,x=-0.42 if pl!="a" else -0.50); a.axvline(0,color="0.35",lw=1,ls="--")
    for i,(term,base,pv,k,c,lb) in enumerate(rows):
        e,se=CO2.loc[term,"estimate"]*k,CO2.loc[term,"se"]*k
        a.errorbar(e,i,xerr=1.96*se,fmt="o",color=c,mfc=c if pv<0.05 else "white",
                   mew=1.3,ms=7.5,capsize=2.5,zorder=3)
        if i<len(rows)-1: a.axhline(i+0.5,color="0.93",lw=0.8)
    a.set_yticks(range(len(rows))); a.set_yticklabels([r[5] for r in rows],fontsize=8.5)
    pad=(NR-len(rows))/2.0; a.set_ylim(len(rows)-0.5+pad,-0.5-pad)
    for i,(term,base,pv,k,c,lb) in enumerate(rows):
        tag=("perm p = " if term.endswith(":bio1c") else "p = ")+f"{pv:.3g}"
        a.annotate(tag,xy=(1.03,i),xycoords=("axes fraction","data"),ha="left",va="center",
                   fontsize=7.0,color="0.35",annotation_clip=False)
    a.set_xlabel(xl,fontsize=8)
save(fig,"cdsrest_fullmodel_allterms",nb=True); plt.show()
print("THE FULL MODEL, local adaptation fitted per garden -- all fixed effects\n")
out=[]
for t in CO2.index:
    base=t.split(":")[0]; k=PVX.get(base)
    out.append({"term":t,"estimate":f"{CO2.loc[t,'estimate']:+.6f}","se":f"{CO2.loc[t,'se']:.6f}",
                "95% CI":f"[{CO2.loc[t,'estimate']-1.96*CO2.loc[t,'se']:+.4f}, "
                         f"{CO2.loc[t,'estimate']+1.96*CO2.loc[t,'se']:+.4f}]",
                "Wald p":f"{CO2.loc[t,'p']:.4g}",
                "LRT p":(f"{LRT2[base]:.4g}" if t.endswith(":bio1c") and base in LRT2 else ""),
                "PERM p":(f"{M2['PP'][base]:.4g}" if t.endswith(":bio1c") and base in M2["PP"] else ""),
                "%/carried variant":(f"{CO2.loc[t,'estimate']*k:+.4f}" if k else "")})
print(pd.DataFrame(out).to_string(index=False))
print("\nINTERACTIONS -- are they significant?")
print(pd.DataFrame([{"interaction":f"{t}:bio1c","%/variant/degC":f"{CO2.loc[t+':bio1c','estimate']*PVX[t]:+.5f}",
                     "LRT p":f"{LRT2[t]:.4g}","PERMUTATION p":f"{M2['PP'].get(t,float('nan')):.4g}",
                     "p < 0.05":M2["PP"].get(t,LRT2[t])<0.05} for t in IT]).to_string(index=False))
print(f"\n  Interactions are judged on the PERMUTATION null ({NPERM2} replicates for cds2): their")
print( "  Wald/LRT p-values are anti-conservative, because these terms carry only 31 gardens of")
print( "  information and their garden random slopes sit at the variance boundary. Main effects are")
print( "  reported as fitted -- permutation and bootstrap agree with Wald there to three decimals.")
print("\nRANDOM EFFECTS"); print(VC2.to_string(index=False))
print(f"\nlogLik {LL2.logLik:.4f}   df {int(LL2.df)}   singular {LL2.singular}")
'''

md_read = """## 7 · Reading it

Numbers from the 2026-10-09 rebuild (minor-allele burdens, flank location).

**The UTR / intron gap is closed.** In the earlier four-context model, UTR and intron SVs (3,719 of the 18,418 events,
20%) entered no burden term. Given their own terms in the six-context model (`sv_burden_model.ipynb`) they are null
(UTR p = 0.77, intron p = 0.16); here they are part of "everything else".

**Coding against everything else** (two burdens, correlated r = 0.890 across founders):

| | per carried variant | p |
|---|---|---|
| coding | −0.87% [−1.79, +0.05] | 0.063 |
| everything else | +0.17% [+0.05, +0.29] | 0.006 |
| **contrast** | **−1.04%** | **0.033** |

With minor-allele counting the coding term on its own is borderline; the contrast between coding and non-coding SVs is
significant.

**Temperature.** Coding × garden temperature is −0.09% per variant per °C (permutation p = 0.105, not significant in
this two-burden form); everything else × temperature is +0.013% per °C (permutation p = 0.010). The temperature-dependent
coding cost is concentrated in TE-content coding SVs (`sv_burden_cargo.ipynb`), which this pooled coding term dilutes.

### How to read the positive term

The non-coding coefficient is **not** evidence that non-coding SVs are beneficial. On its own the non-coding burden is
slightly negative (−0.04% per variant, p < 0.001); it turns positive only once SNP kinship, the SNP coding burden or the
coding SV burden enter the model (§5, each flips its sign). It is what remains of the overall SV-load association after
those are held fixed, and a founder-level association of that kind can have explanations unrelated to the variants
themselves (more diverged founders carry more SVs and may differ in fitness for reasons kinship does not fully absorb).
The defensible statement is the **contrast**: coding SVs are ~1.0% per variant worse than non-coding ones.

### What the jackknife and the gardens add

Neither coefficient depends on particular ecotypes: leave-one-out and dropping 10–20% of founders at random keep the
sign of both in 100% of refits; the coding term reaches p < 0.05 in 43–49% of the random drops, the non-coding term in
80–93%. Garden by garden, the fitted coding slope is negative in 29 of 31 gardens and the non-coding slope positive in
all 31 (§4).

⚠ The burden effects quoted above are **at a garden of average temperature**."""

md_methods = """## As run

- **Fits.** `_sv_burden_pooled_models.R` with `BURDEN_ORIGIN=all ONESTAGE_DIR=onestage_all
  FINAL_OUT=final_models_pooled_all`, `EXTRA_FIXED="obio1c + obio1c:bio1c"`, `RE_DROP=fid`, and
  `POOL_SET=cds2` or `POOL_SET=all6` (`_submit_rebuild_arms.sh`). Suffixes `_x_obio1cobio1cbio1c_cds2_refid`
  and `..._all6_refid`.
- **`POOL_SET` groups.** Added 2026-09-29. `cds2` = {CDS} and {UTR, intron, TE, promoter, intergenic};
  `all6` = one term per context. `sv4` and `sv6` are unchanged, and keep their historical filenames —
  `POOL_SET` is appended to the suffix only for the new sets. That tagging exists because the first run of
  `cds2`/`all6` shared a filename with the `sv6` arm and overwrote it; all three were refitted afterwards.
- **Burdens.** Truvari-collapsed SV **events**, insertions and deletions pooled, carried/called within the
  group, z-scored across the 231 founders. Every passing event now enters exactly one burden in both arms.
- **Jackknife.** The response is averaged over the 31 gardens, reducing the mixed model to a
  231-observation GLS; §3 verifies it reproduces the fitted LMM before anything is concluded from it. Each
  refit *conditions* on the retained founders — the covariance is re-inverted on the retained submatrix of
  `V`, not row-deleted from `V⁻¹`.
- **Delete-d jackknife SE** = `sqrt( (n-d)/d × mean( (beta_subset − beta_mean)² ) )`, which rescales the
  subsample spread back to the full sample size so levels are comparable.
- Both fits are indexed in `results/sv_adaptive/model_specs.csv` and `model_registry.csv`."""

# ---- COUNT text (BURDEN_MODE=count): replaces the rate text cell by cell; every number is the count fits' (2026-10-10) ----
md_title_count = """# Coding SVs against every other SV, pooled

The companion to `sv_burden_model_count.ipynb`. That notebook fits **every genomic context as its own burden**;
this one collapses the model to **two** — coding, and everything else pooled — so the contrast is estimated
directly instead of being read off six collinear coefficients.

**Why pool at all.** The context burdens are strongly correlated across founders. With six separate terms,
each coefficient is "this context holding the other five fixed", which is a hard quantity to interpret when
the predictors move together. Two terms make the comparison explicit: coding versus the rest.

## The model

The main model with only the burden terms changed. Every covariate is retained: the matched SNP coding
burden, assembly route, founder origin climate **and its interaction with garden climate**, SNP kinship, a
garden intercept, random garden slopes, and local adaptation fitted **per garden**.

```r
y ~ snp_CDS + sv_CDS + sv_nonCDS + cactus
    + sv_CDS:bio1c + sv_nonCDS:bio1c
    + obio1c + obio1c:bio1c
    + (1 | garden) + (1 | kin) + (0 + obio1c | garden)
    + (0 + sv_CDS | garden) + (0 + sv_nonCDS | garden)
```

`sv_CDS` is the number of passing coding events whose minor allele a founder carries, and `sv_nonCDS` pools UTR +
intron + TE + promoter + intergenic into one such count, both z-scored, so **every passing SV event is in exactly one
burden**. Genomic context is assigned by first match (CDS > UTR > intron > reference TE > promoter ≤ 1 kb > intergenic),
the project-wide rule.

⚠ The two predictors still correlate **r = 0.908** — collapsing to two terms does not remove the
collinearity, it makes what is being contrasted explicit.

⚠ **`sv_nonCDS` pools five contexts that behave differently when fitted separately** (`sv_burden_model_count.ipynb`,
where the reference-TE burden is the only one of the five significant on its own). A significant pooled term is
therefore not evidence that non-coding SVs in general drive it. §5 works out where its sign actually comes from."""

md_cds2_count = """## 1 · Coding against everything else

Two burdens only — `sv_CDS` and `sv_nonCDS`, the latter pooling UTR + intron + TE + promoter + intergenic.
Every passing SV event is in exactly one of them, and the contrast the four-context model only implied is
now a single estimable difference.

The two are on very different per-variant scales, so both are reported: **per SD of the burden** (what the
model fits) and **per carried variant** (what is comparable between them). A founder carries a median of
79 coding and 1,187 non-coding events; one SD of the coding count is 20 variants and of the non-coding count 327,
~16× more."""

md_int_count = """## 2 · The garden-temperature interactions

The burden effects above are at a garden of average temperature. The model also fits an interaction with garden
temperature for each of its two burdens. These are judged on a **permutation null**: 1,000 refits with the garden
temperatures shuffled among gardens (`_submit_perm_count.sh`), because their Wald and likelihood-ratio p-values are
anti-conservative (the null SD of z is 1.23, not 1). Wald and LRT (ML refits with and without that single interaction,
1 df) are printed alongside. p-values are reported as they come, uncorrected.

Filled markers are permutation p < 0.05. **`sv_nonCDS × temperature` is the one that holds, permutation p = 0.010**
(LRT 0.0011). `sv_CDS × temperature` is 0.036 by Wald and 0.037 by LRT but 0.083 on the permutation null, so it is not
significant here.

Read the non-coding one cautiously. Pooling five contexts into one term concentrates them; the same variants fitted as
separate contexts are in `sv_burden_model_count.ipynb`. And it is an interaction on a main effect whose own
interpretation is unresolved (§5, §7)."""

md_ladder_count = """## 5 · Why the non-coding coefficient is positive

The non-coding burden does **not** start out positively associated with fitness. On its own, with nothing
controlled, more non-coding SVs go with **lower** fitness. The positive coefficient in the reported model is
produced by the covariates — and the question worth answering is *which one*.

So each row here adds **exactly one covariate** to the bare model at the top, not one on top of the row
above. Rows are therefore directly comparable to the first row and to each other: whatever moves the
estimate is that covariate's own doing, with nothing else in the way. The last row is all of them together
and **is** the reported model's main effect (the founder-mean GLS reproduces the fitted coefficients to < 10⁻¹², §3,
and the bottom row matches the fitted per-variant value, checked below).
One of the rows needs a word. **Climatic distance** is how far a founder's home climate sits from the
gardens it was planted in, averaged over the 31 — the founder-level form of local adaptation. It is not a
relabelling of origin climate: founders from *either* extreme of the range are far from more gardens than
founders from the middle, so it is a curvature in origin climate rather than a copy of it (both
correlations are printed below). The origin × garden-climate *interaction* cannot be shown here at all —
the design is balanced, so it averages to zero in the founder-mean reduction. The fitted model carries it
and the bottom row matches that fit, so it is accounted for but not separable in this figure.

Red is a positive estimate, navy negative; filled markers are p < 0.05. The vertical dashed line marks
the bare estimate, and an arrow is drawn on any row whose single covariate **flips the sign** — that is
the thing to look for.

What it shows: **three covariates each flip the non-coding sign on their own**, and all three are proxies
for coding damage — SNP kinship, the SNP coding burden, and the coding SV burden. The coding SV burden moves it
furthest (from −0.032% to +0.133% per variant), then the SNP coding burden (to +0.088%); kinship alone takes it only
to +0.025% (p = 0.16). Assembly route does not flip it; it pushes it further negative (−0.077%). Origin climate and
climatic distance barely move it. The coding burden in panel (b) never flips under any of them.

That pattern is the interpretation: on its own the non-coding burden is largely a proxy for overall
deleterious load — **66.5 %** of its variance sits in the top 10 kinship PCs — so conditioning on any decent measure of
that load leaves a residual that is no longer harmful. ⚠ With counts the coding burden is almost as structured
(**63.7 %**), so kinship structure on its own barely distinguishes the two burdens.

⚠ Read this as an explanation of the parametrisation, not as a menu to choose from. The bottom row is the
model; the rows above it exist to show where its value comes from."""

md_lare_count = """## 6 · Every term of the model, in one figure

The one change under test: local adaptation was a **single** coefficient (`obio1c:bio1c`), forcing it to
scale linearly with garden temperature. It now also gets a **random garden slope**, `(0 + obio1c | garden)`,
so every garden has its own strength of local adaptation. Nothing else about the model changes.

In this fit that random slope has variance 0.0097 (RANDOM EFFECTS below), alongside a fixed `obio1c:bio1c` of +0.0097
per °C (p = 0.030). The fit comparison against the single-coefficient specification is not reprinted here.

Below is that model, every term, with 95 % confidence intervals. Filled markers are p < 0.05 (permutation p for the
temperature interactions, Wald for the rest). Burdens and their interactions are on the per-carried-variant scale; the
local-adaptation terms have no per-variant scale and are shown on the model's own scale in the table."""

md_read_count = """## 7 · Reading it

Numbers from the 2026-10-10 overnight count refit (18,397 events: called in ≥ 90% of founders, ≥ 2 minor-allele
carriers; minor-allele counts, flank location). Main effects: Wald p. Interactions: permutation p (1,000
garden-temperature permutations), LRT alongside. All uncorrected.

**The UTR / intron gap is closed.** In the earlier four-context model, UTR and intron SVs (3,713 of the 18,397 events,
20.2%; 321 of a founder's median 1,272 carried, 25%) entered no burden term. They have their own terms in the
six-context model (`sv_burden_model_count.ipynb`); here they are part of "everything else".

**Coding against everything else** (two burdens, correlated r = 0.908 across founders):

| | per carried variant | p (Wald) |
|---|---|---|
| coding | −0.92% [−1.83, −0.01] | 0.048 |
| everything else | +0.17% [+0.07, +0.27] | 0.00085 |
| **contrast** | **−1.09%** | **0.025** |

With counts the coding term on its own is just under 0.05, which is still borderline (it reaches p < 0.05 in only 51–60%
of the random founder drops, §3); the contrast between coding and non-coding SVs is significant.

**Temperature.** Coding × garden temperature is −0.097% per variant per °C (permutation p = 0.083; LRT 0.037, Wald
0.036): not significant on the permutation null in this two-burden form. Everything else × temperature is +0.012% per °C
(permutation p = 0.010; LRT 0.0011). This pooled coding term does not separate coding SVs by TE content; that split is
in `sv_burden_cargo_count.ipynb`.

### How to read the positive term

The non-coding coefficient is **not** evidence that non-coding SVs are beneficial. On its own the non-coding burden is
slightly negative (−0.032% per variant, p = 0.0037); it turns positive only once SNP kinship, the SNP coding burden or the
coding SV burden enter the model (§5, each flips its sign). It is what remains of the overall SV-load association after
those are held fixed, and a founder-level association of that kind can have explanations unrelated to the variants
themselves (more diverged founders carry more SVs and may differ in fitness for reasons kinship does not fully absorb).
Its per-garden random slope also tracks the per-garden local-adaptation slope (r = +0.61, §4). The defensible statement
is the **contrast**: coding SVs are ~1.1% per variant worse than non-coding ones.

### What the jackknife and the gardens add

Neither coefficient depends on particular ecotypes: leave-one-out and dropping 10–20% of founders at random keep the
sign of both in 100% of refits; the coding term reaches p < 0.05 in 51–60% of the random drops, the non-coding term in
96–99%. Garden by garden, the fitted coding slope is negative in 30 of 31 gardens and the non-coding slope positive in
all 31 (§4).

⚠ The burden effects quoted above are **at a garden of average temperature**."""

md_methods_count = """## As run

- **Fits.** `_sv_burden_pooled_models.R` with `BURDEN_MODE=count CRTAG=_minor BURDEN_ORIGIN=all ONESTAGE_DIR=onestage_all
  FINAL_OUT=final_models_pooled_all`, `EXTRA_FIXED="obio1c + obio1c:bio1c"`, `RE_DROP=fid`, and
  `POOL_SET=cds2` (`_submit_count_notebooks.sh`) or `POOL_SET=all6` (`_submit_minor_refit.sh` with BURDEN_MODE=count),
  both submitted overnight 2026-10-10 by `_submit_overnight_minorfilter.sh`. Suffixes
  `_x_obio1cobio1cbio1c_re0obio1cgarden_cds2_refid_count_minor` and `..._all6_refid_count_intall_minor`.
- **`POOL_SET` groups.** Added 2026-09-29. `cds2` = {CDS} and {UTR, intron, TE, promoter, intergenic};
  `all6` = one term per context. `sv4` and `sv6` are unchanged, and keep their historical filenames —
  `POOL_SET` is appended to the suffix only for the new sets.
- **Burdens.** Truvari-collapsed SV **events**, insertions and deletions pooled: the number of events in the group whose
  minor allele a founder carries, z-scored across the 231 founders. Events: called in ≥ 90% of founders with ≥ 2
  minor-allele carriers (18,397). Every passing event enters exactly one burden in both arms.
- **Permutation null** for the two interactions: `_submit_perm_count.sh` (cds2 tasks), 1,000 replicates, each shuffling
  which temperature belongs to which garden and refitting.
- **Jackknife.** The response is averaged over the 31 gardens, reducing the mixed model to a
  231-observation GLS; §3 verifies it reproduces the fitted LMM before anything is concluded from it. Each
  refit *conditions* on the retained founders — the covariance is re-inverted on the retained submatrix of
  `V`, not row-deleted from `V⁻¹`.
- **Delete-d jackknife SE** = `sqrt( (n-d)/d × mean( (beta_subset − beta_mean)² ) )`, which rescales the
  subsample spread back to the full sample size so levels are comparable."""

COUNT_TEXT = {md_title: md_title_count, md_cds2: md_cds2_count, md_int: md_int_count, md_ladder: md_ladder_count,
              md_lare: md_lare_count, md_read: md_read_count, md_methods: md_methods_count}

if __name__ == "__main__":
    import _count_mode as CM
    nm, cells = CM.apply("sv_burden_cds_vs_rest.ipynb", [
        new_markdown_cell(md_title), new_code_cell(code_setup), new_code_cell(code_load),
        new_markdown_cell(md_cds2), new_code_cell(code_cds2),
        new_markdown_cell(md_int),  new_code_cell(code_int),
        new_markdown_cell(md_jack), new_code_cell(code_jack),
        new_markdown_cell(md_gard), new_code_cell(code_gard),
        new_markdown_cell(md_pergarden), new_code_cell(code_pergarden),
        new_markdown_cell(md_ladder), new_code_cell(code_ladder),
        new_markdown_cell(md_lare), new_code_cell(code_lare),
        new_markdown_cell(md_read), new_markdown_cell(md_methods),
    ], "sv_burden_cds_vs_rest.ipynb", text=COUNT_TEXT)     # count: own text, Reading and As-run included
    build(nm, cells)
