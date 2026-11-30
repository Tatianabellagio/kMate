#!/usr/bin/env python
"""Build+execute `sv_burden_frame.ipynb`: does the READING FRAME of coding SVs matter for fitness? The cargo burden model
with each coding class split into in-frame (length a multiple of 3) and frameshift SVs (POOL_SET=cargo12r), and the
allele-level counterparts in the GrENE-Net gardens. `basic` env, compute node."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _main_fig_common import build, new_markdown_cell, new_code_cell, code_setup_burden as code_setup
from _nb_definitions import definitions
import _sv_te_common as TC                           # shared: burden fits, allele table, shuffle, trajectories

md_title = """# Reading frame of coding SVs: in-frame vs frameshift

An SV whose length is a **multiple of 3** adds or removes whole codons: the protein keeps its reading frame downstream
(**in-frame**). Any other length shifts the frame (**frameshift**), and the rest of the protein is usually garbled, ending
in an early stop. Non-TE coding SVs are strongly enriched for in-frame lengths (half of them, against one third by
chance), and in the gardens their frameshift alleles decline more steeply with temperature than their in-frame ones
(§1 and §3 below). That raises the question whether the temperature-dependent cost of TE coding SVs is a
cost of **disrupting genes**, which TE insertions do whatever their length, rather than of TE sequence as such.

1. Which SVs are enriched for in-frame lengths.
2. **The burden model**: the cargo model of record with each coding class split by frame — TE / non-TE × in-frame /
   frameshift, the eight non-coding terms unchanged (`_sv_burden_class_build.py frame`, `POOL_SET=cargo12r`).
3. **The allele level**: frameshift vs in-frame alleles in the gardens (stratified shuffle), and the trajectories against
   matched SNPs with non-TE coding SVs split by frame.

Interactions on their likelihood-ratio test (no permutation null for this variant), p < 0.05, no correction."""

md_specific = """## What is specific to this notebook

Size, frame and in-frame enrichment are defined above (*Size and reading frame*).
- **Burden**: the four coding terms (TE / non-TE × in-frame / frameshift) add up to the cargo model's TE · CDS and
  non-TE · CDS burdens, founder by founder (checked in the build); the eight non-coding terms are the cargo model's.
- **Alleles** (section 3): `sv_allele_change.csv` (`_sv_allele_change_table.py`), as in `sv_allele_change_te.ipynb`.
- **Sources**: classes `sv_event_classes.csv` (`_sv_event_classes.py`); burden tables `_sv_burden_class_build.py`
  (from `sv_event_carriers.npz`, `_sv_event_carriers.py`); fits `_sv_burden_pooled_models.R`; shared notebook code
  `_sv_te_common.py`."""

code_helpers = TC.code_fit + TC.code_alleles + r"""
F10=fit("cargo12t"); FR=fit("cargo12r_loc6")      # burden model 2 and its frame split, six locations
C4=[("sv_TEcdsF","TE · CDS, frameshift","#7A2E00"),("sv_TEcdsI","TE · CDS, in-frame","#E39A5C"),
    ("sv_nTEcdsF","non-TE · CDS, frameshift","#2F2551"),("sv_nTEcdsI","non-TE · CDS, in-frame","#9084AE")]
print(f"frame model (cargo12r, six locations): ML logLik {FR['ml'].logLik:.2f}, df {int(FR['ml'].df)}, singular {bool(FR['ml'].singular)}")
for t,lab,_ in C4: print(f"  {lab:28s} events per SD {FR['SC'].loc[t[3:],'sd_rate']*FR['SC'].loc[t[3:],'med_called']:6.1f}")
"""

md_enrich = """## 1 · Which SVs are enriched for in-frame lengths

The alleles of the garden analyses (passing events, minor allele carried by ≥ 2 founders; `sv_allele_change.csv`).
**In-frame enrichment** = share of lengths that are a multiple of 3, divided by the 1/3 expected by chance (1 = chance).
**a** by location × content, non-TE coding SVs also by what they carry (`cls`); 95% Wilson CI, filled = different
from chance (binomial p < 0.05). **b** by how many founders carry the minor allele: purifying selection, acting over
time, predicts an excess that grows with frequency; a mutational bias (e.g. repeats with codon-length units) predicts
the same excess at every frequency. A flat pattern does not exclude strong past selection, which would remove
frameshifts before they reach two carriers."""

code_enrich = r"""
from statsmodels.stats.proportion import proportion_confint
import statsmodels.formula.api as smf
def share(m):
    x=int(D.loc[m,"inframe"].sum()); n=int(m.sum()); lo,hi=proportion_confint(x,n,method="wilson"); return x/n,lo,hi,n,stats.binomtest(x,n,1/3).pvalue
nc=D["loc"]!="cds"
GROUPS=[("TE · CDS",(D["loc"]=="cds")&D.TE),("non-TE · CDS",(D["loc"]=="cds")&~D.TE),
        ("   nothing identified",(D["loc"]=="cds")&~D.TE&(D.cls=="nothing identified")),("   simple repeat",(D["loc"]=="cds")&~D.TE&(D.cls=="simple repeat")),
        ("   carries a gene",(D["loc"]=="cds")&~D.TE&D.cls.str.contains("gene",na=False)),
        ("TE · UTR",(D["loc"]=="utr")&D.TE),("non-TE · UTR",(D["loc"]=="utr")&~D.TE),("TE · intron",(D["loc"]=="intron")&D.TE),("non-TE · intron",(D["loc"]=="intron")&~D.TE),
        ("TE · promoter + intergenic",D["loc"].isin(["promoter","intergenic"])&D.TE),("non-TE · promoter + intergenic",D["loc"].isin(["promoter","intergenic"])&~D.TE)]
R_=pd.DataFrame([dict(group=g,**dict(zip(["in_frame","lo","hi","n","binom_p_vs_1/3"],share(m)))) for g,m in GROUPS]); R_["enrichment"]=3*R_.in_frame
fig,axs=plt.subplots(1,2,figsize=(13,4.4),gridspec_kw=dict(width_ratios=[1.25,1],wspace=0.5))
a=axs[0]; style(a,axis="x"); a.axvline(1,color="0.4",ls="--",lw=1)
for i,r_ in R_.iterrows():
    col="#7A2E00" if r_.group.startswith("TE") else ("0.3" if not r_.group.startswith("  ") else "0.55")
    a.errorbar(3*r_.in_frame,i,xerr=[[3*(r_.in_frame-r_.lo)],[3*(r_.hi-r_.in_frame)]],fmt="o",ms=6,capsize=2.5,color=col,mfc=col if r_["binom_p_vs_1/3"]<0.05 else "white")
    a.annotate(f"n = {int(r_.n):,}",xy=(1.02,i),xycoords=("axes fraction","data"),fontsize=7,color="0.4",va="center")
a.set_yticks(range(len(R_))); a.set_yticklabels(R_.group,fontsize=8); a.invert_yaxis()
a.set_xlabel("in-frame enrichment: share of lengths that are a multiple of 3,\ndivided by the 1/3 expected by chance (95% CI)",fontsize=8.5)
a.annotate("← fewer whole-codon lengths than chance",xy=(0.0,1.01),xycoords="axes fraction",fontsize=7,color="0.45"); a.annotate("more whole-codon lengths than chance →",xy=(1.0,1.01),xycoords="axes fraction",ha="right",fontsize=7,color="0.45")
a.annotate("a",xy=(-0.55,1.02),xycoords="axes fraction",fontsize=11)
MB=[2,3,5,10,30,1000]; ML=["2","3-4","5-9","10-29","30+"]; D["mbin"]=pd.cut(D.mn,MB,right=False,labels=ML)
a=axs[1]; style(a,axis="y"); a.axhline(1,color="0.4",ls="--",lw=1); BR=[]
for nm,m,col,mk in (("non-TE · CDS",(D["loc"]=="cds")&~D.TE,"0.25","o"),("TE · CDS",(D["loc"]=="cds")&D.TE,"#7A2E00","s"),("SVs outside CDS",nc,"0.65","D")):
    for j,b in enumerate(ML):
        mm=m&(D.mbin==b)
        if mm.sum()<10: continue
        v,lo,hi,n,_=share(mm); BR.append(dict(group=nm,minor_carriers=b,enrichment=3*v,lo=3*lo,hi=3*hi,n=n))
        a.errorbar(j+{"non-TE · CDS":-0.15,"TE · CDS":0,"SVs outside CDS":0.15}[nm],3*v,yerr=[[3*(v-lo)],[3*(hi-v)]],fmt=mk,ms=5,capsize=2,color=col,label=nm if j==0 else None)
a.set_xticks(range(len(ML))); a.set_xticklabels(ML); a.set_xlabel("founders carrying the minor allele (rare → common)")
a.set_ylabel("in-frame enrichment\n(observed / expected by chance; 1 = chance)"); a.legend(fontsize=7.5)
a.annotate("b",xy=(-0.18,1.02),xycoords="axes fraction",fontsize=11)
save(fig,"frame_enrichment",nb=True); plt.show()
lg=smf.logit("inframe ~ coding * np.log(mn)",data=D.assign(inframe=D.inframe.astype(int),coding=((D["loc"]=="cds")&~D.TE).astype(int))[~((D["loc"]=="cds")&D.TE)]).fit(disp=0)
print("IN-FRAME ENRICHMENT by class"); print(R_.round(4).to_string(index=False))
print("\nBY MINOR-ALLELE CARRIER COUNT"); print(pd.DataFrame(BR).round(3).to_string(index=False))
print(f"\nlogistic in-frame ~ coding x log(carriers), non-TE coding vs SVs outside CDS: coding {lg.params['coding']:+.3f} (p {lg.pvalues['coding']:.2g}); "
      f"coding x log(carriers) {lg.params['coding:np.log(mn)']:+.3f} (p {lg.pvalues['coding:np.log(mn)']:.2g})  [selection predicts a positive interaction]")
"""

md_burden = """## 2 · The burden model: content × reading frame in coding sequence

Burden model 2 with its two coding terms split by frame. **a** effect of each coding class at an average-temperature
garden (% fitness per carried event, 95% CI; filled = Wald p < 0.05), **b** its change per °C of garden temperature
(filled = LRT p < 0.05). **c–d** contrasts between the four terms (SEs from the fitted covariance): frame within each
content class, and content within each frame class. Then the ten non-coding terms (unchanged from burden model 2),
and the model comparison: the frame split nests burden model 2 (model 2 is the frame model with in-frame and
frameshift forced equal), so their likelihoods compare by a likelihood-ratio test."""

code_burden = r"""
CQ=[("sv_nTEcdsF","sv_nTEcdsI","frame, within non-TE (frameshift − in-frame)"),("sv_TEcdsF","sv_TEcdsI","frame, within TE (frameshift − in-frame)"),
    ("sv_TEcdsF","sv_nTEcdsF","content, among frameshifts (TE − non-TE)"),("sv_TEcdsI","sv_nTEcdsI","content, among in-frame (TE − non-TE)")]
fig,axs=plt.subplots(2,2,figsize=(13.5,5.6),gridspec_kw=dict(wspace=0.95,hspace=0.6)); yy=np.arange(4)[::-1]
for j,(suf,xl) in enumerate((("","% fitness per carried event"),(":bio1c","change per °C of garden temperature (% per event)"))):
    a=axs[0,j]; style(a); a.axvline(0,color="0.5",lw=1,ls=(0,(4,2)))
    for k,(t,lab,col) in enumerate(C4):
        e,se=pct(FR,t,suf); p=FR["C"].loc[t,"p"] if not suf else FR["LRT"][t]
        a.errorbar(e,yy[k],xerr=1.96*se,fmt="o",ms=6.5,lw=1.5,capsize=2.5,color=col,mfc=col if p<0.05 else "white")
        a.annotate(("p = " if not suf else "LRT p = ")+f"{p:.2g}",xy=(1.02,yy[k]),xycoords=("axes fraction","data"),fontsize=7,color="0.35",va="center")
    a.set_yticks(yy); a.set_yticklabels([l for _,l,_ in C4],fontsize=8); a.set_xlabel(xl,fontsize=8)
    a=axs[1,j]; style(a); a.axvline(0,color="0.5",lw=1,ls=(0,(4,2)))
    for k,(x_,y_,q) in enumerate(CQ):
        d,se,p=diff(FR,x_,y_,suf); a.errorbar(d,yy[k],xerr=1.96*se,fmt="s",ms=6,lw=1.5,capsize=2.5,color="0.25",mfc="0.25" if p<0.05 else "white")
        a.annotate(f"p = {p:.2g}",xy=(1.02,yy[k]),xycoords=("axes fraction","data"),fontsize=7,color="0.35",va="center")
    a.set_yticks(yy); a.set_yticklabels([q for *_,q in CQ],fontsize=8); a.set_xlabel("difference, "+xl,fontsize=8)
for a,l_ in zip(axs.ravel(),"abcd"): a.annotate(l_,xy=(-0.75,1.03),xycoords="axes fraction",fontsize=11)
save(fig,"frame_burden_coding",nb=True); plt.show()
print("CODING TERMS (frame model)"); print(pd.DataFrame([row(FR,t,lab) for t,lab,_ in C4]).drop(columns="model").round(4).to_string(index=False))
rows=[]
for x_,y_,q in CQ:
    for suf,w in (("","main"),(":bio1c","x temperature")):
        d,se,p=diff(FR,x_,y_,suf); rows.append(dict(contrast=q,quantity=w,difference=d,se=se,p=p))
print("\nCONTRASTS (% per carried event, or per °C)"); print(pd.DataFrame(rows).round(4).to_string(index=False))
print("\nNON-CODING TERMS: frame model vs burden model 2 (should barely move)")
NCT=[f"sv_{c}{l}" for c in ("TE","nTE") for l in ("utr","intron","rte","promoter","intergenic")]
print(pd.DataFrame([dict(term=t[3:],frame_model=pct(FR,t)[0],cargo_model=pct(F10,t)[0],frame_model_xtemp=pct(FR,t,":bio1c")[0],cargo_model_xtemp=pct(F10,t,":bio1c")[0]) for t in NCT]).round(4).to_string(index=False))
x2=2*(FR["ml"].logLik-F10["ml"].logLik); ddf=int(FR["ml"].df-F10["ml"].df)
print(f"\nMODEL COMPARISON: frame model vs burden model 2: chi2 = {x2:.2f}, df = {ddf}, p = {stats.chi2.sf(x2,ddf):.3g}; dAIC {aic(FR)-aic(F10):+.1f}")
"""

md_frame3 = """## 2b · Frame only where it is defined (cargo14r, 2026-10-10)

Length mod 3 is a reading-frame change only when the SV's variable segment lies inside **one coding exon**. An audit of §2
found that 63% of the non-TE "frameshift" coding deletions run past their exon (into introns, UTRs or other exons, or
remove whole genes), and that in 34% of multi-record coding events the records (merged by Truvari at ≥ 95% size
similarity) disagree on length mod 3. So the frame state is redefined (`_sv_event_classes.py` `frame`): **I** (in-frame)
/ **F** (frameshift) only where both flanking bases of the representative record lie inside the same TAIR10 CDS feature
(non-TE-derived gene models) **and** every record of the event has the same length mod 3 status; **U** (frame
undefined) otherwise. The model is §2's with each coding class split three ways, TE / non-TE × I / F / U
(`_sv_burden_class_build.py frame3`, `POOL_SET=cargo14r`); the ten non-coding terms of burden model 2 are unchanged. Panels as §2.
Read with the standing caveat: the frameshifts still segregating in 231 founders are those selection tolerated, so a
weak frameshift burden is expected even when the labels are right."""

code_frame3 = r"""
F14=fit("cargo14r_loc6")
EC=pd.read_csv(f"{G}/sv_event_classes.csv"); EC=EC[EC.passes.astype(bool)&(EC["loc"]=="cds")]
print("passing coding events by TE content x frame state:"); print(pd.crosstab(np.where(EC.te,"TE","non-TE"),EC.frame).to_string())
C6=[("sv_TEcdsF","TE · CDS, frameshift","#7A2E00"),("sv_TEcdsI","TE · CDS, in-frame","#E39A5C"),("sv_TEcdsU","TE · CDS, frame undefined","#C9B39A"),
    ("sv_nTEcdsF","non-TE · CDS, frameshift","#2F2551"),("sv_nTEcdsI","non-TE · CDS, in-frame","#9084AE"),("sv_nTEcdsU","non-TE · CDS, frame undefined","#C6C0D8")]
CQ6=[("sv_nTEcdsF","sv_nTEcdsI","frame, within non-TE (frameshift − in-frame)"),("sv_TEcdsF","sv_TEcdsI","frame, within TE (frameshift − in-frame)"),
     ("sv_TEcdsF","sv_nTEcdsF","content, among frameshifts (TE − non-TE)"),("sv_TEcdsI","sv_nTEcdsI","content, among in-frame (TE − non-TE)")]
fig,axs=plt.subplots(2,2,figsize=(13.5,7.0),gridspec_kw=dict(wspace=0.95,hspace=0.6,height_ratios=[1.5,1.0])); yy=np.arange(6)[::-1]
for j,(suf,xl) in enumerate((("","% fitness per carried event"),(":bio1c","change per °C of garden temperature (% per event)"))):
    a=axs[0,j]; style(a); a.axvline(0,color="0.5",lw=1,ls=(0,(4,2)))
    for k,(t,lab,col) in enumerate(C6):
        e,se=pct(F14,t,suf); p=F14["C"].loc[t,"p"] if not suf else F14["LRT"][t]
        a.errorbar(e,yy[k],xerr=1.96*se,fmt="o",ms=6.5,lw=1.5,capsize=2.5,color=col,mfc=col if p<0.05 else "white")
        a.annotate(("p = " if not suf else "LRT p = ")+f"{p:.2g}",xy=(1.02,yy[k]),xycoords=("axes fraction","data"),fontsize=7,color="0.35",va="center")
    a.set_yticks(yy); a.set_yticklabels([l for _,l,_ in C6],fontsize=8); a.set_xlabel(xl,fontsize=8)
    a=axs[1,j]; style(a); a.axvline(0,color="0.5",lw=1,ls=(0,(4,2))); y2=np.arange(len(CQ6))[::-1]
    for k,(x_,y_,q) in enumerate(CQ6):
        d,se,p=diff(F14,x_,y_,suf); a.errorbar(d,y2[k],xerr=1.96*se,fmt="s",ms=6,lw=1.5,capsize=2.5,color="0.25",mfc="0.25" if p<0.05 else "white")
        a.annotate(f"p = {p:.2g}",xy=(1.02,y2[k]),xycoords=("axes fraction","data"),fontsize=7,color="0.35",va="center")
    a.set_yticks(y2); a.set_yticklabels([q for *_,q in CQ6],fontsize=8); a.set_xlabel("difference, "+xl,fontsize=8)
for a,l_ in zip(axs.ravel(),"abcd"): a.annotate(l_,xy=(-0.75,1.03),xycoords="axes fraction",fontsize=11)
save(fig,"frame3_burden_coding",nb=True); plt.show()
print("CODING TERMS (frame defined only inside one exon, cargo14r)"); print(pd.DataFrame([row(F14,t,lab) for t,lab,_ in C6]).drop(columns="model").round(4).to_string(index=False))
rows=[]
for x_,y_,q in CQ6:
    for suf,w in (("","main"),(":bio1c","x temperature")):
        d,se,p=diff(F14,x_,y_,suf); rows.append(dict(contrast=q,quantity=w,difference=d,se=se,p=p))
print("\nCONTRASTS (% per carried event, or per °C)"); print(pd.DataFrame(rows).round(4).to_string(index=False))
x2=2*(F14["ml"].logLik-F10["ml"].logLik); ddf=int(F14["ml"].df-F10["ml"].df)
print(f"\nMODEL COMPARISON: cargo14r vs burden model 2 (nested): chi2 = {x2:.2f}, df = {ddf}, p = {stats.chi2.sf(x2,ddf):.3g}; dAIC {aic(F14)-aic(F10):+.1f}")
print(f"cargo14r vs cargo12r (§2; not nested): dAIC {aic(F14)-aic(FR):+.1f}")
"""

md_allele = """## 3 · The allele level: frameshift vs in-frame alleles in the gardens

From `sv_allele_change_te.ipynb` (same alleles, minor allele carried by ≥ 2 founders; frequency change Δp from the seed
mix; kMate plot pools). **a** frameshift minus in-frame alleles: the excess over the stratified-shuffle null (size ×
starting frequency × carrier climate; 5,000 shuffles), for Δp and for Δp's slope on garden temperature, in non-TE coding
SVs, TE coding SVs and non-TE SVs outside coding sequence. **b** trajectories against matched SNPs (starting frequency ×
carrier climate × carrier ancestry, as in §5 of that notebook), gardens pooled into six temperature groups, with non-TE
coding SVs split by frame: does the frameshift half behave like TE coding SVs?"""

code_allele = TC.code_shuffle + r"""
nc=D["loc"]!="cds"; rows=[]
fig,a=plt.subplots(figsize=(8,3.6)); style(a,axis="x"); a.axvline(0,color="0.5",lw=1,ls=(0,(4,2)))
for k_,(nm,m) in enumerate((("non-TE · CDS",(D["loc"]=="cds")&~D.TE),("TE · CDS",(D["loc"]=="cds")&D.TE),("non-TE outside CDS",nc&~D.TE))):
    d=D[m].reset_index(drop=True); obs,nl=shuffle_null((~d.inframe).to_numpy(),strata(d,nsize=5),d[["dp","dp_slope"]].to_numpy(),B=5000)
    for j,(st_,sc_) in enumerate((("dp",1e3),("dp_slope",1e4))):
        mu=nl[:,j].mean(); ex=obs[j]-mu; lo,hi=np.percentile(nl[:,j]-mu,[2.5,97.5]); p=max((np.abs(nl[:,j]-mu)>=abs(ex)).mean(),1/len(nl))
        y=k_*2+j; col="#7A2E00" if nm=="TE · CDS" else "0.3"
        a.errorbar(sc_*ex,y,xerr=[[sc_*(-lo)],[sc_*hi]],fmt="o",ms=6,capsize=2.5,color=col,mfc=col if p<0.05 else "white")
        a.annotate(f"p = {p:.2g}",xy=(1.02,y),xycoords=("axes fraction","data"),fontsize=7,color="0.4",va="center")
        rows.append(dict(group=nm,statistic=st_,n_frameshift=int((~d.inframe).sum()),n_inframe=int(d.inframe.sum()),excess=ex,lo=ex+lo,hi=ex+hi,p=p))
a.set_yticks(range(6)); a.set_yticklabels([f"{g}: {s_}" for g in ("non-TE · CDS","TE · CDS","non-TE outside CDS") for s_ in ("Δp (× 10⁻³)","Δp slope (× 10⁻⁴ / °C)")],fontsize=7.5)
a.invert_yaxis(); a.set_xlabel("frameshift minus in-frame alleles, excess over the stratified-shuffle null",fontsize=8.5)
a.annotate("a",xy=(-0.55,1.02),xycoords="axes fraction",fontsize=11)
save(fig,"frame_allele_shuffle",nb=True); plt.show()
print(pd.DataFrame(rows).round(5).to_string(index=False))
"""

code_traj = TC.code_traj + r"""
TCL={"TE · CDS":(D["loc"]=="cds")&D.TE,"non-TE · CDS, frameshift":(D["loc"]=="cds")&~D.TE&~D.inframe,
     "non-TE · CDS, in-frame":(D["loc"]=="cds")&~D.TE&D.inframe,"non-TE · intergenic":(D["loc"]=="intergenic")&~D.TE}
TCOL={"TE · CDS":("#7A2E00","-",2.2),"non-TE · CDS, frameshift":("#2F2551","-",1.8),"non-TE · CDS, in-frame":("#9084AE","-",1.8),"non-TE · intergenic":("0.65","--",1.4)}
fig,axes=plt.subplots(1,6,figsize=(17,3.5),sharey=True,gridspec_kw=dict(wspace=0.08)); EXR=[]
for nm,m in TCL.items():
    T,_,_=excess_traj(m.to_numpy()); lo,hi=np.nanpercentile(T[1:],[2.5,97.5],axis=0); col,ls,lw=TCOL[nm]
    for q in range(6):
        a=axes[q]; t=np.arange(len(GENS)+1); a.plot(t,T[0,q],ls=ls,marker="o",color=col,lw=lw,ms=3.5,mec="white",mew=0.5,label=f"{nm} (n = {int(m.sum())})")
        a.fill_between(t,lo[q],hi[q],color=col,alpha=0.1,lw=0)
        EXR.append(dict(cls=nm,gardens=GL6[q],gen3_excess=T[0,q,-1],lo=lo[q,-1],hi=hi[q,-1]))
for q,a in enumerate(axes):
    style(a,axis="y"); a.axhline(0,ls="--",lw=0.7,color="#999"); a.set_xticks(range(4)); a.set_xlabel("generation")
    a.annotate(GL6[q],xy=(0.04,0.05),xycoords="axes fraction",fontsize=7.5,color=plt.cm.coolwarm(q/5))
axes[0].set_ylabel("relative frequency change minus\nmatched SNPs (p₀ × climate × ancestry)",fontsize=8.5)
axes[0].annotate("b",xy=(-0.45,1.03),xycoords="axes fraction",fontsize=11)
h_,l_=axes[0].get_legend_handles_labels(); fig.legend(h_,l_,loc="lower center",bbox_to_anchor=(0.5,-0.12),ncol=4,fontsize=8,frameon=False)
save(fig,"frame_traj_vs_snps",nb=True); plt.show()
print("EXCESS OVER MATCHED SNPs at generation 3 (95% bootstrap over the class's alleles)"); print(pd.DataFrame(EXR).round(3).to_string(index=False))
"""

# ---- COUNT text (BURDEN_MODE=count, 2026-10-10): every number from the executed count notebook's printed outputs.
# The count notebook keeps only §2; §1 and §3 do not involve the burden and stay in the rate notebook. ----
md_title_count = """# Reading frame of coding SVs: in-frame vs frameshift (burden model 2, count burdens)

An SV whose length is a **multiple of 3** adds or removes whole codons: the protein keeps its reading frame downstream
(**in-frame**). Any other length shifts the frame (**frameshift**), and the rest of the protein is usually garbled, ending
in an early stop. Non-TE coding SVs are enriched for in-frame lengths, and in the gardens their frameshift alleles
decline more steeply with temperature than their in-frame ones (§1 and §3 of `archive/burden_five_location_retired_2026-10-14/notebooks/burden_rate/sv_burden_frame.ipynb`, now
archived; those sections do not involve the burden). That raises the question whether the temperature-dependent cost of
TE coding SVs is a cost of **disrupting genes**, which TE insertions do whatever their length, rather than of TE
sequence as such.

Here: **burden model 2** (TE / non-TE content × the six locations of burden model 1) with each coding class split by
frame, the ten non-coding terms unchanged, count burdens. **§2b is the result** (`POOL_SET=cargo14r`, fitted with LOC6):
frame is called only where it means a reading-frame change, the SV's segment inside one coding exon and the event's
records agreeing, and is "undefined" otherwise. §2 (`cargo12r`, length mod 3 applied to every coding SV) is kept for the
record only: its labels are wrong for most of the non-TE "frameshift" deletions (§2b gives the audit).

Interactions on their likelihood-ratio test (no permutation null for these variants; they are anti-conservative, see
burden model 2's null in `sv_burden_cargo_count.ipynb`), main effects on Wald p, p < 0.05, no correction. The Reading
at the end summarises the count fit."""

md_specific_count = """## What is specific to this notebook

Size, frame and in-frame enrichment are defined above (*Size and reading frame*).
- **Burden**: per class, the number of passing events whose minor allele the founder carries, z-scored. The four
  coding counts (TE / non-TE × in-frame / frameshift) add up to burden model 2's TE · CDS and non-TE · CDS counts,
  founder by founder (checked in the build); the ten non-coding terms are model 2's (six locations).
- **Sources**: classes `sv_event_classes.csv` (`_sv_event_classes.py`); burden tables `_sv_burden_class_build.py`
  (from `sv_event_carriers.npz`, `_sv_event_carriers.py`); fits `_sv_burden_pooled_models.R` (BURDEN_MODE=count);
  shared notebook code `_sv_te_common.py`."""

md_reading_count = """## Reading (count burdens)

**§2b is the reading; §2 is superseded.** §2 applied length mod 3 to every coding SV, but 63% of the non-TE
"frameshift" coding deletions run past their exon and 34% of multi-record coding events disagree on length mod 3 across
their records, so its frame labels do not mean a reading-frame change. Its results (a non-TE frameshift × temperature
contrast, p 0.048; the frame split improving on burden model 2, p 0.023) do not survive the corrected labels.

- **Coding terms (§2b).** TE content with frame defined (segment inside one exon): frameshift −4.45% per carried event
  (p 0.0073), −0.51%/°C (LRT p 0.0037); in-frame −3.50% (p 0.19), −0.63%/°C (LRT p 0.030). TE content with frame
  undefined: −0.33% (p 0.84), −0.28%/°C (LRT p 0.17). Every non-TE coding term is null (main p ≥ 0.14, × temperature
  LRT p ≥ 0.49). Classes are small: TE 179 / 66 / 89 and non-TE 256 / 352 / 367 events (frameshift / in-frame /
  undefined).
- **Frame within content: no difference.** Non-TE frameshift − in-frame +1.05% (p 0.44), −0.004%/°C (p 0.98); TE −0.95%
  (p 0.77), +0.12%/°C (p 0.73).
- **Content within frame: TE costs more at fixed frame.** Among frameshifts, TE − non-TE −4.03% (p 0.042) and −0.50%/°C
  (p 0.015); among in-frame SVs −2.03% (p 0.46) and −0.62%/°C (p 0.036).
- **Model comparison.** Splitting the coding terms by frame does not improve on burden model 2: χ² = 14.43, 12 df,
  p = 0.27, ΔAIC +9.6.

So reading frame does not explain the TE coding cost: frame makes no detectable difference within either content
class, and TE content still costs more than non-TE content when frame is held fixed. Within TE content the cost sits in
the events whose segment lies inside a single exon (frameshift and in-frame alike), not in the frame-undefined ones;
that last contrast was not tested directly and rests on 89 events, so it is a pattern, not a result. All interaction
p-values here are LRTs on a singular fit with no permutation null, so they are anti-conservative."""

if __name__ == "__main__":
    import _count_mode as CM
    nm, cells = CM.apply("sv_burden_frame.ipynb", [
        new_markdown_cell(md_title), new_markdown_cell(definitions("frame", "unit", "pa", "region", "content", "sizeframe", "filter", "burden")),
        new_markdown_cell(md_specific), new_code_cell(code_setup), new_code_cell(code_helpers),
        new_markdown_cell(md_enrich), new_code_cell(code_enrich),
        new_markdown_cell(md_burden), new_code_cell(code_burden),
        new_markdown_cell(md_frame3), new_code_cell(code_frame3),
        new_markdown_cell(md_allele), new_code_cell(code_allele), new_code_cell(code_traj),
    ] + ([new_markdown_cell(md_reading_count)] if CM.MODE == "count" else []), "sv_burden_frame.ipynb",
       drop=(md_enrich, code_enrich, md_allele, code_allele, code_traj),
       text={md_title: md_title_count, md_specific: md_specific_count},
       dropped="\n\nOnly the burden model (§2, and §2b with frame defined where it means a frame change) is here: §1 (in-frame enrichment) and §3 (allele frequencies in the gardens) do not "
               "involve the burden and are identical to the rate notebook.")
    build(nm, cells)
