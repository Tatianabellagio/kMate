#!/usr/bin/env python
"""Build+execute `sv_burden_size_vs_te.ipynb`: every burden-model test of SV SIZE against TE CONTENT in coding sequence,
in one place, with the allele-level counterpart (`sv_allele_change_te.ipynb`) beside the size split. Reads the fits
only (`_sv_burden_pooled_models.R`); the model of record stays the cargo model
(cargo10, `sv_burden_cargo.ipynb`). `basic` env, compute node."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _main_fig_common import build, new_markdown_cell, new_code_cell, code_setup_burden as code_setup
from _nb_definitions import definitions
import _sv_te_common as TC                           # shared burden-fit readers

md_title = """# SV size or TE content? Every burden-model test in one place

TE-content coding SVs carry a fitness cost in the cargo burden model (`sv_burden_cargo.ipynb`, the model of record:
TE / non-TE content × five locations, minor alleles). TE SVs are also long (median 3.8 kb against 117 bp for non-TE
coding SVs; length predicts TE status with AUC 0.89), so the obvious objection is that the cost is a **size** effect
that the content split picks up. This notebook collects every burden-model test of that, all on the same events,
founders, minor alleles and model settings as the model of record — only the way coding SVs are described changes:

1. **Content × size split** — TE / non-TE × < 500 / ≥ 500 bp in coding sequence (cargo12s); the allele-level test
   at the same split is `sv_allele_change_te.ipynb` §6.
2. **Size split instead of content** — the whole model by size (size10), and only the coding split swapped
   (cdssz10), with nested likelihood-ratio tests against the model holding both splits.
3. **Size as a covariate** — the founder's mean coding SV length added (cargo11z, cargo12z).
4. **Continuous** — every coding SV's effect a linear function of its TE fraction, its length and their product
   (cargo12c / cargo11c).
5. **Sequencing panel** — burden model 2 on the 80 Cactus (assembly) founders and the 151 PanGenie (short-read
   genotyped) founders apart.
6. **Size-conditioned TE-label shuffle** — the null of the TE terms when content carries no information beyond size.

Interactions are judged at p < 0.05 on their likelihood-ratio test (no permutation null for these variants; the
garden-temperature permutation of the model of record is in `sv_burden_cargo.ipynb`), main effects on Wald p."""

md_specific = """## What is specific to this notebook

- **Fits.** All M2p (REML; local adaptation fitted per garden; every burden × garden temperature), minor-allele burdens
  (`CRTAG=_minor`), random garden slopes for every burden (`INTER_SET=all`), outputs in
  `results/sv_adaptive/final_models_cargo/` (the shuffle in `final_models_cargo_teshuf/`). Interaction LRT: ML fit
  with that one interaction dropped, 1 df. Model comparisons: ML log-likelihood, AIC.
- **Size** and **TE content** as defined above (*Size and reading frame*, *Content*): TE when `span_te` ≥ 0.5 in the
  split models, the fraction itself in the continuous model. Scale: % fitness per carried event (*Burden*).
- **Burden tables.** All from one builder and the master inputs (`_sv_burden_class_build.py --loc6`:
  `sv_event_carriers.npz`, `sv_event_classes.csv`, the catalogue's `context`): `founder_burden_event_<variant>_loc6_minor.csv`
  for cargo12s, cdssz10, size10, cargo11z / cargo12z, cont (cargo12c / cargo11c), and the shuffle tables
  `te_shuffle/founder_burden_event_cargo10_loc6_minor_shuf<seed>.csv` (`--shuffle 500`). Each build checks its totals
  against burden model 2's burdens."""

code_helpers = TC.code_fit + r"""
F10=fit("cargo12t")                                   # burden model 2, six locations: the model of record
print(f"model of record (burden model 2, cargo12t): ML logLik {F10['ml'].logLik:.2f}, df {int(F10['ml'].df)}, AIC {aic(F10):.1f}")
print(pd.DataFrame([row(F10,"sv_TEcds","TE · CDS"),row(F10,"sv_nTEcds","non-TE · CDS")]).round(4).to_string(index=False))
"""

md_split = """## 1. Content × size: TE / non-TE coding SVs below and above 500 bp

**Burden (cargo12s)**, left: the four coding terms (the ten non-coding terms of burden model 2 unchanged). **Contrasts**, right: TE
minus non-TE at each size (content at fixed size) and large minus small within each content class (size at fixed
content), ± 95% CI; filled = p < 0.05."""

code_split = r"""
F12s=fit("cargo12s_loc6")
T4=[("sv_TEcdsS","TE · CDS, < 500 bp","#E39A5C"),("sv_TEcdsL","TE · CDS, ≥ 500 bp","#7A2E00"),
    ("sv_nTEcdsS","non-TE · CDS, < 500 bp","#A3A3A3"),("sv_nTEcdsL","non-TE · CDS, ≥ 500 bp","#3A3A3A")]
CQ=[("sv_TEcdsS","sv_nTEcdsS","content, < 500 bp"),("sv_TEcdsL","sv_nTEcdsL","content, ≥ 500 bp"),
    ("sv_TEcdsL","sv_TEcdsS","size, within TE"),("sv_nTEcdsL","sv_nTEcdsS","size, within non-TE")]
fig,axs=plt.subplots(2,2,figsize=(13,5.2),gridspec_kw=dict(wspace=0.8,hspace=0.55))
for j,(suf,xl) in enumerate((("","% fitness per carried event"),(":bio1c","change per °C of garden temperature (% per event)"))):
    a=axs[0,j]; style(a); a.axvline(0,color="0.5",lw=1,ls=(0,(4,2))); yy=np.arange(4)[::-1]
    for k_,(t,lab,col) in enumerate(T4):
        e,se=pct(F12s,t,suf); p=F12s["C"].loc[t,"p"] if not suf else F12s["LRT"][t]
        a.errorbar(e,yy[k_],xerr=1.96*se,fmt="o",ms=6.5,lw=1.5,capsize=2.5,color=col,mfc=col if p<0.05 else "white")
        a.annotate(("p = " if not suf else "LRT p = ")+f"{p:.2g}",xy=(1.02,yy[k_]),xycoords=("axes fraction","data"),fontsize=7,color="0.35",va="center")
    a.set_yticks(yy); a.set_yticklabels([l for _,l,_ in T4],fontsize=8); a.set_xlabel(xl,fontsize=8)
    a=axs[1,j]; style(a); a.axvline(0,color="0.5",lw=1,ls=(0,(4,2)))
    for k_,(x_,y_,q) in enumerate(CQ):
        d,se,p=diff(F12s,x_,y_,suf); a.errorbar(d,yy[k_],xerr=1.96*se,fmt="s",ms=6,lw=1.5,capsize=2.5,color="0.25",mfc="0.25" if p<0.05 else "white")
        a.annotate(f"p = {p:.2g}",xy=(1.02,yy[k_]),xycoords=("axes fraction","data"),fontsize=7,color="0.35",va="center")
    a.set_yticks(yy); a.set_yticklabels([q for *_,q in CQ],fontsize=8); a.set_xlabel("difference, "+xl,fontsize=8)
for a,l_ in zip(axs.ravel(),"abcd"): a.annotate(l_,xy=(-0.55,1.03),xycoords="axes fraction",fontsize=11)
save(fig,"size_vs_te_split",nb=True); plt.show()
print(pd.DataFrame([row(F12s,t,lab) for t,lab,_ in T4]).round(4).to_string(index=False))
rows=[]
for x_,y_,q in CQ:
    for suf,w in (("","main"),(":bio1c","x temperature")):
        d,se,p=diff(F12s,x_,y_,suf); rows.append(dict(contrast=q,quantity=w,difference=d,se=se,p=p))
print("\nCONTRASTS (% per carried event, or per °C)"); print(pd.DataFrame(rows).round(4).to_string(index=False))
"""

md_sizeonly = """## 2. Splitting by size instead of by content

* **size10**: the whole model split by size — < 500 / ≥ 500 bp × the five locations, content ignored. Same number of
  terms and parameters as the model of record, so AIC compares them directly; but every location changes, not only
  coding sequence.
* **cdssz10**: only the coding split swapped — coding SVs < 500 / ≥ 500 bp, the ten non-coding terms of burden model 2
  unchanged. Against the model of record this compares the two ways of splitting coding SVs and nothing else.
* Every term of the size model, with its forest plots and contrasts, is in `sv_burden_size.ipynb`; the content model's
  in `sv_burden_cargo.ipynb`. Here only the comparison.
* **Nested tests** against cargo12s (coding split by both content and size, §1): adding content to the size split
  (cargo12s vs cdssz10) and adding size to the content split (cargo12s vs cargo10). Whichever addition improves the fit
  carries information the other split lacks. Likelihood-ratio χ² on the ML fits, df = difference in parameters."""

code_sizeonly = r"""
FS10=fit("size10_loc6"); FC=None
try: FC=fit("cdssz10_loc6")
except FileNotFoundError: print("cdssz10: fits not finished yet\n")
rows=[dict(model="burden model 2 (content x location; model of record)",logLik=F10["ml"].logLik,df=int(F10["ml"].df),AIC=aic(F10)),
      dict(model="size10 (size x location)",logLik=FS10["ml"].logLik,df=int(FS10["ml"].df),AIC=aic(FS10)),
      dict(model="cargo12s (coding: content x size)",logLik=F12s["ml"].logLik,df=int(F12s["ml"].df),AIC=aic(F12s))]
if FC is not None and FC["ml"] is not None: rows.insert(2,dict(model="cdssz10 (coding: size only)",logLik=FC["ml"].logLik,df=int(FC["ml"].df),AIC=aic(FC)))
M=pd.DataFrame(rows); M["dAIC_vs_model2"]=M.AIC-aic(F10); print("MODEL COMPARISON (ML fits)"); print(M.round(2).to_string(index=False))
print("\nNESTED TESTS")
def nest(big,small,lab):
    ddf=int(big["ml"].df-small["ml"].df); x2=2*(big["ml"].logLik-small["ml"].logLik)
    print(f"  {lab:46s} chi2 = {x2:6.2f}, df = {ddf}, p = {stats.chi2.sf(x2,ddf):.3g}")
nest(F12s,F10,"add size to the content split (cargo12s vs model 2)")
if FC is not None and FC["ml"] is not None: nest(F12s,FC,"add content to the size split (cargo12s vs cdssz10)")
R=[row(F10,"sv_TEcds","TE · CDS"),row(F10,"sv_nTEcds","non-TE · CDS"),
   row(FS10,"sv_Scds","small · CDS (< 500 bp, any content)"),row(FS10,"sv_Lcds","large · CDS (≥ 500 bp, any content)")]
if FC is not None and FC["ml"] is not None: R+=[row(FC,"sv_cdsS","small · CDS (cdssz10)"),row(FC,"sv_cdsL","large · CDS (cdssz10)")]
print("\nCODING TERMS"); print(pd.DataFrame(R).round(4).to_string(index=False))
"""

md_cov = """## 3. Size as a covariate

The founder's mean log10 length of the coding SVs it carries (`cdssz`, cargo11z), and the same for its non-coding SVs
(`ncdssz`, cargo12z), added to the model of record. With content held, does carrying longer coding SVs cost more?"""

code_cov = r"""
for ps in ("cargo11z","cargo12z"):
    F=fit(ps+"_loc6",d=PA)
    print(f"{ps}: dAIC vs model 2 {aic(F)-aic(F10):+.1f} ({int(F['ml'].df)} vs {int(F10['ml'].df)} df)")
    for t in [t for t in ("sv_cdssz","sv_ncdssz") if t in F["C"].index]:
        print(f"   {t[3:]:7s} per SD of the founder's mean log10 length: main {F['C'].loc[t,'estimate']:+.4f} (p {F['C'].loc[t,'p']:.3g}), "
              f"x temp {F['C'].loc[t+':bio1c','estimate']:+.4f} (LRT p {F['LRT'][t]:.3g})")
    for t,lab in (("sv_TEcds","TE · CDS"),("sv_nTEcds","non-TE · CDS")):
        r_=row(F,t,lab); print(f"   {lab:13s} {r_['pct_per_event']:+.2f}% (p {r_['p']:.3g}), x temp {r_['pct_per_event_per_degC']:+.3f}%/°C (LRT p {r_['LRT_p']:.3g})")
"""

md_cont = """## 4. Continuous TE content and size

Coding SVs described by numbers instead of classes: each carried coding event contributes
**b0 + bT · te + bS · ls + bTS · te · ls**, with te its TE fraction (`span_te`, 0–1) and ls its log10 length centred
at the median coding SV (so b0, bT are read at a coding SV of median length; bS, bTS per 10-fold change in length).
The founder's total is linear in four burdens — events, Σ te, Σ ls, Σ te · ls — each divided by its called coding
events (`_sv_burden_class_build.py cont`); the ten non-coding terms of burden model 2 unchanged. cargo11c drops the TE × size product.

**a–b**: the implied effect of carrying one coding SV, against its length, for a non-TE (te = 0), half-TE and
fully-TE SV (± 95% CI from the fit's covariance), at an average-temperature garden and per °C. Where the curves for
te = 0 and te = 1 separate at the same length, content matters at fixed size; a slope along the length axis is size."""

code_cont = r"""
CAT=pd.read_csv(f"{G}/sv_event_catalog.csv",usecols=["passes","context","size_bp"])          # the master location
LS0=float(np.median(np.log10(CAT[CAT.passes.astype(bool)&(CAT.context=="CDS")].size_bp)))
FC12=fit("cargo12c_loc6"); FC11=fit("cargo11c_loc6")
print(f"length centre: {10**LS0:.0f} bp (median of passing coding SVs)")
print(f"cargo12c: dAIC vs model 2 {aic(FC12)-aic(F10):+.1f} ({int(FC12['ml'].df)} vs {int(F10['ml'].df)} df); "
      f"cargo11c: {aic(FC11)-aic(F10):+.1f} ({int(FC11['ml'].df)} df); cargo12c vs cargo11c {aic(FC12)-aic(FC11):+.1f}\n")
NAMES=dict(sv_cdsN="b0  per coding event (te = 0, median length)",sv_cdsT="bT  per unit TE fraction",
           sv_cdsS="bS  per 10-fold length",sv_cdsTS="bTS TE fraction x 10-fold length")
for F in (FC12,FC11):
    print(F["name"]); print(pd.DataFrame([row(F,t,NAMES[t]) for t in NAMES if t in F["C"].index]).drop(columns="model").round(4).to_string(index=False)); print()
def effect(F,te,ls,suf=""):
    # % effect of one carried coding event with TE fraction te and centred log10 length ls, and its SE
    ts=[t for t in ("sv_cdsN","sv_cdsT","sv_cdsS","sv_cdsTS") if t in F["C"].index]
    w=dict(sv_cdsN=1.0,sv_cdsT=te,sv_cdsS=ls,sv_cdsTS=te*ls)
    g=np.array([w[t]*F["k"](t) for t in ts]); nm=[t+suf for t in ts]
    b=F["C"].loc[nm,"estimate"].to_numpy(); V=F["V"].loc[nm,nm].to_numpy(); return g@b,np.sqrt(g@V@g)
L=np.linspace(np.log10(50),np.log10(20000),80)
fig,axs=plt.subplots(1,2,figsize=(13,3.6),gridspec_kw=dict(wspace=0.3))
for a,(suf,yl) in zip(axs,(("","effect of one carried coding SV (% fitness)"),(":bio1c","change per °C of garden temperature (%)"))):
    style(a,axis="y"); a.axhline(0,color="0.5",lw=1,ls=(0,(4,2)))
    for te,col,lab in ((0,"#7A7A7A","non-TE (te = 0)"),(0.5,"#C27A3A","half TE"),(1,"#7A2E00","fully TE (te = 1)")):
        e=np.array([effect(FC12,te,l-LS0,suf) for l in L]); a.plot(10**L,e[:,0],color=col,lw=1.8,label=lab)
        a.fill_between(10**L,e[:,0]-1.96*e[:,1],e[:,0]+1.96*e[:,1],color=col,alpha=0.12,lw=0)
    a.set_xscale("log"); a.set_xlabel("SV length (bp)"); a.set_ylabel(yl,fontsize=8)
axs[0].legend(fontsize=7.5)
for a,l_ in zip(axs,"ab"): a.annotate(l_,xy=(-0.1,1.03),xycoords="axes fraction",fontsize=11)
save(fig,"size_vs_te_continuous",nb=True); plt.show()
rows=[]
for lab,ls_ in (("117 bp (median non-TE coding SV)",np.log10(117)),("500 bp",np.log10(500)),("3,848 bp (median TE coding SV)",np.log10(3848))):
    for suf,w_ in (("","main"),(":bio1c","x temperature")):
        e1,s1=effect(FC12,1,ls_-LS0,suf); e0,s0=effect(FC12,0,ls_-LS0,suf)
        ts=[t for t in ("sv_cdsN","sv_cdsT","sv_cdsS","sv_cdsTS")]; g=np.array([dict(sv_cdsN=0,sv_cdsT=1,sv_cdsS=0,sv_cdsTS=ls_-LS0)[t]*FC12["k"](t) for t in ts])
        nm=[t+suf for t in ts]; d_=g@FC12["C"].loc[nm,"estimate"].to_numpy(); sd_=np.sqrt(g@FC12["V"].loc[nm,nm].to_numpy()@g)
        rows.append(dict(length=lab,quantity=w_,fully_TE=e1,non_TE=e0,TE_minus_nonTE=d_,se=sd_,p=2*stats.norm.sf(abs(d_/sd_))))
print("CONTENT AT FIXED LENGTH (cargo12c): fully TE minus non-TE coding SV of the same length, % per carried event (or per °C)")
print(pd.DataFrame(rows).round(4).to_string(index=False))
"""

md_panel = """## 5. Sequencing panel: Cactus founders and PanGenie founders apart

Burden model 2 refitted on the 80 founders whose SVs come from their own assemblies (Cactus) and on the 151 whose SVs
are genotyped from short reads (PanGenie). Burdens are z-scored within each subset (the scale column converts back to
% per carried event with the subset's own SD); events, minor alleles and filters are still those of all 231 founders.
If short-read genotyping adds noise, effects should be stronger (further from zero) among the Cactus founders."""

code_panel = r"""
rows=[]
for sub,lab in (("","all 231 founders"),("cactus","80 Cactus founders"),("shortread","151 PanGenie founders")):
    F=fit("cargo12t",sub)
    for t,tl in (("sv_TEcds","TE · CDS"),("sv_nTEcds","non-TE · CDS"),("sv_TEintergenic","TE · intergenic"),("sv_nTEpromoter","non-TE · promoter")):
        r_=row(F,t,tl); r_["model"]=lab; rows.append(r_)
P_=pd.DataFrame(rows); print(P_.round(4).to_string(index=False))
fig,axs=plt.subplots(1,2,figsize=(12,2.9),gridspec_kw=dict(wspace=0.6)); COLS={"all 231 founders":"0.2","80 Cactus founders":"#2F6B8F","151 PanGenie founders":"#B07A2A"}
for a,(y,se,xl) in zip(axs,(("pct_per_event","se","% fitness per carried event"),("pct_per_event_per_degC","se_degC","change per °C (% per event)"))):
    style(a); a.axvline(0,color="0.5",lw=1,ls=(0,(4,2))); terms=P_.term.unique()
    for i,t in enumerate(terms):
        for j,(m_,c_) in enumerate(COLS.items()):
            r_=P_[(P_.term==t)&(P_.model==m_)].iloc[0]; p=r_.p if y=="pct_per_event" else r_.LRT_p
            a.errorbar(r_[y],i+(1-j)*0.22,xerr=1.96*r_[se],fmt="o",ms=5,capsize=2,color=c_,mfc=c_ if p<0.05 else "white",label=m_ if i==0 else None)
    a.set_yticks(range(len(terms))); a.set_yticklabels(terms,fontsize=8); a.invert_yaxis(); a.set_xlabel(xl,fontsize=8)
axs[1].legend(fontsize=7,loc="lower right")
save(fig,"size_vs_te_panels",nb=True); plt.show()
"""

md_shuf = """## 6. Size-conditioned TE-label shuffle

Among coding SVs of the same kind (insertion / deletion) and the same size bin (20 quantile bins of log10 length), the
TE / non-TE label is reassigned at random, the TE · CDS and non-TE · CDS burdens rebuilt, and burden model 2 refitted
(`_sv_burden_te_shuffle_build.py`, `_submit_te_shuffle.sh`). Each shuffle keeps every event, its carriers and size, and
the real classes' size and kind composition; only the information content carries beyond size is destroyed. Seed 0
(the real labels) must reproduce the model of record. The observed TE · CDS terms and TE − non-TE contrasts are set
against the shuffled ones: the null mean is what size alone produces, the excess is what it does not; p two-sided
around the null mean."""

code_shuf = r"""
PS=f"{G}/final_models_cargo_teshuf"
seeds=sorted(int(f.split("_shuf")[1][:4]) for f in glob.glob(f"{PS}/coef_M2p_reml_*_cargo10_loc6_refid{MS}_intall{MT}_shuf*.csv"))   # six-location shuffles   # this mode's shuffles only
def shuf_stats(seed):
    F=fit("cargo10_loc6",tag=f"{MT}_shuf{seed:04d}",d=PS); out={}
    for suf,w in (("","main"),(":bio1c","xtemp")):
        out[f"TEcds_{w}"]=pct(F,"sv_TEcds",suf)[0]; out[f"nTEcds_{w}"]=pct(F,"sv_nTEcds",suf)[0]
        out[f"TE_minus_nTE_{w}"]=diff(F,"sv_TEcds","sv_nTEcds",suf)[0]
    return out
if 0 not in seeds: print("seed 0 not finished yet")
else:
    o0=shuf_stats(0); ref={}
    for suf,w in (("","main"),(":bio1c","xtemp")):
        ref[f"TEcds_{w}"]=pct(F10,"sv_TEcds",suf)[0]; ref[f"nTEcds_{w}"]=pct(F10,"sv_nTEcds",suf)[0]; ref[f"TE_minus_nTE_{w}"]=diff(F10,"sv_TEcds","sv_nTEcds",suf)[0]
    assert all(abs(o0[k]-ref[k])<1e-4 for k in ref), (o0,ref)   # two separate fits of the same model: optimizer noise ~1e-6
    print("check: seed 0 (real labels) reproduces the model of record's coding terms")
    NL=pd.DataFrame([shuf_stats(s) for s in seeds if s>0]); print(f"shuffled replicates finished: {len(NL)}\n")
    rows=[]
    for k_ in NL.columns:
        mu=NL[k_].mean(); ex=o0[k_]-mu; p=max((np.abs(NL[k_]-mu)>=abs(ex)).mean(),1/len(NL))
        rows.append(dict(statistic=k_,observed=o0[k_],null_mean=mu,null_sd=NL[k_].std(),excess=ex,p=p))
    print("OBSERVED vs SIZE-CONDITIONED SHUFFLE (% per carried event; xtemp per °C)"); print(pd.DataFrame(rows).round(4).to_string(index=False))
    fig,axs=plt.subplots(1,4,figsize=(16,2.8),gridspec_kw=dict(wspace=0.3))
    for a,k_ in zip(axs,("TEcds_main","TEcds_xtemp","TE_minus_nTE_main","TE_minus_nTE_xtemp")):
        style(a,axis="y"); a.hist(NL[k_],bins=40,color="0.75"); a.axvline(NL[k_].mean(),color="0.35",ls="--",lw=1.2); a.axvline(o0[k_],color="#7A2E00",lw=2)
        a.set_xlabel(dict(TEcds_main="TE · CDS, % per event",TEcds_xtemp="TE · CDS × temperature, % per °C",
                          TE_minus_nTE_main="TE − non-TE CDS, % per event",TE_minus_nTE_xtemp="TE − non-TE CDS × temp, % per °C")[k_],fontsize=8)
    axs[0].set_ylabel("shuffles")
    save(fig,"size_vs_te_label_shuffle",nb=True); plt.show()
"""

# ---- COUNT text (BURDEN_MODE=count, 2026-10-10): every number from the executed count notebook's printed outputs ----
md_title_count = """# SV size or TE content? Every burden-model test in one place

TE-content coding SVs carry a fitness cost in burden model 2 (`sv_burden_cargo_count.ipynb`, the model of record:
TE / non-TE content × the six locations of burden model 1, minor alleles, count burdens). TE SVs are also long (most
large coding SVs are TE content, few small ones: 60.0% of the ≥ 500 bp and 8.9% of the < 500 bp passing coding events,
`sv_burden_size_count.ipynb` §1; CDS is the same set under every location rule), so the obvious objection is that the cost is a **size** effect that the content split picks up. This notebook
collects every burden-model test of that, all on the same events, founders, minor alleles and model settings as the
model of record — only the way coding SVs are described changes:

1. **Content × size split** — TE / non-TE × < 500 / ≥ 500 bp in coding sequence (cargo12s); the allele-level test
   at the same split is `sv_allele_change_te.ipynb` §6.
2. **Size split instead of content** — the whole model by size (size10), and only the coding split swapped
   (cdssz10), with nested likelihood-ratio tests against the model holding both splits.
3. **Size as a covariate** — the founder's mean coding SV length added (cargo11z, cargo12z).
4. **Continuous** — every coding SV's effect a linear function of its TE fraction, its length and their product
   (cargo12c / cargo11c).
5. **Sequencing panel** — burden model 2 on the 80 Cactus (assembly) founders and the 151 PanGenie (short-read
   genotyped) founders apart.
6. **Size-conditioned TE-label shuffle** — the null of the TE terms when content carries no information beyond size
   (500 shuffles, refitted on counts).

Interactions are judged at p < 0.05 on their likelihood-ratio test (no garden-temperature permutation null for these
variants; for the model of record see `sv_burden_cargo_count.ipynb`), main effects on Wald p. Every fit here is on the
six locations of burden model 1 (variants fitted with LOC6=1, tagged `_loc6`). The Reading at the end
summarises the count fits."""

md_specific_count = """## What is specific to this notebook

- **Fits.** All M2p (REML; local adaptation fitted per garden; every burden × garden temperature), minor-allele
  **count** burdens (`CRTAG=_minor`, `BURDEN_MODE=count`, fits tagged `_count`), random garden slopes for every burden
  (`INTER_SET=all`), outputs in `results/sv_adaptive/final_models_cargo/` (the shuffle in
  `final_models_cargo_teshuf/`). Interaction LRT: ML fit with that one interaction dropped, 1 df. Model comparisons:
  ML log-likelihood, AIC.
- **Size** and **TE content** as defined above (*Size and reading frame*, *Content*): TE when `span_te` ≥ 0.5 in the
  split models, the fraction itself in the continuous model. Scale: % fitness per carried event = coefficient × 100 /
  SD of the count (see the header).
- **Burden tables.** All from one builder and the master inputs (`_sv_burden_class_build.py --loc6`:
  `sv_event_carriers.npz`, `sv_event_classes.csv`, the catalogue's `context`): `founder_burden_event_<variant>_loc6_minor.csv`
  for cargo12s, cdssz10, size10, cargo11z / cargo12z, cont (cargo12c / cargo11c), and the shuffle tables
  `te_shuffle/founder_burden_event_cargo10_loc6_minor_shuf<seed>.csv` (`--shuffle 500`). Each build checks its totals
  against burden model 2's burdens."""

md_cov_count = """## 3. Size as a covariate

The founder's mean log10 length of the coding SVs it carries (`cdssz`, cargo11z), and the same for its non-coding SVs
(`ncdssz`, cargo12z), added to burden model 2. These two stay **means** of log10 length in count mode (a sum of
lengths would just be another count). With content held, does carrying longer coding SVs cost more?"""

md_cont_count = """## 4. Continuous TE content and size

Coding SVs described by numbers instead of classes: each carried coding event contributes
**b0 + bT · te + bS · ls + bTS · te · ls**, with te its TE fraction (`span_te`, 0–1) and ls its log10 length centred
at the median coding SV (so b0, bT are read at a coding SV of median length; bS, bTS per 10-fold change in length).
The founder's total is linear in four burdens — events, Σ te, Σ ls, Σ te · ls — each **summed over the founder's
carried coding events** (count mode: not divided by its called coding events; `_sv_burden_class_build.py cont`) and
z-scored; the ten non-coding terms of burden model 2 unchanged. cargo11c drops the TE × size product.

**a–b**: the implied effect of carrying one coding SV, against its length, for a non-TE (te = 0), half-TE and
fully-TE SV (± 95% CI from the fit's covariance), at an average-temperature garden and per °C. Where the curves for
te = 0 and te = 1 separate at the same length, content matters at fixed size; a slope along the length axis is size."""

md_shuf_count = """## 6. Size-conditioned TE-label shuffle

Among coding SVs of the same kind (insertion / deletion) and the same size bin (20 quantile bins of log10 length), the
TE / non-TE label is reassigned at random, the TE · CDS and non-TE · CDS count burdens rebuilt, and burden model 2
refitted (`_sv_burden_class_build.py --loc6 --shuffle 500`, `_submit_te_shuffle.sh`; 500 shuffles). Each shuffle
keeps every event, its carriers and size, and the real classes' size and kind composition; only the information content
carries beyond size is destroyed. Seed 0 (the real labels) must reproduce burden model 2. The observed TE · CDS
terms and TE − non-TE contrasts are set against the shuffled ones: the null mean is what size alone produces, the
excess is what it does not; p two-sided around the null mean (smallest attainable 1/500 = 0.002)."""

md_reading_count = """## Reading (count burdens)

All fits on the six locations of burden model 1; main effects Wald p, interactions LRT p (no permutation null for these
variants), the shuffle its own empirical p.

- **Model of record (burden model 2, cargo12t).** TE · CDS −2.60% per carried event (Wald p 0.015) and −0.43%/°C (LRT p
  0.0017); non-TE · CDS −0.44% (p 0.39), −0.03%/°C (LRT p 0.54).
- **§1 content × size.** Only TE ≥ 500 bp is significant on its own (−2.56%, p 0.043; −0.43%/°C, LRT p 0.0023); TE
  < 500 bp has a similar estimate (−2.80%, p 0.13; −0.44%/°C, LRT p 0.068). Content at fixed size, × temperature:
  −0.43%/°C at ≥ 500 bp (p 0.015), −0.41%/°C at < 500 bp (p 0.10); no main contrast is significant (p ≥ 0.20). Size at
  fixed content: nothing (p ≥ 0.36 main, ≥ 0.79 × temperature).
- **§2 size split.** The size × location model (size10) has the lowest AIC (−35.1 against model 2), but it changes every
  location, not only coding sequence; swapping only the coding split (cdssz10) is worse (+29.6). Nested on cargo12s:
  adding content to the size split χ² = 43.33, 6 df, p = 1.0e-07; adding size to the content split χ² = 13.73, 6 df,
  p = 0.033. Both splits carry information about coding SVs; content much more.
- **§3 size covariate.** `cdssz` is null (main p 0.47, × temperature LRT p 0.92; cargo11z ΔAIC +5.1); with it TE · CDS is
  −2.21% (p 0.065) and −0.43%/°C (LRT p 0.0032). cargo12z: ΔAIC +3.6, `ncdssz` null (p 0.82; LRT p 0.38).
- **§4 continuous.** Only the TE fraction's temperature term is significant (bT −0.41%/°C, LRT p 0.028; length terms
  p ≥ 0.75). Fully TE minus non-TE at the same length, × temperature: −0.41 at 117 bp (p 0.053), −0.41 at 500 bp
  (p 0.013), −0.40 at 3,848 bp (p 0.051); main differences p 0.16–0.38. Both continuous models fit worse than model 2
  by AIC (+19.1, +13.2).
- **§5 panels.** TE · CDS holds in both sequencing routes: −3.56% and −0.48%/°C among the 80 Cactus founders (p 0.018,
  LRT p 0.0034), −3.70% and −0.49%/°C among the 151 PanGenie founders (p 0.010, LRT p 0.0035).
- **§6 shuffle (500).** Size alone reproduces the main effect: TE · CDS observed −2.60% against a null mean of −2.34%
  (p 0.64); TE − non-TE −2.16 against −1.85 (p 0.65). The temperature term exceeds the size-matched null only
  borderline: TE · CDS −0.43 against −0.23%/°C (p 0.080), TE − non-TE −0.40 against −0.15%/°C (p 0.072).

So on six locations: the main-effect cost of TE coding SVs is what their size predicts; the temperature dependence is
where content adds to size (the nested test, the ≥ 500 bp contrast, the continuous model's TE term), but against the
size-conditioned shuffle it sits at p = 0.08, not below 0.05. Size and TE content are hard to separate in coding
sequence, because whole TEs are long: above 500 bp most coding SVs are TE content (60%)."""

if __name__ == "__main__":
    import _count_mode as CM
    nm, cells = CM.apply("sv_burden_size_vs_te.ipynb", [
        new_markdown_cell(md_title), new_markdown_cell(definitions("frame", "unit", "pa", "region", "content", "sizeframe", "filter", "burden")),
        new_markdown_cell(md_specific), new_code_cell(code_setup), new_code_cell(code_helpers),
        new_markdown_cell(md_split), new_code_cell(code_split),
        new_markdown_cell(md_sizeonly), new_code_cell(code_sizeonly),
        new_markdown_cell(md_cov), new_code_cell(code_cov),
        new_markdown_cell(md_cont), new_code_cell(code_cont),
        new_markdown_cell(md_panel), new_code_cell(code_panel),
        new_markdown_cell(md_shuf), new_code_cell(code_shuf),
    ] + ([new_markdown_cell(md_reading_count)] if CM.MODE == "count" else []), "sv_burden_size_vs_te.ipynb",
       text={md_title: md_title_count, md_specific: md_specific_count, md_cov: md_cov_count, md_cont: md_cont_count,
             md_shuf: md_shuf_count},
       dropped="\n\n§6, the size-conditioned TE-label shuffle, was refitted on counts (`_submit_te_shuffle.sh` BURDEN_MODE=count, "
               "500 shuffles; overnight 2026-10-09).")
    build(nm, cells)
