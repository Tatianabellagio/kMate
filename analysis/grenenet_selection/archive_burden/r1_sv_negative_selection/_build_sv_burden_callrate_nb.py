#!/usr/bin/env python
"""notebooks/sv_burden_callrate.ipynb -- is the coding-SV result stable if the founder call-rate filter
is relaxed from 0.9 to 0.7 and 0.5?

The short answer is that the POOLED coding effect does not survive relaxation, and that this is not the
failure it first looks like: splitting the coding burden by call-rate tier and putting both tiers in one
model shows the reported effect intact on the events it was always fitted on, and an opposite-signed
signal on the events relaxation newly admits. Pooling the two averages them toward zero.

Inputs (all already on disk, built by _submit_callrate.sh / _submit_callrate_fits.sh /
_submit_callrate_tiers.sh / _submit_crtier_fit.sh):
  founder_burden_event{,_cr70,_cr50}.csv      burdens at the three floors, kinship held at 0.9 throughout
  final_models_pooled_all/*{,_cr70,_cr50}     THE model refit on each
  founder_burden_event_callrate.csv           coding split into highcall (>=208/231) / lowcall (116-207)
  final_models_pooled_all/*_freqCDSlowcallhighcall   both tiers in one model
`basic` env.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _main_fig_common import build, new_markdown_cell, new_code_cell, code_setup_burden as code_setup
from _nb_definitions import definitions

md_title = """# Does the coding-SV result survive a looser call-rate filter?

The reported model keeps only SV events genotyped in **≥ 90 %** of the 231 founders. That is a stringent
floor, and the question is whether the headline depends on it. This notebook refits the whole model on
burdens rebuilt at **0.7** and **0.5** and reports what changes.

Numbers in this notebook's text are from the 2026-10-09 rebuild (minor-allele burdens, flank location).

**What happens.** Relaxing the floor more than doubles the callable event set, and the pooled coding-SV
main effect goes from −0.90 %/variant (p = 0.050) to −0.18 (p = 0.43) at 0.7. On its face the result does not
replicate.

**Why that reading is incomplete.** The relaxed burden is not a noisier version of the same variable. §4 splits the
coding burden by call-rate tier and fits both tiers **simultaneously**: the events the reported model uses keep their
effect (−0.99 %/variant, p = 0.031), while the newly admitted events have none (+0.37 %/variant, p = 0.17). The two
differ (p = 0.016). Pooling them dilutes the effect.

**What is held fixed.** Only the SV burden table changes between arms. Fitness, the SNP coding burden,
every covariate, and the kinship GRM — which is built from SNPs held at the 0.9 floor in all three arms —
are identical, so the comparison isolates the SV filter.

```r
y ~ snp_CDS + sv_CDS + sv_TE + sv_promoter + sv_intergenic + cactus
    + sv_CDS:bio1c + sv_TE:bio1c + sv_promoter:bio1c
    + obio1c + obio1c:bio1c
    + (1 | garden) + (1 | kin) + (0 + obio1c | garden)
    + (0 + sv_CDS | garden) + (0 + sv_TE | garden) + (0 + sv_promoter | garden)
```
"""

code_load = r"""
PA=f"{G}/final_models_pooled_all"
BASE="_x_obio1cobio1cbio1c_re0obio1cgarden"
CTX6=["CDS","UTR","intron","TE","promoter","intergenic"]
MT="_minor"                                     # burdens count each event's MINOR allele (CRTAG=..._minor), SNPs too
MODE="rate"                                     # rate: carried / called (reported); count: z(carried) -- §3-5's fits
MS="_count" if MODE=="count" else ""            # the fits' file tag for count burdens (before the floor / _minor tag)
ARMS=[(MT,"0.9  (reported)"),("_cr70"+MT,"0.7"),("_cr50"+MT,"0.5")]
ACOL={MT:"#4A3B6B","_cr70"+MT:"#C46A10","_cr50"+MT:"#8C6D1F"}
# which model: the count notebook refits THE reported model (all6: every context its own burden and its own temperature
# interaction, 2026-10-14 `_submit_count_fixes.sh`); the rate notebook keeps the sv6 fits its text describes
P6="all6" if MODE=="count" else ""
PS,IS=(f"_{P6}","_intall") if P6 else ("","")   # pool and INTER_SET=all tags in the fit suffixes
if P6:
    BURD=["snp_CDS","sv_CDS","sv_UTR","sv_intron","sv_TE","sv_promoter","sv_intergenic"]
    SVT=["sv_CDS","sv_UTR","sv_intron","sv_TE","sv_promoter","sv_intergenic"]
else:
    BURD=["snp_CDS","sv_CDS","sv_TE","sv_promoter","sv_intergenic"]
    SVT=["sv_CDS","sv_TE","sv_promoter"]
LAB={"snp_CDS":"SNPs, coding","sv_CDS":"SVs, coding","sv_UTR":"SVs, UTR","sv_intron":"SVs, intron",
     "sv_TE":"SVs, reference TE","sv_promoter":"SVs, promoter","sv_intergenic":"SVs, intergenic"}
def arm(cr,pool=P6):
    S=f"{BASE}{'_'+pool if pool else ''}_refid{MS}{'_intall' if pool=='all6' else ''}{cr}"
    sc=pd.read_csv(f"{PA}/pooled_rate_scale_x_obio1cobio1cbio1c{'_'+pool if pool else ''}{MS}{cr}.csv").set_index("context")
    o={"co":pd.read_csv(f"{PA}/coef_M2p_reml{S}.csv").set_index("term"),
       "V":pd.read_csv(f"{PA}/vcov_M2p_reml{S}.csv",index_col=0),"sc":sc,
       "ll":pd.read_csv(f"{PA}/loglik_M2p_reml{S}.csv").iloc[0],"suf":S}
    o["pv"]={f"sv_{c}":100/(sc.loc[c,"sd_rate"]*sc.loc[c,"med_called"]) for c in sc.index}
    o["pv"]["snp_CDS"]=1.0
    g=lambda n: pd.read_csv(f"{PA}/loglik_{n}{S}.csv").logLik[0]
    # take the interaction terms from the fit itself: cds2 carries sv_nonCDS, sv6 carries sv_TE/sv_promoter
    o["LRT"]={t.split(":")[0]: stats.chi2.sf(2*(g("M2p_ml")-g(f"M2p_ml_drop_{t.split(':')[0]}")),1)
              for t in o["co"].index if t.endswith(":bio1c") and t.startswith("sv_")}
    return o
A={cr:arm(cr) for cr,_ in ARMS}
C2={cr:arm(cr,"cds2") for cr,_ in ARMS}
LONG=pd.read_csv(f"{G}/onestage_all/long.csv",dtype={"founder":str})
TECH=LONG.drop_duplicates("founder").set_index("founder").cactus
BUR={cr:pd.read_csv(f"{G}/founder_burden_event{cr}.csv",dtype={"founder":str}).set_index("founder")
     for cr,_ in ARMS}
def rate(B,ctxs):
    car=sum(B[f"ins_all_{c}_all"]+B[f"del_all_{c}_all"] for c in ctxs)
    cal=sum(B[f"called_ins_all_{c}_all"]+B[f"called_del_all_{c}_all"] for c in ctxs)
    return car/cal
print("Loaded the model at three founder call-rate floors, plus the two-tier fit.\n")
for cr,lab in ARMS:
    print(f"  floor {lab:16s} logLik {A[cr]['ll'].logLik:10.2f}  df {int(A[cr]['ll'].df)}  "
          f"singular {A[cr]['ll'].singular}")
"""

md_counts = """## 1 · What relaxing the floor lets in

How many SV events a typical founder is **genotyped at**, by genomic context, at each floor. This is the
denominator of the burden rate, so it is the quantity the filter actually controls."""

code_counts = r"""
T=pd.DataFrame({lab:[int((BUR[cr][f"called_ins_all_{c}_all"]+BUR[cr][f"called_del_all_{c}_all"]).median())
                     for c in CTX6] for cr,lab in ARMS},index=CTX6)
fig,axs=plt.subplots(1,2,figsize=(11.4,3.3),gridspec_kw=dict(width_ratios=[1.35,1],wspace=0.34))
a=axs[0]; style(a); panel(a,"a",x=-0.14)
w=0.26
for j,(cr,lab) in enumerate(ARMS):
    a.barh(np.arange(len(CTX6))+(j-1)*w,T[lab],height=w,color=ACOL[cr],lw=0,label=f"floor {lab}")
a.set_yticks(range(len(CTX6))); a.set_yticklabels(CTX6,fontsize=8.5); a.invert_yaxis()
a.set_xlabel("SV events a typical founder is genotyped at",fontsize=8.5)
a.legend(fontsize=7.5,loc="lower right",handlelength=1.1)
a=axs[1]; style(a,axis="both"); panel(a,"b",x=-0.16)
fo=BUR[MT].index
for cr,lab in ARMS:
    v=np.sort(BUR[cr].loc[fo,"callrate_sv"].to_numpy(float))
    a.plot(v,np.linspace(0,1,len(v)),color=ACOL[cr],lw=1.6,label=f"floor {lab}")
a.set_xlabel("that founder's SV genotyping call rate",fontsize=8.5)
a.set_ylabel("fraction of founders",fontsize=8.5); a.legend(fontsize=7.5,loc="upper left")
save(fig,"callrate_inputs",nb=True); plt.show()
T.loc["ALL"]=T.sum()
print("median SV events a founder is genotyped at, by context:\n"); print(T.to_string())
b=T.loc["ALL",ARMS[0][1]]
print("\n  relative to the reported set: "+"   ".join(
    f"{lab} {100*T.loc['ALL',lab]/b:.0f}%" for _,lab in ARMS))
print("\n  how similar is the burden itself across floors? (correlation across the 231 founders)")
for nm,cs in (("coding",["CDS"]),("non-coding",[c for c in CTX6 if c!="CDS"])):
    r9,r7,r5=(rate(BUR[cr].loc[fo],cs).to_numpy(float) for cr,_ in ARMS)
    print(f"    {nm:11s} 0.9 vs 0.7 r = {np.corrcoef(r9,r7)[0,1]:+.3f}   "
          f"0.9 vs 0.5 r = {np.corrcoef(r9,r5)[0,1]:+.3f}   "
          f"0.7 vs 0.5 r = {np.corrcoef(r7,r5)[0,1]:+.3f}")
"""

md_dist = """## 2 · How genotyping success varies across the panel

Two distributions, because they turn out to explain most of what follows.

**(a)** The fraction of events that clear each floor, by context. Coding and reference-TE events are by
far the hardest to genotype — only **27.2 %** of coding events are called in ≥ 90 % of founders (reference
TE 14.6 %), against 48.6 % of intron events. The 0.9 filter is therefore not a mild trim in CDS; it keeps about a
quarter of them.

**(b, c)** Event size against genotyping success. Larger events are called in fewer founders, and in
**coding sequence this coupling is steeper than in TE, promoter or intergenic sequence**: median coding event
size rises 212 → 624 → 732 bp across the genotyping bands, while TE, promoter and intergenic sizes barely move (UTR
and intron events grow too). So the
events a relaxed floor newly admits in CDS are not a random sample of coding SVs — they are systematically
the big ones."""

code_dist = r'''
CAT=pd.read_csv(f"{G}/sv_event_catalog.csv")
CAT["cls"]=CAT.key.map(pd.read_csv(f"{G}/sv_event_gcargo.csv",usecols=["key","cls"]).set_index("key").cls)   # what each event carries
CAT["top_family"]=CAT.key.map(pd.read_csv(f"{G}/graffite/sv_repeat_class_events.csv",usecols=["rep_key","top_family"])
                              .set_index("rep_key").top_family).replace("",np.nan)                         # its TE family, if any
AP=CAT[CAT.n_carriers>=2].copy()
CTXC={"CDS":"#2F4A1F","UTR":"#4E6B3A","intron":"#7E9B6B","TE":"#B04A00",
      "promoter":"#4A6B8A","intergenic":"#9A9A9A"}
FLOORS=[(208,"0.9"),(162,"0.7"),(116,"0.5")]
fig=plt.figure(figsize=(13.4,3.6))
gs=fig.add_gridspec(1,3,width_ratios=[1.05,1,1.05],wspace=0.42)
a=fig.add_subplot(gs[0,0]); style(a); panel(a,"a",x=-0.30)
w=0.26
for j,(thr,lab) in enumerate(FLOORS):
    vals=[100*(AP[AP.context==c].n_called>=thr).mean() for c in CTX6]
    a.barh(np.arange(len(CTX6))+(j-1)*w,vals,height=w,lw=0,
           color=[CTXC[c] for c in CTX6],alpha=1.0-0.30*j)
    if j==0:
        for i,v in enumerate(vals):
            a.annotate(f"{v:.1f}%",xy=(v,i-w),xytext=(3,0),textcoords="offset points",
                       va="center",fontsize=6.5,color="0.3")
a.set_yticks(range(len(CTX6))); a.set_yticklabels(CTX6,fontsize=8.5); a.invert_yaxis()
a.set_xlabel("% of SV events called in >= X of founders\n(dark to light: 0.9, 0.7, 0.5)",fontsize=8)
a=fig.add_subplot(gs[0,1]); style(a,axis="both"); panel(a,"b",x=-0.22)
D=AP[(AP.context=="CDS")&(AP.n_called>=116)].copy()
D["tier"]=np.where(D.n_called>=208,"highcall","lowcall")
for t,c in (("highcall","#4A3B6B"),("lowcall","#C46A10")):
    v=np.log10(D.size_bp[D.tier==t].to_numpy())
    a.hist(v,bins=44,density=True,histtype="step",lw=1.7,color=c,label=f"coding, {t}")
    a.axvline(np.median(v),color=c,lw=1.0,ls=":")
a.set_xlabel("event size (bp), log$_{10}$",fontsize=8.5); a.set_ylabel("density",fontsize=8.5)
a.legend(fontsize=7.5,loc="upper right")
a.set_xticks([2,3,4,5]); a.set_xticklabels(["100","1k","10k","100k"],fontsize=8)
a=fig.add_subplot(gs[0,2]); style(a,axis="both"); panel(a,"c",x=-0.22)
BANDS=[(208,231,"called >=0.9"),(162,207,"0.7-0.9"),(116,161,"0.5-0.7")]
for c in CTX6:
    g=AP[AP.context==c]
    med=[g[(g.n_called>=lo)&(g.n_called<=hi)].size_bp.median() for lo,hi,_ in BANDS]
    a.plot(range(len(BANDS)),med,"o-",color=CTXC[c],lw=1.6,ms=5,label=c)
a.set_xticks(range(len(BANDS))); a.set_xticklabels([l for _,_,l in BANDS],fontsize=7.5)
a.set_yscale("log"); a.set_ylabel("median event size (bp)",fontsize=8.5)
a.set_xlabel("how well the event is genotyped",fontsize=8.5)
a.legend(fontsize=7,ncol=2,loc="upper left")
save(fig,"callrate_distributions",nb=True); plt.show()
print("% OF SV EVENTS CALLED IN >= X OF THE 231 FOUNDERS\n")
print(pd.DataFrame([{"context":c,**{f">={l}":f"{100*(AP[AP.context==c].n_called>=t).mean():.1f}%"
                     for t,l in FLOORS},"events":f"{int((AP.context==c).sum()):,}"}
                    for c in CTX6]).to_string(index=False))
print("\n\nMEDIAN EVENT SIZE (bp) BY CONTEXT AND GENOTYPING BAND\n")
print(pd.DataFrame([{"context":c,**{l:f"{AP[(AP.context==c)&(AP.n_called>=lo)&(AP.n_called<=hi)].size_bp.median():,.0f}"
                     for lo,hi,l in BANDS}} for c in CTX6]).to_string(index=False))
print("\n  coding size grows 11x across the bands; every other context is flat or shrinks.")
print(f"  Spearman(size, n_called) among coding events: "
      f"rho = {stats.spearmanr(D.size_bp,D.n_called).correlation:+.3f}")
'''
md_stack = """### The same size distribution, stacked by what the events are

Panel (b) above shows coding events only, and as densities — so it says how the two tiers differ in shape
but not what they are made of. These are the same size axis as counts, stacked.

**Top row: every context.** The size axis is dominated by different things at different scales, and the two
tiers are made of different mixtures.

**Bottom row: coding events only, stacked by class** (the 8 classes of `sv_insertion_cargo_repeatmasker.ipynb`:
TE and gene content of the SV sequence) — the classification that would carry a "these are really TEs"
explanation. The table under the figure gives each class's share of the two tiers."""

code_stack = r'''
SQC={"TE":"#B04A00","partial TE":"#E8BE97","known gene + TE":"#5E7F46","unannotated gene + TE":"#D48241",
     "known gene, no TE":"#1F3315","unannotated gene, no TE":"#C9A227","simple repeat":"#8C8C8C","nothing identified":"#BDBDBD"}
SQ=[k for k in SQC if k in set(AP.cls.dropna())]                          # the 8 classes (sv_event_gcargo.csv)
AP2=AP[AP.n_called>=116].copy()
AP2["tier"]=np.where(AP2.n_called>=208,"highcall","lowcall")
EDG=np.linspace(np.log10(50),np.log10(AP2.size_bp.max()),40)
ctr=0.5*(EDG[1:]+EDG[:-1]); wid=np.diff(EDG)
fig,axs=plt.subplots(2,2,figsize=(11.6,6.2),sharex=True,
                     gridspec_kw=dict(hspace=0.30,wspace=0.20))
for j,tier in enumerate(("highcall","lowcall")):
    T=AP2[AP2.tier==tier]
    a=axs[0,j]; style(a,axis="both"); panel(a,"ab"[j],x=-0.10)
    bot=np.zeros(len(ctr))
    for c in CTX6:
        h,_=np.histogram(np.log10(T.size_bp[T.context==c]),bins=EDG)
        a.bar(ctr,h,width=wid,bottom=bot,color=CTXC[c],lw=0,label=c); bot+=h
    a.annotate(f"{tier}  ({len(T):,} events)",xy=(0.97,0.95),xycoords="axes fraction",
               ha="right",va="top",fontsize=8,color="0.25")
    a.set_ylabel("events",fontsize=8.5)
    if j==0: a.legend(fontsize=7,ncol=2,loc="upper left")
    a=axs[1,j]; style(a,axis="both"); panel(a,"cd"[j],x=-0.10)
    Tc=T[T.context=="CDS"]; bot=np.zeros(len(ctr))
    for k in SQ:
        h,_=np.histogram(np.log10(Tc.size_bp[Tc.cls==k]),bins=EDG)
        a.bar(ctr,h,width=wid,bottom=bot,color=SQC[k],lw=0,label=k); bot+=h
    a.annotate(f"coding only, {tier}  ({len(Tc):,})",xy=(0.97,0.95),xycoords="axes fraction",
               ha="right",va="top",fontsize=8,color="0.25")
    a.set_ylabel("coding events",fontsize=8.5)
    a.set_xlabel("event size (bp), log$_{10}$",fontsize=8.5)
    a.set_xticks([2,3,4,5]); a.set_xticklabels(["100","1k","10k","100k"],fontsize=8)
    if j==0: a.legend(fontsize=7,loc="upper left")
save(fig,"callrate_size_stacked",nb=True); plt.show()
print("COMPOSITION BY CONTEXT, within each call tier (% of that tier's events)\n")
print(pd.crosstab(AP2.context,AP2.tier,normalize="columns").mul(100).round(1)
        .reindex(CTX6).to_string())
print("\n\nCODING EVENTS ONLY -- composition by sequence class (%)\n")
CC_=AP2[AP2.context=="CDS"]
print(pd.crosstab(CC_.cls,CC_.tier,normalize="columns").mul(100).round(1).reindex([k for k in SQC if k in set(CC_.cls)]).to_string())
print("\n\nMEDIAN SIZE (bp) by context and tier -- where the tiers actually separate\n")
print(pd.DataFrame({t:[g[g.context==c].size_bp.median() for c in CTX6]
                    for t,g in AP2.groupby("tier")},index=CTX6).round(0).to_string())
'''
md_pooled = """## 3 · The model at each floor

Every fixed effect of the reported model, refit on each burden table. **(a)** burden main effects,
**(b)** the garden-temperature interactions (likelihood-ratio tested). Filled markers are p < 0.05.

The coding main effect is the one that moves: it collapses toward zero at both relaxed floors, while
`snp_CDS` — the matched SNP burden, which the filter never touched — gets *stronger*. That rules out a
general loss of power and points at the SV burden variable itself.

The interactions do **not** collapse. Coding × temperature stays significant at every floor."""

code_pooled = r"""
fig,axs=plt.subplots(1,2,figsize=(13.2,5.0 if P6 else 3.6),gridspec_kw=dict(width_ratios=[1.15,1],wspace=0.95))
for a,(terms,kind,pl) in zip(axs,[(BURD,"main","a"),(SVT,"inter","b")]):
    style(a); panel(a,pl,x=-0.40); a.axvline(0,color="0.35",lw=1,ls="--")
    for i,t in enumerate(terms):
        for j,(cr,lab) in enumerate(ARMS):
            o=A[cr]; nm=t if kind=="main" else f"{t}:bio1c"
            k=o["pv"].get(t,1.0); e,s_=o["co"].loc[nm,"estimate"]*k,o["co"].loc[nm,"se"]*k
            p=o["co"].loc[nm,"p"] if kind=="main" else o["LRT"][t]
            y=i+(j-1)*0.26
            a.errorbar(e,y,xerr=1.96*s_,fmt="o",color=ACOL[cr],mfc=ACOL[cr] if p<0.05 else "white",
                       mew=1.2,ms=6,capsize=2,zorder=3)
        if i<len(terms)-1: a.axhline(i+0.5,color="0.93",lw=0.8)
    a.set_yticks(range(len(terms)))
    a.set_yticklabels([LAB[t]+(" × temp." if kind=="inter" else "") for t in terms],fontsize=8.5)
    a.set_ylim(len(terms)-0.5,-0.5)
    a.set_xlabel(("% fitness per carried variant\nat an average-temperature garden" if kind=="main"
                  else "change in % per carried variant\nper degC of garden temperature"),fontsize=8)
h=[plt.Line2D([],[],color=ACOL[cr],marker="o",ls="none",ms=6,label=f"floor {lab}") for cr,lab in ARMS]
axs[0].legend(handles=h,fontsize=7.5,loc="lower left",handlelength=1.0)
save(fig,"callrate_pooled",nb=True); plt.show()
for kind,terms,hdr in (("main",BURD,"BURDEN MAIN EFFECTS, % fitness per carried variant"),
                       ("inter",SVT,"INTERACTIONS, % per carried variant per degC (LRT p)")):
    print(f"\n{hdr}\n")
    rows=[]
    for t in terms:
        r={"term":LAB[t]}
        for cr,lab in ARMS:
            o=A[cr]; nm=t if kind=="main" else f"{t}:bio1c"; k=o["pv"].get(t,1.0)
            p=o["co"].loc[nm,"p"] if kind=="main" else o["LRT"][t]
            r[lab]=f"{o['co'].loc[nm,'estimate']*k:+.4f} (p {p:.3g})"
        rows.append(r)
    print(pd.DataFrame(rows).to_string(index=False))
print("\n\nPER SD OF BURDEN -- the model's own scale, no per-variant conversion\n")
rows=[]
for t in BURD:
    r={"term":LAB[t]}
    for cr,lab in ARMS:
        o=A[cr]; r[lab]=f"{o['co'].loc[t,'estimate']:+.4f} +- {o['co'].loc[t,'se']:.4f}"
    rows.append(r)
print(pd.DataFrame(rows).to_string(index=False))
_se={lab:A[cr]["co"].loc["sv_CDS","se"] for cr,lab in ARMS}; _es={lab:A[cr]["co"].loc["sv_CDS","estimate"] for cr,lab in ARMS}
print("\n  coding SV burden across floors: "+";  ".join(f"{l.split()[0]}: {_es[l]:+.3f} +- {_se[l]:.3f}" for l in _se))
print("  (estimate and SE per SD; whether a move is in the estimate or in the precision is read from these numbers)")
print("\n\nCODING vs EVERYTHING ELSE (cds2 parameterisation)\n")
rows=[]
for t in ["sv_CDS","sv_nonCDS"]:
    r={"term":t}
    for cr,lab in ARMS:
        o=C2[cr]; r[lab]=f"{o['co'].loc[t,'estimate']*o['pv'][t]:+.4f} (p {o['co'].loc[t,'p']:.3g})"
    rows.append(r)
for t in ["sv_CDS","sv_nonCDS"]:
    r={"term":t+" x temp."}
    for cr,lab in ARMS:
        o=C2[cr]; r[lab]=f"{o['co'].loc[t+':bio1c','estimate']*o['pv'][t]:+.5f} (p {o['LRT'][t]:.3g})"
    rows.append(r)
print(pd.DataFrame(rows).to_string(index=False))
"""

md_tier = """## 4 · The decisive test — both tiers in one model

Relaxing the floor could attenuate the estimate two ways, and they have opposite meanings:

- the newly admitted events are **noise**, diluting a real signal (the reported result stands), or
- the reported result was **specific to a subset** that relaxation dissolves (it does not stand).

Pooled fits cannot tell these apart. This one can. The coding burden is split at the 0.9 boundary into
**highcall** (genotyped in ≥ 208/231 founders — exactly the set the reported model uses) and **lowcall**
(116–207 founders — what relaxation newly admits), and **both enter the same model**, alongside every
usual covariate.

The reported effect survives on its own events (−0.99 %/variant, p = 0.031), and the newly admitted events carry
none (+0.37 %/variant, p = 0.17). The two tiers differ (p = 0.016). So relaxing the floor dilutes the signal with events
that do not carry it."""

code_tier = r"""
ST=f"{BASE}{PS}_refid_freqCDSlowcallhighcall{MS}{IS}{MT}"
TC=pd.read_csv(f"{PA}/coef_M2p_reml{ST}.csv").set_index("term")
TV=pd.read_csv(f"{PA}/vcov_M2p_reml{ST}.csv",index_col=0)
TS=pd.read_csv(f"{PA}/pooled_rate_scale_x_obio1cobio1cbio1c{PS}_freqCDSlowcallhighcall{MS}{MT}.csv").set_index("context")
TPV={f"sv_{c}":100/(TS.loc[c,"sd_rate"]*TS.loc[c,"med_called"]) for c in TS.index}
tg=lambda n: pd.read_csv(f"{PA}/loglik_{n}{ST}.csv").logLik[0]
TLRT={t: stats.chi2.sf(2*(tg("M2p_ml")-tg(f"M2p_ml_drop_{t}")),1)
      for t in [i.split(":")[0] for i in TC.index if i.endswith(":bio1c") and i.startswith("sv_")]}
HI,LO="sv_CDS_highcall","sv_CDS_lowcall"
TLAB={HI:"coding, highcall\n(the 0.9 set)",LO:"coding, lowcall\n(newly admitted)"}
TCOL={HI:"#4A3B6B",LO:"#C46A10"}
fig,axs=plt.subplots(1,3,figsize=(13.6,3.2),gridspec_kw=dict(width_ratios=[1,1,1.05],wspace=0.95))
a=axs[0]; style(a); panel(a,"a",x=-0.42); a.axvline(0,color="0.35",lw=1,ls="--")
for i,t in enumerate([HI,LO]):
    k=TPV[t]; e,s_=TC.loc[t,"estimate"]*k,TC.loc[t,"se"]*k; p=TC.loc[t,"p"]
    a.errorbar(e,i,xerr=1.96*s_,fmt="o",color=TCOL[t],mfc=TCOL[t] if p<0.05 else "white",
               mew=1.3,ms=8,capsize=2.5,zorder=3)
    a.annotate(f"p = {p:.3g}",xy=(1.03,i),xycoords=("axes fraction","data"),ha="left",va="center",
               fontsize=7,color="0.35",annotation_clip=False)
a.axvline(A[MT]["co"].loc["sv_CDS","estimate"]*A[MT]["pv"]["sv_CDS"],color="0.45",lw=1.2,ls=":",zorder=2)
a.set_yticks([0,1]); a.set_yticklabels([TLAB[HI],TLAB[LO]],fontsize=8); a.set_ylim(1.5,-0.5)
a.set_xlabel("% fitness per carried variant  (95% CI)\ndotted line = the reported pooled estimate",fontsize=7.5)
a=axs[1]; style(a); panel(a,"b",x=-0.42); a.axvline(0,color="0.35",lw=1,ls="--")
for i,t in enumerate([HI,LO]):
    k=TPV[t]; e,s_=TC.loc[f"{t}:bio1c","estimate"]*k,TC.loc[f"{t}:bio1c","se"]*k
    a.errorbar(e,i,xerr=1.96*s_,fmt="o",color=TCOL[t],mfc=TCOL[t] if TLRT[t]<0.05 else "white",
               mew=1.3,ms=8,capsize=2.5,zorder=3)
    a.annotate(f"LRT p = {TLRT[t]:.3g}",xy=(1.03,i),xycoords=("axes fraction","data"),ha="left",
               va="center",fontsize=7,color="0.35",annotation_clip=False)
a.set_yticks([0,1]); a.set_yticklabels([TLAB[HI],TLAB[LO]],fontsize=8); a.set_ylim(1.5,-0.5)
a.set_xlabel("change in % per carried variant\nper degC of garden temperature",fontsize=7.5)
BT=pd.read_csv(f"{G}/founder_burden_event_callrate{MT}.csv",dtype={"founder":str}).set_index("founder")
RT={t:(BT[f"ins_CDS_{t}"]+BT[f"del_CDS_{t}"])/(1 if MODE=="count" else (BT[f"called_ins_CDS_{t}"]+BT[f"called_del_CDS_{t}"]))
    for t in ("highcall","lowcall")}                      # each tier's burden as the model enters it
fo2=RT["highcall"].index; tc=TECH.loc[fo2].to_numpy(float); cr_=BT.loc[fo2,"callrate_sv"].to_numpy(float)
a=axs[2]; style(a); panel(a,"c",x=-0.30); a.axvline(0,color="0.35",lw=1,ls="--")
labs=[]
for i,(tier,key) in enumerate([("highcall",HI),("lowcall",LO)]):
    v=RT[tier].loc[fo2].to_numpy(float)
    for j,(x,nm) in enumerate(((tc,"assembly route"),(cr_,"founder call rate"))):
        y=i*2+j
        a.barh(y,np.corrcoef(v,x)[0,1],height=0.62,color=TCOL[key],alpha=1.0 if j==0 else 0.5,lw=0)
        labs.append(f"{tier} ~ {nm}")
a.set_yticks(range(4)); a.set_yticklabels(labs,fontsize=7.5); a.set_ylim(3.5,-0.5)
a.set_xlabel("correlation across founders",fontsize=8)
save(fig,"callrate_tiers",nb=True); plt.show()
print("BOTH CALL-RATE TIERS IN ONE MODEL -- the coding burden\n")
print(pd.DataFrame([{"tier":("highcall (the 0.9 set)" if t==HI else "lowcall (newly admitted)"),
    "per SD":f"{TC.loc[t,'estimate']:+.4f} +- {TC.loc[t,'se']:.4f}",
    "%/carried variant":f"{TC.loc[t,'estimate']*TPV[t]:+.4f}",
    "events called":f"{int(TS.loc[t[3:],'med_called']):,}",
    "Wald p":f"{TC.loc[t,'p']:.4g}",
    "x temp. LRT p":f"{TLRT[t]:.4g}"} for t in (HI,LO)]).to_string(index=False))
d=TC.loc[HI,"estimate"]-TC.loc[LO,"estimate"]
v=TV.loc[HI,HI]+TV.loc[LO,LO]-2*TV.loc[HI,LO]; z=d/np.sqrt(v)
print(f"\n  CONTRAST highcall vs lowcall (per SD): {d:+.4f} +- {np.sqrt(v):.4f}   "
      f"z = {z:+.2f}   p = {2*stats.norm.sf(abs(z)):.4g}")
rep=A[MT]["co"].loc["sv_CDS","estimate"]
print(f"  highcall here {TC.loc[HI,'estimate']:+.4f} vs the reported pooled 0.9 fit {rep:+.4f}  "
      f"-- the reported effect is unchanged by admitting the lowcall events beside it")
print(f"\n  correlation between the two tier burdens across founders: "
      f"r = {np.corrcoef(RT['highcall'].loc[fo2],RT['lowcall'].loc[fo2])[0,1]:+.3f}")
print("\n  what each tier tracks (correlation across founders):")
for tier in ("highcall","lowcall"):
    v=RT[tier].loc[fo2].to_numpy(float)
    print(f"    {tier:9s} assembly route {np.corrcoef(v,tc)[0,1]:+.3f}   "
          f"founder SV call rate {np.corrcoef(v,cr_)[0,1]:+.3f}")
if MODE=="rate":
    print("\n  NOTE ON COMPARABILITY. A founder's burden RATE is carried/called over the events it is")
    print("  genotyped at. In the highcall tier nearly every founder is called at nearly every event, so")
    print("  the rate means the same thing for everyone. In the lowcall tier each founder's rate is taken")
    print("  over a DIFFERENT, founder-specific subset of events -- which is what a call-rate filter exists")
    print("  to prevent, and why the two tiers are not interchangeable measurements.")
else:
    print("\n  NOTE ON COMPARABILITY (count burdens). A count has no denominator: in the lowcall tier a founder")
    print("  genotyped at fewer events can carry fewer minor alleles simply because fewer of its events were")
    print("  called, so the lowcall count tracks call rate and assembly route (the correlations above).")
"""

md_what = """## 5 · So what *are* the low-call coding events?

If well-genotyped coding SVs are deleterious and poorly-genotyped ones are not, the obvious suspicion is
that the two groups are different *kinds of variant* — that the low-call set is really TEs, or
pericentromeric junk, or huge rearrangements. They do differ, on two axes at once:

| | highcall | lowcall |
|---|---|---|
| events | 1,312 | 2,487 |
| median size | 212 bp | 627 bp |
| ≥ 2 kb | 18.5 % | 28.8 % |
| local gene density (median) | 268 /Mb | 246 /Mb |
| any TE family assigned | 29.0 % | 40.2 % |
| **TE class** (≥ 50 % TE, no gene) | **23.6 %** | **16.5 %** |

So it is **not** a "the low-call events are TEs" story: the low-call set has more TE fragments but fewer
TE-class events. Size and location differ, and each is tested below.

That makes both testable. Below, the coding burden is split **2 × 2** — call tier × gene density, and call
tier × size — with all four bins in one model each time. If either axis were the real variable, the
matching low-call bin would behave like the high-call events. The call-tier contrast (per SD) is significant within
gene-poor sequence (p = 0.024) and within small events (p = 0.036), borderline within gene-rich sequence (p = 0.053)
and not significant among events ≥ 500 bp (p = 0.20); neither axis changes the sign inside the high-call tier.

The four size × tier bins, % per carried variant:

| | well genotyped | poorly genotyped |
|---|---|---|
| **small (< 500 bp)** | −0.63 | +0.75 (p = 0.034) |
| **big (≥ 500 bp)** | −1.88 (p = 0.023) | −0.16 |

Among well-genotyped coding events the big ones are more costly per carried variant, the direction the independent
size strata of `sv_burden_model.ipynb` also show (−1.79% at ≥ 500 bp, p = 0.028), but the size contrast within the tier
is not significant (per variant p = 0.18). Among poorly-genotyped events the small ones lean positive. The pattern fits a
low-call measurement that is noise-dominated rather than one that measures variant effects, but it no longer makes the
case on its own.

⚠ Nothing here is removed for being large. The filter drops events it cannot genotype, and large events
are likelier to be un-genotypeable (79 % of coding events ≥ 2 kb fall below the 0.9 floor, against 54 % of
50–99 bp events), so they dominate the discarded set. The large events that survive the filter are the
most deleterious of all.

⚠ Both 2 × 2 fits report `singular = TRUE` — with four coding terms plus their garden slopes a variance
component collapses to zero. The fixed effects and their contrasts are still usable, but treat these as
tests of the contrast, not as a new reported parameterisation."""

code_what = r'''
# coding events of the two tiers, from the current catalog: located in CDS by their flanks, >= 2 carriers, called in
# >= 116 founders; highcall >= 208 (the reported 0.9 set), lowcall 116-207 -- the cut `_sv_burden_strata.py` uses.
# Local gene density = TAIR10 genes within +-500 kb, per Mb (STRATUM=tierdens's definition).
import sys as _sys; _sys.path.insert(0,os.path.abspath(f"{G}/../../.."))
import lib as _lib
ANN=CAT[(CAT.context=="CDS")&(CAT.n_carriers>=2)&(CAT.n_called>=116)].copy()
ANN["tier"]=np.where(ANN.n_called>=208,"highcall","lowcall")
_GST={c:np.sort(g.start.to_numpy()) for c,g in _lib.load_genes().groupby("chrom")}
ANN["gene_density"]=[(np.searchsorted(_GST[c],p+500_000)-np.searchsorted(_GST[c],p-500_000))/1.0 for c,p in zip(ANN.chrom,ANN.pos)]
def grid(tag,bins,labs,cut):
    S2=f"{BASE}{PS}_refid_freqCDS{tag}{MS}{IS}{MT}"
    co=pd.read_csv(f"{PA}/coef_M2p_reml{S2}.csv").set_index("term")
    V2=pd.read_csv(f"{PA}/vcov_M2p_reml{S2}.csv",index_col=0)
    s2=pd.read_csv(f"{PA}/pooled_rate_scale_x_obio1cobio1cbio1c{PS}_freqCDS{tag}{MS}{MT}.csv").set_index("context")
    pv2={f"sv_{c}":100/(s2.loc[c,"sd_rate"]*s2.loc[c,"med_called"]) for c in s2.index}
    return co,V2,pv2,bins,labs,cut
GD_=grid("hirichhipoorlorichlopoor",["sv_CDS_hi_rich","sv_CDS_hi_poor","sv_CDS_lo_rich","sv_CDS_lo_poor"],
         ["gene-rich","gene-poor"],"local gene density")
SZ_=grid("hismallhibiglosmalllobig",["sv_CDS_hi_small","sv_CDS_hi_big","sv_CDS_lo_small","sv_CDS_lo_big"],
         ["< 500 bp",">= 500 bp"],"event size")
TCOL2={"hi":"#4A3B6B","lo":"#C46A10"}
fig,axs=plt.subplots(1,3,figsize=(13.6,3.4),gridspec_kw=dict(width_ratios=[1,1,1],wspace=0.75))
for a,(co,V2,pv2,bins,labs,cut),pl in zip(axs[:2],(GD_,SZ_),"ab"):
    style(a); panel(a,pl,x=-0.36); a.axvline(0,color="0.35",lw=1,ls="--")
    yl=[]
    for i,t in enumerate(bins):
        k=pv2[t]; e,s_=co.loc[t,"estimate"]*k,co.loc[t,"se"]*k; p=co.loc[t,"p"]
        c=TCOL2["hi" if "_hi_" in t else "lo"]
        a.errorbar(e,i,xerr=1.96*s_,fmt="o",color=c,mfc=c if p<0.05 else "white",
                   mew=1.3,ms=7.5,capsize=2.5,zorder=3)
        a.annotate(f"p = {p:.2g}",xy=(1.03,i),xycoords=("axes fraction","data"),ha="left",
                   va="center",fontsize=6.8,color="0.35",annotation_clip=False)
        yl.append(("highcall" if "_hi_" in t else "lowcall")+"\n"+labs[i%2])
        if i<len(bins)-1: a.axhline(i+0.5,color="0.93",lw=0.8)
    a.axhline(1.5,color="0.6",lw=1.0,ls="--")
    a.set_yticks(range(len(bins))); a.set_yticklabels(yl,fontsize=7.5); a.set_ylim(len(bins)-0.5,-0.5)
    a.set_xlabel(f"% per carried variant  (95% CI)\nsplit by call tier x {cut}",fontsize=7.5)
a=axs[2]; style(a,axis="both"); panel(a,"c",x=-0.26)
BT2=pd.read_csv(f"{G}/founder_burden_event_callrate{MT}.csv",dtype={"founder":str})
for t,c in (("highcall","#4A3B6B"),("lowcall","#C46A10")):
    cal=(BT2[f"called_ins_CDS_{t}"]+BT2[f"called_del_CDS_{t}"]).astype(float)
    a.hist(cal/cal.max(),bins=34,histtype="step",lw=1.7,color=c,
           label=f"{t}  (CV {cal.std()/cal.mean():.3f})")
a.set_xlabel("coding events a founder is genotyped at\n(as a fraction of the maximum)",fontsize=8)
a.set_ylabel("founders",fontsize=8.5); a.legend(fontsize=7.5,loc="upper left")
save(fig,"callrate_what_are_they",nb=True); plt.show()
print("WHAT DIFFERS BETWEEN THE TIERS (coding events, >= 2 carriers)\n")
rows=[]
for t,g in ANN.groupby("tier"):
    rows.append({"tier":t,"events":f"{len(g):,}","median size":f"{g.size_bp.median():,.0f} bp",
                 ">= 2 kb":f"{100*(g.size_bp>=2000).mean():.1f}%",
                 "TE family":f"{100*g.top_family.notna().mean():.1f}%",
                 "TE class":f"{100*(g.cls=='TE').mean():.1f}%",
                 "median gene density":f"{g.gene_density.median():.0f}/Mb",
                 "median MAC":f"{np.minimum(g.n_carriers,g.n_called-g.n_carriers).median():.0f}"})   # minor-allele count
print(pd.DataFrame(rows).to_string(index=False))
for nm,(co,V2,pv2,bins,labs,cut) in (("GENE DENSITY",GD_),("EVENT SIZE",SZ_)):
    print(f"\n\n2x2: CALL TIER x {nm}\n")
    print(pd.DataFrame([{"bin":t.replace("sv_CDS_",""),
        "per SD":f"{co.loc[t,'estimate']:+.4f} +- {co.loc[t,'se']:.4f}",
        "%/variant":f"{co.loc[t,'estimate']*pv2[t]:+.4f}",
        "p":f"{co.loc[t,'p']:.4g}"} for t in bins]).to_string(index=False))
    def cc(a_,b_):
        d=co.loc[a_,"estimate"]-co.loc[b_,"estimate"]
        v=V2.loc[a_,a_]+V2.loc[b_,b_]-2*V2.loc[a_,b_]; z=d/np.sqrt(v)
        return f"{d:+.4f} +- {np.sqrt(v):.4f}   z {z:+6.2f}   p {2*stats.norm.sf(abs(z)):.4g}"
    def cv(a_,b_):
        ka,kb=pv2[a_],pv2[b_]
        d=co.loc[a_,"estimate"]*ka-co.loc[b_,"estimate"]*kb
        v=V2.loc[a_,a_]*ka**2+V2.loc[b_,b_]*kb**2-2*V2.loc[a_,b_]*ka*kb; z=d/np.sqrt(v)
        return f"{d:+.4f} +- {np.sqrt(v):.4f}   z {z:+6.2f}   p {2*stats.norm.sf(abs(z)):.4g}"
    print("  contrasts (per SD):")
    print(f"    call tier, within {labs[0]:10s} {cc(bins[0],bins[2])}")
    print(f"    call tier, within {labs[1]:10s} {cc(bins[1],bins[3])}")
    print(f"    {cut}, within highcall        {cc(bins[0],bins[1])}")
    print(f"    {cut}, within lowcall         {cc(bins[2],bins[3])}")
    print("  contrasts (per CARRIED VARIANT -- the biological scale):")
    print(f"    {cut}, within highcall        {cv(bins[1],bins[0])}   (second minus first)")
    print(f"    {cut}, within lowcall         {cv(bins[3],bins[2])}   (second minus first)")
print("\n\nTHE DENOMINATOR (why 'carried/called' is not the same measurement in the two tiers)\n" if MODE=="rate" else
      "\n\nEVENTS CALLED PER FOUNDER in each tier (a count burden is not divided by these; they show how much of a\n"
      "lowcall count is set by how many events a founder was genotyped at)\n")
for t in ("highcall","lowcall"):
    cal=(BT2[f"called_ins_CDS_{t}"]+BT2[f"called_del_CDS_{t}"]).astype(float)
    car=(BT2[f"ins_CDS_{t}"]+BT2[f"del_CDS_{t}"]).astype(float)
    print(f"  {t:9s} events called per founder: median {cal.median():6.0f}  "
          f"range {cal.min():.0f}-{cal.max():.0f}  CV {cal.std()/cal.mean():.3f}   "
          f"corr(called, carried) r = {np.corrcoef(cal,car)[0,1]:+.3f}")
'''
md_count = """## 6 · Dropping the denominator — burden as a raw count

§5 located the problem in the denominator: below the 0.9 floor, how many events a founder is genotyped at
varies 2.5-fold and correlates with how many they carry at r = 0.88. So the obvious thing to try is to
**stop dividing** — fit the raw carried count, z-scored, instead of carried/called.

On the model's own scale the count-mode coding coefficient is **more stable across the three floors**
(−0.19 / −0.15 / −0.14 per SD) than the rate-mode one, which shrinks (−0.16 / −0.06 / −0.04). And the two
normalisations **agree at the 0.9 floor** (−0.96 vs −0.90 %/variant, p = 0.034 vs 0.050) — which is the check that matters,
because that is exactly where the denominator is nearly constant across founders (CV 0.037) and so cannot
be doing any harm. They diverge only where the denominator starts varying.

⚠ **The count-mode interaction p-values are partly an artifact — see the boundary table in the output.**
In count mode the garden random slope for the coding burden collapses to exactly zero, which makes the
fixed interaction's standard error anti-conservative (the fit then asserts one identical slope across all
31 gardens). The coding × temperature p-values at the 0.7 and 0.5 floors (0.001, 0.002) sit in that situation and
should not be believed. Promoter × temperature at the 0.9 floor does not — its slope variance is unchanged
and the estimate itself grows — so that one is a real change.

⚠ **This is not a free lunch, and the count is not simply the better variable.** Dropping the denominator
also drops the correction for how much of the genome a founder can be genotyped in — a founder callable at
more events will carry more, for no biological reason. The last two columns therefore put `callrate_sv`
back as an explicit covariate. The count-mode coding effect at relaxed floors is **not significant** either way
(p = 0.20 / 0.25; with call rate 0.21 / 0.23).

**What this does and does not establish.** It does not rescue significance at a relaxed floor, and the near-identical
results at the 0.9 floor (p 0.034 vs 0.050) are one measurement, not two lines of evidence. What it does show is that
much of the §3 shrinkage is a property of the *rate normalisation* at relaxed floors: under a measure whose denominator
does not vary per founder, the point estimate moves much less."""

code_count = r'''
EXR="obio1c + obio1c:bio1c"; EXC=EXR+" + callrate_sv"
def carm(ex,mode,cr):
    exs="_x_"+"".join(ch for ch in ex if ch.isalnum()); cm="_count" if mode=="count" else ""
    S=f"{exs}_re0obio1cgarden_refid{cm}{cr}"
    co=pd.read_csv(f"{PA}/coef_M2p_reml{S}.csv").set_index("term")
    s_=pd.read_csv(f"{PA}/pooled_rate_scale{exs}{cm}{cr}.csv").set_index("context")
    pv={f"sv_{c}":100/(s_.loc[c,"sd_rate"]*s_.loc[c,"med_called"]) for c in s_.index}; pv["snp_CDS"]=1.0
    g=lambda n: pd.read_csv(f"{PA}/loglik_{n}{S}.csv").logLik[0]
    return co,pv,{t: stats.chi2.sf(2*(g("M2p_ml")-g(f"M2p_ml_drop_{t}")),1) for t in SVT}
CC=[("rate",EXR,MT,"rate 0.9"),("rate",EXR,"_cr70"+MT,"rate 0.7"),("rate",EXR,"_cr50"+MT,"rate 0.5"),
    ("count",EXR,MT,"count 0.9"),("count",EXR,"_cr70"+MT,"count 0.7"),("count",EXR,"_cr50"+MT,"count 0.5"),
    ("count",EXC,"_cr70"+MT,"count 0.7\n+callrate"),("count",EXC,"_cr50"+MT,"count 0.5\n+callrate")]
AA={lab:carm(ex,m,cr) for m,ex,cr,lab in CC}
MC={"rate":"#4A3B6B","count":"#C46A10","countc":"#8C6D1F"}
fig,axs=plt.subplots(1,2,figsize=(12.6,3.8),gridspec_kw=dict(width_ratios=[1,1],wspace=0.42))
for a,scale,pl in zip(axs,("SD","variant"),"ab"):
    style(a,axis="both"); panel(a,pl,x=-0.12); a.axhline(0,color="0.35",lw=1,ls="--")
    for i,(m,ex,cr,lab) in enumerate(CC):
        co,pv,_=AA[lab]; k=pv["sv_CDS"] if scale=="variant" else 1.0
        e,s2=co.loc["sv_CDS","estimate"]*k,co.loc["sv_CDS","se"]*k; p=co.loc["sv_CDS","p"]
        c=MC["countc" if "callrate" in lab else m]
        a.errorbar(i,e,yerr=1.96*s2,fmt="o",color=c,mfc=c if p<0.05 else "white",
                   mew=1.3,ms=7.5,capsize=2.5,zorder=3)
        a.annotate(f"{p:.2g}",xy=(i,e),xytext=(0,-13 if e<0 else 11),textcoords="offset points",
                   ha="center",fontsize=6.5,color="0.35")
    a.axvline(2.5,color="0.85",lw=0.9); a.axvline(5.5,color="0.85",lw=0.9)
    a.set_xticks(range(len(CC))); a.set_xticklabels([l for _,_,_,l in CC],fontsize=6.8,rotation=30,ha="right")
    a.set_ylabel(("coding effect per SD of burden" if scale=="SD"
                  else "coding effect, % per carried variant"),fontsize=8.5)
save(fig,"callrate_count_mode",nb=True); plt.show()
print("sv_CDS UNDER EACH NORMALISATION AND FLOOR\n")
print(pd.DataFrame([{"arm":l.replace("\n"," "),
    "per SD":f"{AA[l][0].loc['sv_CDS','estimate']:+.4f} +- {AA[l][0].loc['sv_CDS','se']:.4f}",
    "%/variant":f"{AA[l][0].loc['sv_CDS','estimate']*AA[l][1]['sv_CDS']:+.4f}",
    "Wald p":f"{AA[l][0].loc['sv_CDS','p']:.4g}",
    "x temp LRT p":f"{AA[l][2]['sv_CDS']:.3g}"} for _,_,_,l in CC]).to_string(index=False))
print("\nALL BURDENS, %/carried variant (p)\n")
print(pd.DataFrame([{"term":t,**{l.replace(chr(10)," "):f"{AA[l][0].loc[t,'estimate']*AA[l][1].get(t,1.0):+.3f} ({AA[l][0].loc[t,'p']:.2g})"
                     for _,_,_,l in CC}} for t in BURD]).to_string(index=False))
print("\n  The rate and count agree at the 0.9 floor, where the denominator is nearly constant")
print("  across founders, and diverge only once it starts varying -- which is the point.")

# --- the interaction terms, same eight arms, classic forest ---
fig,axs=plt.subplots(1,len(SVT),figsize=(4.6*len(SVT),3.9),gridspec_kw=dict(wspace=1.05))
for a,T in zip(np.atleast_1d(axs),SVT):
    style(a); a.axvline(0,color="0.35",lw=1,ls="--")
    for i,(m,ex,cr,lab) in enumerate(CC):
        co,pv,lrt=AA[lab]; k=pv[T]
        e,s2=co.loc[f"{T}:bio1c","estimate"]*k,co.loc[f"{T}:bio1c","se"]*k
        c=MC["countc" if "callrate" in lab else m]
        a.errorbar(e,i,xerr=1.96*s2,fmt="o",color=c,mfc=c if lrt[T]<0.05 else "white",
                   mew=1.3,ms=7,capsize=2.5,zorder=3)
        a.annotate(f"{lrt[T]:.2g}",xy=(1.03,i),xycoords=("axes fraction","data"),ha="left",
                   va="center",fontsize=6.6,color="0.35",annotation_clip=False)
        if i<len(CC)-1: a.axhline(i+0.5,color="0.93",lw=0.8)
    for b_ in (2.5,5.5): a.axhline(b_,color="0.6",lw=1.0,ls="--")
    a.set_yticks(range(len(CC)))
    a.set_yticklabels([l.replace("\n"," ") for _,_,_,l in CC],fontsize=7.2)
    a.set_ylim(len(CC)-0.5,-0.5)
    a.annotate(LAB[T]+" x temperature",xy=(0.0,1.06),xycoords="axes fraction",fontsize=8.5,color="0.2")
    a.set_xlabel("% per carried variant per degC\n(95% CI; label = LRT p)",fontsize=7.5)
save(fig,"callrate_count_interactions",nb=True); plt.show()
print("\nINTERACTIONS ACROSS NORMALISATION AND FLOOR -- %/carried variant/degC (LRT p)\n")
print(pd.DataFrame([{"term":t+":bio1c",**{l.replace(chr(10)," "):
    f"{AA[l][0].loc[t+':bio1c','estimate']*AA[l][1][t]:+.4f} ({AA[l][2][t]:.2g})"
    for _,_,_,l in CC}} for t in SVT]).to_string(index=False))
print("\n  WHY THE TWO NORMALISATIONS DIVERGE, AND WHY SOME OF IT IS NOT TRUSTWORTHY\n")
zz2=lambda v:(v-v.mean())/v.std(ddof=1)
tech2=LONG.drop_duplicates("founder").set_index("founder").cactus
B9=pd.read_csv(f"{G}/founder_burden_event{MT}.csv",dtype={"founder":str}).set_index("founder")
tc2=tech2.loc[B9.index].to_numpy(float)
print("  At the 0.9 floor the rate and the count are nearly the same variable -- but the sliver")
print("  where they differ is assembly route, not noise:\n")
print(f"    {'context':12s} {'r(z_rate,z_count)':>18s} {'r(called, cactus)':>19s} {'r(difference, cactus)':>23s}")
for c in ["CDS","TE","promoter","intergenic"]:
    car=(B9[f"ins_all_{c}_all"]+B9[f"del_all_{c}_all"]).astype(float)
    cal=(B9[f"called_ins_all_{c}_all"]+B9[f"called_del_all_{c}_all"]).astype(float)
    zr,zc=zz2(car/cal),zz2(car); d=zc-zr
    print(f"    {c:12s} {np.corrcoef(zr,zc)[0,1]:18.4f} {np.corrcoef(cal,tc2)[0,1]:19.3f}"
          f" {np.corrcoef(d,tc2)[0,1]:+23.3f}")
print("\n  So dividing by `called` removes a technology-linked component. The interactions carry")
print("  little signal and are near-orthogonal to the main effects, so a systematic few-percent")
print("  shift in the predictor moves them far more than it moves the main effects.\n")
print("\n  BOUNDARY WARNING -- read before using any count-mode interaction p-value:\n")
print(f"    {'arm':14s} {'term':20s} {'z':>7s} {'Wald p':>11s} {'LRT p':>11s} {'garden slope var':>18s}")
for m,ex,cr,lab in CC:
    if "callrate" in lab: continue
    exs="_x_"+"".join(ch for ch in ex if ch.isalnum()); cm="_count" if m=="count" else ""
    S3=f"{exs}_re0obio1cgarden_refid{cm}{cr}"
    co3=pd.read_csv(f"{PA}/coef_M2p_reml{S3}.csv").set_index("term")
    v3=pd.read_csv(f"{PA}/varcomp_M2p_reml{S3}.csv")
    vg={str(r.var1): r.vcov for r in v3.itertuples() if str(r.grp).startswith("garden")}
    for t in SVT:
        z3=co3.loc[f"{t}:bio1c","estimate"]/co3.loc[f"{t}:bio1c","se"]
        flag=" <-- AT BOUNDARY" if vg.get(t,1)<1e-6 else ""
        print(f"    {lab:14s} {t+':bio1c':20s} {z3:7.2f} {2*stats.norm.sf(abs(z3)):11.4g}"
              f" {AA[lab][2][t]:11.4g} {vg.get(t,float('nan')):18.6f}{flag}")
print("\n  Wald and LRT agree everywhere, so the TEST is fine. The problem is the model: where a")
print("  garden random slope collapses to exactly zero, the fit asserts the burden effect is")
print("  identical in all 31 gardens, so the fixed interaction's SE stops carrying between-garden")
print("  uncertainty and is anti-conservative. Every row marked AT BOUNDARY above is that case and its p-value")
print("  should NOT be believed; a term whose slope variance stays away from zero in both normalisations is not affected.")
'''
md_tech = """## 7 · Why the two normalisations disagree — and a term the model is missing

At the 0.9 floor `z(rate)` and `z(count)` correlate at **0.991–0.997**, so how can swapping them move an interaction
p-value (e.g. reference TE × temperature 0.16 with the rate, 0.074 with the count)?

The answer is what the small differing variance *is*. The difference between the two predictors is the denominator, and
the denominator is not neutral: it correlates with assembly route (cactus) at +0.55 (CDS), +0.35 (TE), +0.52 (promoter)
and +0.47 (intergenic) — printed under §6.

Founder call rate is itself correlated with origin climate (r = −0.225, p = 5.7e-04) and with assembly
route (r = +0.704). So the count carries a technology-and-origin component that the rate divides out. A
burden × garden-temperature term built on a contaminated predictor can pick up
*technology × temperature* or *origin climate × temperature* instead — and the interactions carry little
signal and are near-orthogonal to the main effects, which is why a few percent of shifted variance moves
them so much more than it moves the main effects.

**Testing that turned up a real omission — one we decided not to act on, for reasons below.** The model
fits `obio1c:bio1c` but has **no `cactus:bio1c`** —
it assumes assembly route has the same effect in every garden. It does not: fitted explicitly,
**`cactus:bio1c` = −0.019 ± 0.009, p = 0.043**. Since assembly route correlates with the burdens at 0.45–0.70, leaving
it out lets the burden × temperature terms absorb it.

Adding it changes the burden interactions of this (sv6) model (LRT p):

| interaction (rate, 0.9 floor) | without `cactus:bio1c` | with it |
|---|---|---|
| coding × temp | 0.0105 | **0.0055** |
| reference TE × temp | 0.16 | 0.76 |
| promoter × temp | 0.00017 | 0.00016 |

It strengthens the coding interaction, leaves the promoter one unchanged and removes what little the reference-TE one
had. It does **not** fully reconcile rate with count. So the missing interaction is a separate problem the rate/count
comparison happened to expose, not the explanation for the divergence.

### Decision: `cactus:bio1c` is NOT added to the main model

It is significant, and it would make every headline interaction look better. It is still not going in.

**It is not origin-climate biology.** `cactus` is near-orthogonal to founder origin climate — r = −0.078,
p = 0.24; mean origin bio1 9.13 °C for cactus founders against 9.82 °C for short-read, Welch p = 0.28. The
"warmer origins carry more SVs" relationship is `obio1c`, and its temperature interaction `obio1c:bio1c`
is already fitted. What `cactus` tracks is detection: r = +0.704 with founder SV call rate, and cactus
founders are genotyped at only 5 % more events (18,313 vs 17,469) while being called as carriers of 41 %
more minor alleles (1,644 vs 1,166 passing events per founder; 28 % more non-Col-0 alleles, 2,354 vs 1,840). Having your own assembly makes you likelier to be called a carrier.

**And it cannot be a biological effect in its own right.** How a founder was *sequenced* cannot change how
it performs across garden temperatures — the sequencing postdates the plants. So a nonzero `cactus:bio1c`
is either absorbing a real burden × temperature effect through collinearity (`cactus` correlates with the
burdens at 0.45–0.70), or standing in for something unmeasured about which accessions were chosen for
assembly. The latter is live: **`cactus` explains 21 % of the variance in the top 10 kinship PCs**, so the
80 assembled accessions are a non-random genetic subset.

With r = 0.65 between `cactus` and the burdens, `cactus:bio1c` and `sv_X:bio1c` compete for the same
variance, and that they *mutually* strengthen when both are fitted is a suppression signature rather than
evidence that both are real. Adding an uninterpretable term that improves the headline is a bad trade.

**What this does mean.** The interaction p-values of this model (coding × temp 0.0105, TE 0.16, promoter 0.00017)
are conditional on a model that assumes assembly route has the same effect in every garden, and that
assumption is measurably false. Treat them as approximate, and if the burden × temperature interactions
become central to a claim, this needs resolving properly — most likely by a design that breaks the
cactus/burden correlation rather than by adding the term. The 80-founder cactus-only panel does that by
construction, at the cost of n.

`callrate_sv:bio1c` is not significant (−0.032 ± 0.024, p = 0.17) and changes nothing."""

code_tech = r'''
E0="obio1c + obio1c:bio1c"; EC=E0+" + cactus:bio1c"; EK=E0+" + callrate_sv + callrate_sv:bio1c"
def tarm(ex,mode):
    exs="_x_"+"".join(ch for ch in ex if ch.isalnum()); cm="_count" if mode=="count" else ""
    S=f"{exs}_re0obio1cgarden_refid{cm}{MT}"
    co=pd.read_csv(f"{PA}/coef_M2p_reml{S}.csv").set_index("term")
    sc=pd.read_csv(f"{PA}/pooled_rate_scale{exs}{cm}{MT}.csv").set_index("context")
    pv={f"sv_{c}":100/(sc.loc[c,"sd_rate"]*sc.loc[c,"med_called"]) for c in sc.index}
    g=lambda n: pd.read_csv(f"{PA}/loglik_{n}{S}.csv").logLik[0]
    v=pd.read_csv(f"{PA}/varcomp_M2p_reml{S}.csv")
    vg={str(r.var1): r.vcov for r in v.itertuples() if str(r.grp).startswith("garden")}
    return co,pv,{t: stats.chi2.sf(2*(g("M2p_ml")-g(f"M2p_ml_drop_{t}")),1) for t in SVT},vg
TA=[(E0,"rate","rate, as reported"),(EC,"rate","rate + cactus:bio1c"),
    (EK,"rate","rate + callrate:bio1c"),(E0,"count","count, base"),
    (EC,"count","count + cactus:bio1c"),(EK,"count","count + callrate:bio1c")]
TT={lab:tarm(ex,m) for ex,m,lab in TA}
fig,axs=plt.subplots(1,len(SVT),figsize=(4.7*len(SVT),3.4),gridspec_kw=dict(wspace=1.05))
for a,T in zip(np.atleast_1d(axs),SVT):
    style(a); a.axvline(0,color="0.35",lw=1,ls="--")
    for i,(ex,m,lab) in enumerate(TA):
        co,pv,lrt,vg=TT[lab]; k=pv[T]
        e,s2=co.loc[f"{T}:bio1c","estimate"]*k,co.loc[f"{T}:bio1c","se"]*k
        c=MC["count" if m=="count" else "rate"]
        a.errorbar(e,i,xerr=1.96*s2,fmt="o",color=c,mfc=c if lrt[T]<0.05 else "white",
                   mew=1.3,ms=7,capsize=2.5,zorder=3)
        a.annotate(f"{lrt[T]:.2g}"+("  *" if vg.get(T,1)<1e-6 else ""),
                   xy=(1.03,i),xycoords=("axes fraction","data"),ha="left",va="center",
                   fontsize=6.6,color="0.35",annotation_clip=False)
        if i<len(TA)-1: a.axhline(i+0.5,color="0.93",lw=0.8)
    a.axhline(2.5,color="0.6",lw=1.0,ls="--")
    a.set_yticks(range(len(TA))); a.set_yticklabels([l for _,_,l in TA],fontsize=7.2)
    a.set_ylim(len(TA)-0.5,-0.5)
    a.annotate(LAB[T]+" x temperature",xy=(0.0,1.06),xycoords="axes fraction",fontsize=8.5,color="0.2")
    a.set_xlabel("% per carried variant per degC\n(95% CI; label = LRT p, * = slope at boundary)",fontsize=7.3)
save(fig,"callrate_missing_interaction",nb=True); plt.show()
print("INTERACTION LRT p -- adding the interactions the model does not currently fit\n")
print(f"  {'arm':24s}"+"".join(f"{t:>18s}" for t in SVT))
for ex,m,lab in TA:
    co,pv,lrt,vg=TT[lab]
    print(f"  {lab:24s}"+"".join(f"{lrt[t]:>15.3g}{'  *' if vg.get(t,1)<1e-6 else '   '}" for t in SVT))
print("\n   * = that garden random slope is at the boundary; its SE is anti-conservative\n")
print("\nTHE OMITTED TERMS, FITTED\n")
for ex,m,lab in TA:
    co=TT[lab][0]
    for t in co.index:
        if set(t.split(":"))=={"cactus","bio1c"} or set(t.split(":"))=={"callrate_sv","bio1c"}:
            print(f"  {lab:24s} {t:20s} {co.loc[t,'estimate']:+.5f} +- {co.loc[t,'se']:.5f}   "
                  f"p {co.loc[t,'p']:.4g}")
print("\n  cactus:bio1c is significant and the reported model does not fit it. Omitting a real")
print("  temperature-varying effect of a covariate that correlates with the burdens at 0.45-0.70")
print("  lets the burden x temperature terms absorb it -- which is why they all strengthen when")
print("  it is added. It is NOT, however, what makes rate and count disagree: they still do.")
'''
md_read = """## 8 · Reading it

Numbers from the 2026-10-09 rebuild (minor-allele burdens, flank location).

**The stringent filter is not propping up the result.** With both call-rate tiers in one model, the reported (high-call)
coding burden is unchanged by the events it excludes: −0.182 per SD (−0.99% per carried variant, p = 0.031) against
−0.165 in the pooled 0.9 fit, and its temperature interaction stays (LRT p = 0.012). The two tiers differ (contrast
p = 0.016).

**But the pooled relaxed-floor estimate is null, and that is a limitation to state.** Refit at a 0.7 or 0.5 floor without
splitting by tier, the coding main effect is −0.18% per variant (p = 0.43) and −0.12% (p = 0.59), with an essentially
unchanged standard error: the estimate moves, precision is not lost. The claim is therefore conditional on the call-rate
filter: *coding SVs that can be genotyped reliably across the panel carry a cost*, not *coding SVs carry a cost*.

**The newly admitted (low-call) coding events have no detectable effect** (+0.37% per variant, p = 0.17; no temperature
interaction, LRT p = 0.86). They are larger (median 627 vs 212 bp) and less TE-rich (16.5% vs 23.6% TE class), and
somewhat less correlated with assembly route than the high-call events (+0.32 vs +0.49), so "they are just a technology
artifact" is not supported as stated. The concrete methodological problem is the one in §4: below the filter each
founder's burden rate is computed over a different subset of events, so the rates are not comparable across founders.
That is enough to prefer the filtered estimate without claiming the unfiltered signal is spurious.

**What did and did not depend on the filter.** In the six-context model the coding × garden-temperature interaction holds
at every floor (LRT p = 0.011 / 0.038 / 0.034 at 0.9 / 0.7 / 0.5), and so does the promoter × temperature term
(p ≤ 0.003). In the two-term parameterisation (coding vs everything else) the coding interaction is not significant at
any floor (p = 0.054 / 0.084 / 0.14), while the non-coding positive main effect and its interaction persist at every
floor (p ≤ 0.007). The temperature-dependent coding cost is concentrated in TE-content coding SVs
(`sv_burden_cargo.ipynb`), which the pooled coding terms here dilute."""

md_methods = """## As run

Burdens rebuilt by `_sv_burden_build.py` with `SV_CALL_MIN` = 0.7 / 0.5 (`_submit_callrate.sh`), which
tags its outputs `_cr70` / `_cr50`. The kinship GRM is built from SNPs held at the 0.9 floor in every arm,
so relatedness is identical across them.

`_sv_burden_pooled_models.R` gained `CRTAG`, which selects the burden table and enters both the output
suffix and the per-variant scale filename, so the relaxed fits cannot overwrite the reported ones. Fits by
`_submit_callrate_fits.sh` (sv6 and cds2 at each floor).

Call-rate tiers built by `_sv_burden_strata.py` with the new `STRATUM=callrate`, run at `SV_CALL_MIN=0.5`
and `MIN_CAR=2`, cutting on the number of founders each event is genotyped in: `lowcall` 116–207,
`highcall` 208–231. The `highcall` bin recovers exactly the 18,418 events of the reported set. Fit by
`_submit_crtier_fit.sh`.

All burdens count each event's **minor allele** (`COUNT=minor`, `_submit_minor_build.sh`); the fits are tagged `_minor`
(`_submit_minor_refit.sh`, `_submit_refit_callrate.sh`). Text numbers are from the 2026-10-09 rebuild.

Built by `_build_sv_burden_callrate_nb.py`."""

# ---- COUNT-mode text (BURDEN_MODE=count; 2026-10-10 refit on 18,397 events). Numbers are the count notebook's printed
# outputs only. md_dist / md_stack describe the event catalog and are unchanged (their numbers are the same in both).
md_title_count = """# Does the coding-SV result survive a looser call-rate filter?

The reported model keeps only SV events genotyped in **≥ 90 %** of the 231 founders. That is a stringent
floor, and the question is whether the headline depends on it. This notebook refits **the reported model** — all six
genomic contexts, each with its own burden and garden-temperature interaction — on count burdens rebuilt at **0.7** and
**0.5** and reports what changes.

Numbers in this notebook's text are from the 2026-10-14 count refit (minor-allele counts; events called in ≥ 90 % of
founders with ≥ 2 minor-allele carriers at the reported floor). Until then this notebook fitted an older four-context
model (`sv6`: coding, reference TE, promoter, intergenic), in which UTR and intron SVs entered no burden.

**What happens.** Relaxing the floor more than doubles the callable event set (225 % of the reported set at 0.7), and the
pooled coding-SV main effect goes from −0.91 % per carried event (p = 0.049) to −0.28 (p = 0.19) at 0.7 and −0.25
(p = 0.24) at 0.5. On its face the result does not replicate. On the model's own scale the move is smaller than the
per-event numbers suggest (−0.180 → −0.158 → −0.142 per SD), and the standard error grows by about a third, so with
counts the loss is partly precision, not only a moving estimate (§3).

**Why that reading is incomplete.** The relaxed burden is not a noisier version of the same variable. §4 splits the
coding burden by call-rate tier and fits both tiers **simultaneously**: the events the reported model uses keep their
effect (−0.98 % per carried event, p = 0.036), while the newly admitted events have none (+0.22 %, p = 0.33). The two
differ (p = 0.043). Pooling them dilutes the effect.

**New with counts.** The newly admitted coding events do carry a **temperature interaction** (LRT p = 0.0007), and their
count follows founder SV call rate closely (r = +0.82). §4 explains why that looks like a technology signal, not biology.

**What is held fixed.** Only the SV burden table changes between arms. Fitness, the SNP coding burden,
every covariate, and the kinship GRM — which is built from SNPs held at the 0.9 floor in all three arms —
are identical, so the comparison isolates the SV filter.

```r
y ~ snp_CDS + sv_CDS + sv_UTR + sv_intron + sv_TE + sv_promoter + sv_intergenic + cactus
    + sv_ctx:bio1c   for each of the six contexts
    + obio1c + obio1c:bio1c
    + (1 | garden) + (1 | kin) + (0 + obio1c | garden)
    + (0 + sv_ctx | garden)   for each of the six contexts
```
"""

md_counts_count = """## 1 · What relaxing the floor lets in

How many SV events a typical founder is **genotyped at**, by genomic context, at each floor. With count burdens this
is no longer a denominator: it is the pool of events a founder *can* be counted as carrying. The filter controls which
events enter that pool, and a founder genotyped at more of them can be counted as carrying more.

At the reported floor a typical founder is genotyped at 17,744 events (1,262 coding); at 0.7 / 0.5 the total rises to
225 % / 235 % of that, and the coding pool to 3,165 / 3,214.

⚠ The cross-floor correlations printed under the figure ("how similar is the burden itself") are computed on
carried / called **rates** by the shared code, not on the counts this notebook fits."""

md_pooled_count = """## 3 · The model at each floor

Every fixed effect of the reported model, refit on each count table. **(a)** burden main effects (Wald p),
**(b)** the garden-temperature interactions (likelihood-ratio tested). Filled markers are p < 0.05, uncorrected.

The coding main effect is the one that loses significance: −0.91 % per carried event (p = 0.049) at 0.9, −0.28
(p = 0.19) and −0.25 (p = 0.24) at 0.7 / 0.5. `snp_CDS` — the matched SNP burden, which the filter never touched —
strengthens (−0.235 per SD, p = 0.14 → −0.311, p = 0.024 and −0.319, p = 0.022): with fewer reliably genotyped SVs in
the coding term, the SNP coding burden takes over part of what it carried. Reference-TE SVs stay positive and
significant at every floor (p = 0.0098 / 0.027 / 0.039). UTR, intron, promoter and intergenic main effects are null at
every floor.

⚠ **This is partly a loss of precision, not only a moving estimate.** Per SD of burden the coding coefficient goes
−0.180 ± 0.091 → −0.158 ± 0.121 → −0.142 ± 0.120: the estimate shrinks by about a fifth and the SE grows by about a
third. Most of the fall in % per carried event is the conversion: a relaxed count spans more events per SD, so the
per-SD → per-event factor drops from about 5.0 at 0.9 to about 1.8 at 0.7 and 0.5.

The interactions do **not** collapse; at the relaxed floors their LRT p-values get smaller. Coding × temperature
p = 0.0066 / 0.0006 / 0.0011, promoter × temperature p = 0.0012 / 0.0003 / 0.0003; reference TE × temperature stays
borderline (0.074 / 0.092 / 0.077), and UTR × temperature reaches p = 0.033 at 0.7 only (0.093 at 0.5).

⚠ **Do not read the relaxed-floor interaction p-values at face value.** Both relaxed fits are singular: the garden
slopes of the promoter, reference-TE, UTR and intergenic burdens sit at zero, and the coding slope shrinks from 0.0060
(0.9) to 0.0013 (0.7) and 0.0003 (0.5) (`varcomp_M2p_reml*`, not printed here). Where a garden slope sits at or near
zero the interaction's SE is anti-conservative (the rate notebook's §6 boundary table). The 0.9 fit is not singular.

**Coding vs everything else (cds2).** The coding main effect is −0.92 (p = 0.048) at 0.9 and not significant at 0.7 / 0.5
(−0.26, p = 0.22; −0.24, p = 0.26); the non-coding positive main effect holds at every floor (p ≤ 0.00085). Coding ×
temperature is significant at **every** floor here (LRT p = 0.037 / 0.0058 / 0.013), and non-coding × temperature at
every floor (p ≤ 0.0011)."""

md_tier_count = """## 4 · The decisive test — both tiers in one model

Relaxing the floor could attenuate the estimate two ways, and they have opposite meanings:

- the newly admitted events are **noise**, diluting a real signal (the reported result stands), or
- the reported result was **specific to a subset** that relaxation dissolves (it does not stand).

Pooled fits cannot tell these apart. This one can. The coding count is split at the 0.9 boundary into
**highcall** (genotyped in ≥ 208/231 founders — exactly the set the reported model uses) and **lowcall**
(116–207 founders — what relaxation newly admits), and **both enter the same model**, alongside every
usual covariate and the five other context burdens. The fit is not singular.

The reported effect survives on its own events (−0.194 per SD, −0.98 % per carried event, Wald p = 0.036, against
−0.180 per SD in the pooled 0.9 fit), and the newly admitted events carry no main effect (+0.22 %, p = 0.33). The two
tiers differ (p = 0.043). So relaxing the floor dilutes the main effect with events that do not carry it.

⚠ **Two things change with counts.**

- **The low-call tier has a temperature interaction** (LRT p = 0.0007; high-call 0.021). With rates it had none.
- **The low-call count is largely a call-rate measure.** It correlates with founder SV call rate at r = +0.82 and with
  assembly route at +0.75 (high-call: +0.55 and +0.57). A count has no denominator, and in the low-call tier the
  number of coding events a founder is genotyped at varies widely (993–2,457, CV 0.173; §5) and tracks how many it is
  counted as carrying (r = +0.876). A founder genotyped at more low-call events is simply counted as carrying more.

Each founder's low-call count is taken over a founder-specific pool of callable events and nothing divides that out, so
the pool size goes straight into the predictor. A low-call × temperature term built on such a predictor can be
technology × temperature — the rate notebook's §7 found `cactus:bio1c` significant and not in the model. Treat the
low-call interaction as unexplained, not as biology."""

md_what_count = """## 5 · So what *are* the low-call coding events?

If well-genotyped coding SVs are deleterious and poorly-genotyped ones are not, the obvious suspicion is
that the two groups are different *kinds of variant* — that the low-call set is really TEs, or
pericentromeric junk, or huge rearrangements. They do differ, on two axes at once:

| | highcall | lowcall |
|---|---|---|
| events | 1,312 | 2,487 |
| median size | 212 bp | 627 bp |
| ≥ 2 kb | 18.5 % | 28.8 % |
| local gene density (median) | 268 /Mb | 246 /Mb |
| any TE family assigned | 29.0 % | 40.2 % |
| **TE class** (≥ 50 % TE, no gene) | **23.6 %** | **16.5 %** |

So it is **not** a "the low-call events are TEs" story: the low-call set has more TE fragments but fewer
TE-class events. Size and location differ, and each is tested below.

Below, the coding count is split **2 × 2** — call tier × gene density, and call tier × size — with all four bins in one
model each time, in the six-context model. If either axis were the real variable, the matching low-call bin would
behave like the high-call events. The call-tier contrast (per SD) is significant within gene-poor sequence (p = 0.035),
borderline within small events (p = 0.064), and not significant within gene-rich sequence (p = 0.15) or among events
≥ 500 bp (p = 0.32). All four high-call bins are negative, so neither axis changes the sign inside the high-call tier.

The four size × tier bins, % per carried event:

| | well genotyped | poorly genotyped |
|---|---|---|
| **small (< 500 bp)** | −0.63 | +0.54 (p = 0.12) |
| **big (≥ 500 bp)** | −1.95 (p = 0.020) | −0.09 |

Among well-genotyped coding events the big ones are more costly per carried event (the direction the size strata of
`sv_burden_model_count.ipynb` also show), but the size contrast within the tier is not significant (per event p = 0.16).
By gene density the high-call gene-poor bin is the larger cost (−2.61 %, p = 0.044, against −0.83 %, p = 0.090,
gene-rich), again without a significant within-tier contrast (p = 0.19). Among poorly-genotyped events the small ones
lean positive (p = 0.12 — significant with rates, not with counts). The pattern fits a low-call measurement that is noise-dominated
rather than one that measures variant effects, but it does not make the case on its own.

⚠ Nothing here is removed for being large. The filter drops events it cannot genotype, and large events
are likelier to be un-genotypeable (among coding events called in ≥ 116 founders, size and the number of founders
genotyped correlate at Spearman ρ = −0.235, §2; ≥ 2 kb events are 28.8 % of the low-call tier against 18.5 % of the
high-call one), so they are over-represented in the discarded set. The large events that survive the filter are the
most deleterious of all.

⚠ The last printed block ("THE DENOMINATOR") is the shared code's rate-mode diagnostic. For counts read it as the size
of each founder's countable pool: nearly constant in the high-call tier (CV 0.037, called–carried r = +0.563), variable
and tightly coupled to the count in the low-call tier (CV 0.173, r = +0.876) — the reason §4's low-call count tracks
call rate.

⚠ Both 2 × 2 count fits are singular (a low-call bin's garden slope at zero). Treat these as tests of the contrast, not
as a new reported parameterisation."""

md_read_count = """## 6 · Reading it

Numbers from the 2026-10-14 count refit of the reported six-context model (minor-allele counts, z-scored). p-values
are uncorrected (p < 0.05): main effects are Wald, interactions likelihood-ratio tests.

**The stringent filter is not propping up the result.** With both call-rate tiers in one model, the reported (high-call)
coding burden is unchanged by the events it excludes: −0.194 per SD (−0.98 % per carried event, p = 0.036) against
−0.180 in the pooled 0.9 fit, and its temperature interaction stays (LRT p = 0.021). The two tiers differ (contrast
p = 0.043).

**But the pooled relaxed-floor estimate is not significant, and that is a limitation to state.** Refit at a 0.7 or 0.5
floor without splitting by tier, the coding main effect is −0.28 % per carried event (p = 0.19) and −0.25 % (p = 0.24).
This is not purely a moving estimate: per SD it shrinks by about a fifth (−0.180 → −0.142) while the SE grows by about
a third (0.091 → 0.12). The claim is conditional on the call-rate filter: *coding SVs that can be genotyped reliably
across the panel carry a cost*, not *coding SVs carry a cost*.

**The newly admitted (low-call) coding events have no detectable main effect** (+0.22 % per carried event, p = 0.33),
but — **unlike with rates** — a temperature interaction (LRT p = 0.0007). Their count follows founder SV call rate
(r = +0.82) and assembly route (+0.75) more closely than the high-call count does (+0.55, +0.57), because nothing divides
out the founder-specific number of callable events (CV 0.173 in the low-call tier; called–carried r = +0.876). The
low-call interaction should be read as a likely technology × temperature signal until shown otherwise, and it is a
stronger reason than with rates to prefer the filtered estimate.

**What did and did not depend on the filter.** Coding × garden temperature is significant at every floor (LRT
p = 0.0066 / 0.0006 / 0.0011 at 0.9 / 0.7 / 0.5) and promoter × temperature too (p ≤ 0.0012); the relaxed-floor
p-values, however, come from singular fits with most garden slopes at zero and the coding slope near it, and are
anti-conservative. Reference-TE SVs keep a positive main effect at every floor (p ≤ 0.039). The SNP coding burden
strengthens as the floor relaxes (p = 0.14 → 0.024 → 0.022). In the two-term parameterisation (coding vs everything
else) the coding interaction is significant at every floor (p = 0.037 / 0.0058 / 0.013), and the non-coding positive
main effect and its interaction persist at every floor (p ≤ 0.0011).

**Caveats.** Counts carry how much of the genome a founder can be genotyped in — the rate divided that out; the model
has no `callrate_sv` term and no `cactus:bio1c` (rate notebook §7), so any burden × temperature p-value here is
conditional on those omissions. Whether the temperature-dependent coding cost concentrates in TE-content coding SVs is
`sv_burden_cargo_count.ipynb`'s question and is not settled here."""

md_methods_count = """## As run

Burdens rebuilt by `_sv_burden_build.py` with `SV_CALL_MIN` = 0.7 / 0.5, which tags its outputs `_cr70` / `_cr50`.
The kinship GRM is built from SNPs held at the 0.9 floor in every arm, so relatedness is identical across them.

`_sv_burden_pooled_models.R` takes `CRTAG`, which selects the burden table and enters both the output suffix and the
per-event scale filename, so the relaxed fits cannot overwrite the reported ones. Every fit here is the reported model
(`POOL_SET=all6 INTER_SET=all`, `EXTRA_FIXED="obio1c + obio1c:bio1c"`, `EXTRA_RE="(0 + obio1c | garden)"`, `RE_DROP=fid`)
with `BURDEN_MODE=count`, tagged `_count` before the `_intall` / floor / `_minor` tags.

Call-rate tiers built by `_sv_burden_strata.py` with `STRATUM=callrate` (and `tierdens`, `tiersize` for §5), run at
`SV_CALL_MIN=0.5` and `MIN_CAR=2`, cutting on the number of founders each event is genotyped in: `lowcall` 116–207,
`highcall` 208–231 (the reported 0.9 set). Only the coding burden is split; the five other contexts are the 0.9-floor
burdens.

All burdens count each event's **minor allele** (`COUNT=minor`); events need ≥ 2 minor-allele carriers. The 0.9 arm is the
reported fit (2026-10-10, `_submit_overnight_minorfilter.sh`); the 0.7 / 0.5 arms, the call-rate tiers and the
tier × gene density / tier × size strata were refitted on all6 on 2026-10-14 by `_submit_count_fixes.sh`. The cds2 arms
at the three floors are `_submit_count_notebooks.sh` (2026-10-10). The earlier sv6 count fits are still on disk and are
what the rate notebook reads.

Built by `_build_sv_burden_callrate_nb.py` with `BURDEN_MODE=count` (`_count_mode.py`)."""

if __name__ == "__main__":
    import _count_mode as CM
    nm, cells = CM.apply("sv_burden_callrate.ipynb", [
        new_markdown_cell(md_title), new_markdown_cell(definitions("frame", "unit", "region", "filter", "burden")), new_code_cell(code_setup), new_code_cell(code_load),
        new_markdown_cell(md_counts), new_code_cell(code_counts),
        new_markdown_cell(md_dist),   new_code_cell(code_dist),
        new_markdown_cell(md_stack),  new_code_cell(code_stack),
        new_markdown_cell(md_pooled), new_code_cell(code_pooled),
        new_markdown_cell(md_tier),   new_code_cell(code_tier),
        new_markdown_cell(md_what),   new_code_cell(code_what),
        new_markdown_cell(md_count),  new_code_cell(code_count),
        new_markdown_cell(md_tech),   new_code_cell(code_tech),
        new_markdown_cell(md_read),   new_markdown_cell(md_methods),
    ], "sv_burden_callrate.ipynb", drop=(md_count, code_count, md_tech, code_tech),
       dropped="\n\n§1–2 describe the events and do not depend on the burden measure; §3–5 are the count fits. The rate "
               "notebook's §6–7 already compare rate and count side by side and are left out here.",
       text={md_title: md_title_count, md_counts: md_counts_count, md_pooled: md_pooled_count,
             md_tier: md_tier_count, md_what: md_what_count, md_read: md_read_count, md_methods: md_methods_count})
    build(nm, cells)
