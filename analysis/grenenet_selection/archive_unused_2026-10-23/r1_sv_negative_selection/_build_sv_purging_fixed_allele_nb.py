#!/usr/bin/env python
"""Build+execute `sv_purging_fixed_allele.ipynb`: the purging-vs-hitchhiking analysis on Truvari EVENTS, every variant
followed by its MINOR allele among its called founders, insertions and deletions pooled as SVs. (The name is kept from
the allele-unit version this replaces, which is in git history.)
Load-only from the `_event2_minor` outputs of `_sv_temporal_climate_matched.py`, `_sv_purging_classify.py`,
`_sv_purging_annotate.py` (`_submit_purging_minor.sh`: SV_UNIT=event SV_MIN_MAC=2 COUNT=minor) and
`sv_sfs_context_origin_event_minor.npz` (section 7); SV context, size and TE content from the shared event files
(`sv_event_catalog.csv`, `sv_event_gcargo.csv`, `sv_event_polarity.csv`). `basic` env.
"""
import os
import nbformat as nbf
from nbformat.v4 import new_notebook, new_markdown_cell, new_code_cell
from nbconvert.preprocessors import ExecutePreprocessor

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "notebooks", "sv_purging_fixed_allele.ipynb")

md_title = """# Are SVs purged in GrENE-Net? — Truvari events, minor allele

Does an SV lose ground in the gardens everywhere (purging), or only where the founder lineages that carry it lose
(hitchhiking on lineage turnover)? This rebuilds the analysis on the project's current definitions:

- **Unit: the SV event.** Truvari events (records of a pangenome bubble merged with `truvari collapse` defaults);
  a founder carries an event if it carries any of its records, and an event's pool frequency is the sum of its
  records'. Short indels stay per record (they are essentially biallelic). The allele-unit version this notebook
  replaces is in git history.
- **Followed allele: the minor allele**, among the variant's called founders, for SNPs, short indels and SVs alike
  (`COUNT=minor`). Where the non-Col-0 allele is the common one, the variant is flipped: its per-garden change `s`
  changes sign (exact: `s` is a logit slope), its starting frequency becomes 1 − p0, and its carriers (for the
  carrier-climate matching and the origin labels) are the founders carrying the minor allele. No allele is called
  ancestral or derived.
- **SVs pooled.** An SV is a presence/absence polymorphism of a segment; "insertion" and "deletion" only record
  which allele Col-0 carries. Insertions and deletions are one class, SVs; the split is reported in tables.
- **Sources.** Temporal outputs tagged `_event2_minor` (`_submit_purging_minor.sh`); SV context, segment size and TE
  content from the shared event files (`sv_event_catalog.csv`, `sv_event_gcargo.csv`), and the minor allele checked
  against `sv_event_polarity.csv` (section 0).

**Filter.** Each variant on its own counts: minor-allele count ≥ 2 among the called founders, called in ≥ 90% of the
231, starting frequency 0.02–0.98 (so in practice the minor allele sits at ≥ 2%).

**Origin labels**, from the founders carrying the minor allele: *cold-specific* = carried by ≥ 2 cold-origin founders
(the coldest tertile) and no warm-origin ones; *warm-specific* the mirror; *shared* = carried in both.

The statistic throughout: each variant's residual `s` against SNPs matched on starting frequency and carrier-origin
climate (both of the minor allele, SNPs polarised the same way), summarised as the **fraction of the 31 gardens in
which it declines** (0.5 = no tendency)."""

code_setup = r"""
import os
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from scipy import stats
from matplotlib.gridspec import GridSpec
import statsmodels.formula.api as smf
plt.rcParams.update({'figure.dpi':110,'font.size':8,'axes.linewidth':0.6})
G=os.path.abspath(os.path.join(os.getcwd(),"..","r1_sv_negative_selection","results","sv_adaptive"))
os.makedirs(f"{G}/plots",exist_ok=True)
TAG="_event2_minor"   # Truvari events, minor allele (SV_UNIT=event SV_MIN_MAC=2 COUNT=minor)
def style(ax,axis="both"):
    ax.set_axisbelow(True); ax.grid(color="0.88",lw=0.7,axis=axis)
    for sp in ax.spines.values(): sp.set_visible(False)
def dotbox(a,x,v,color,rng,w=0.55,maxdots=400,colors=None):
    take=np.arange(v.size) if v.size<=maxdots else rng.choice(v.size,maxdots,replace=False)
    c=color if colors is None else [colors[i] for i in take]
    a.scatter(x+rng.uniform(-w*0.36,w*0.36,take.size),v[take],s=7,c=c,alpha=0.55,linewidth=0,zorder=2)
    a.boxplot(v,positions=[x],widths=w,patch_artist=True,showfliers=False,
              boxprops=dict(facecolor="none",edgecolor="0.1",linewidth=1.1),medianprops=dict(color="k",lw=1.8),
              whiskerprops=dict(color="0.2",lw=0.9),capprops=dict(color="0.2",lw=0.9),manage_ticks=False,zorder=3)
def mean_ci(v,rng,B=2000):
    bs=rng.choice(v,(B,v.size)).mean(1); return v.mean(),np.percentile(bs,2.5),np.percentile(bs,97.5)
ORD=["cold-specific","shared","warm-specific"]
DOT={"cold-specific":"#2166AC","shared":"0.55","warm-specific":"#B2182B","other":"0.8"}
CTX=["CDS","UTR","intron","TE","promoter","intergenic"]
F=pd.read_csv(f"{G}/sv_origin_partition_founders.csv",dtype={"founder":str})
D=pd.read_csv(f"{G}/sv_temporal_climate_matched_sites{TAG}.csv").sort_values("bio1").reset_index(drop=True)
P=np.load(f"{G}/sv_temporal_climate_matched_persite{TAG}.npz")
V=pd.read_csv(f"{G}/sv_purging_annotated{TAG}.csv")
V["kind"]=V.cls.map({"insertion":"ins","deletion":"del","indel":"indel"})
V["cls"]=V.cls.replace({"insertion":"SV","deletion":"SV"})                        # insertions and deletions pooled
# SVs: context, segment size and content from the shared event files (by the event's catalogue key)
CAT=pd.read_csv(f"{G}/sv_event_catalog.csv",usecols=["key","kind","size_bp","n_called","context"]).rename(
    columns={"kind":"cat_kind","size_bp":"seg_bp","n_called":"cat_called","context":"cat_context"})
GCG=pd.read_csv(f"{G}/sv_event_gcargo.csv",usecols=["key","cls","cls5","span_te"]).rename(columns={"cls":"content"})
POL=pd.read_csv(f"{G}/sv_event_polarity.csv",usecols=["key","presence_n","minor_allele"])
V=V.merge(CAT,on="key",how="left").merge(GCG,on="key",how="left").merge(POL,on="key",how="left")
SVm=V.cls=="SV"
V["context_own"]=V.context; V.loc[SVm,"context"]=V.loc[SVm,"cat_context"]                # SVs: the catalogue's context
V.loc[SVm,"size_bp"]=V.loc[SVm,"seg_bp"]
V["abs_slope"]=V.slope_bio1.abs(); V["lcar"]=np.log10(V.n_carriers)
print(f"tested: {int(SVm.sum()):,} SV events ({int((V.kind=='ins').sum()):,} insertions, {int((V.kind=='del').sum()):,} deletions), "
      f"{int((V.cls=='indel').sum()):,} short indels (subsample)")
"""

md_check = """## 0. Check — sources agree, and every variant is judged on its own minor allele

Every tested SV event must be found in the event catalogue, and the temporal run's minor allele and minor-allele
count must be the ones in `sv_event_polarity.csv`; the SV context used below is the catalogue's (the temporal units
locate an event at its most-carried record, the catalogue at its earliest; the agreement is printed). Then the
tested set by class and origin, and how often the followed (minor) allele is the Col-0 one."""

code_check = r"""
S_=V[SVm]
assert S_.cat_kind.notna().all(), "tested SV events missing from sv_event_catalog.csv"
assert (S_.cat_kind==S_.kind).all(), "event kind disagrees with the catalogue"
col0_minor=np.where(S_.kind=="ins",S_.minor_allele=="absence",S_.minor_allele=="presence")   # minor allele = Col-0's
assert (S_.flip.astype(bool).to_numpy()==col0_minor).all(), "minor allele disagrees with sv_event_polarity.csv"
mac_pol=np.minimum(S_.presence_n,S_.cat_called-S_.presence_n)
assert (S_.n_carriers.to_numpy()==mac_pol.to_numpy()).all(), "minor-allele count disagrees with sv_event_polarity.csv"
print(f"SV events: all {len(S_):,} in the catalogue; minor allele and minor-allele count agree with sv_event_polarity.csv")
print(f"context: temporal unit's own vs catalogue agree for {100*(S_.context_own==S_.cat_context).mean():.1f}% of SV events")
bad=int((V.n_carriers<2).sum())
print(f"\nminor-allele count < 2: {bad}  -> {'OK' if bad==0 else 'FAIL'};  call rate min {V.call_rate.min():.3f} (floor 0.90)")
print("\ntested set by class and origin (origin from the minor allele's carriers):")
print(pd.crosstab([V.cls,V.kind],V.origin).reindex(columns=ORD+["other"]).fillna(0).astype(int).to_string())
print("\nfollowed allele is the Col-0 allele (minor allele = Col-0's), % by class and origin:")
print((100*V.groupby(["kind","origin"]).flip.mean()).unstack().reindex(columns=ORD+["other"]).round(1).to_string())
"""

md_main = """## 1. SVs: globally, and split by carrier origin

Top: where the 231 founder ecotypes come from, and the tertile boundaries that define the groups. Bottom left:
fraction of gardens in which each SV declines (its minor allele loses ground against matched SNPs) — every tested
SV first, then split; dots coloured by the split. Each box is tested against 0.5 (one-sample Wilcoxon); cold- vs
warm-specific with a Wilcoxon rank-sum. Bottom right: how strongly each SV tracks garden temperature: the linear slope
of its residual against garden bio1 (> 0 = it does better in warmer gardens, < 0 = in colder ones), each group tested
against 0. The insertion / deletion split is printed below."""

code_main = r"""
e1=F[F.group=="cold"].bio1.max(); e2=F[F.group=="warm"].bio1.min()
GC={"cold":"#2166AC","temperate":"0.6","warm":"#B2182B"}
I=V[V.cls=="SV"].copy()
BOXES=[("all SVs",I)]+[(o,I[I.origin==o]) for o in ORD]
fig=plt.figure(figsize=(12.5,7.6))
gs=GridSpec(2,2,height_ratios=[1,2.6],hspace=0.34,wspace=0.22,figure=fig)
h=fig.add_subplot(gs[0,:]); style(h,axis="y")
bins=np.arange(np.floor(F.bio1.min()),np.ceil(F.bio1.max())+1,1.0)
h.hist([F[F.group==g].bio1 for g in ("cold","temperate","warm")],bins=bins,stacked=True,
       color=[GC[g] for g in ("cold","temperate","warm")],edgecolor="white",linewidth=0.5)
for e in (e1,e2): h.axvline(e,color="0.2",lw=1.1,ls="--")
h.set_ylim(0,h.get_ylim()[1]*1.75); yt=h.get_ylim()[1]
for g,x in (("cold",(F.bio1.min()+e1)/2),("temperate",(e1+e2)/2),("warm",(e2+F.bio1.max())/2)):
    lo,hi=F[F.group==g].bio1.min(),F[F.group==g].bio1.max()
    h.annotate(f"{g}-origin\n{int((F.group==g).sum())} ecotypes, {lo:.1f} to {hi:.1f} C",(x,yt*0.97),
               ha="center",va="top",fontsize=8,color=GC[g] if g!="temperate" else "0.3",fontweight="bold")
h.set_xlabel("ecotype origin temperature  bio1 (C)"); h.set_ylabel("founder\necotypes")
h.annotate("cold-specific = minor allele carried by >= 2 cold-origin ecotypes and no warm-origin ones;  "
           "warm-specific = the mirror;  shared = carried in both.",
           xy=(0.0,-0.42),xycoords="axes fraction",fontsize=7.5,color="0.35")
rng=np.random.default_rng(0)
for pi,(col,ylab,ref) in enumerate([("frac_neg","fraction of gardens where residual < 0\n(0.5 = no tendency, higher = declines more consistently)",0.5),
                                    ("slope_bio1","linear slope of residual vs garden bio1  (per C)\n(> 0 = does better in warmer gardens, < 0 = in colder)",0.0)]):
    a=fig.add_subplot(gs[1,pi]); style(a,axis="y")
    a.axhline(ref,color="0.35",lw=1.0,ls="--",zorder=1)
    TL=[]
    for i,(lab,d) in enumerate(BOXES):
        d=d[d[col].notna()]; v=d[col].to_numpy()
        dotbox(a,i,v,None,rng,colors=[DOT.get(o,"0.8") for o in d.origin])
        p1=stats.wilcoxon(v-ref).pvalue; fm="+.4f" if col=="slope_bio1" else ".3f"
        TL.append(f"{lab}\n(n={v.size:,})\nmedian {np.median(v):{fm}}\np = {p1:.1e}" if p1<1e-3 else
                  f"{lab}\n(n={v.size:,})\nmedian {np.median(v):{fm}}\np = {p1:.3f}")
    ca=I[I.origin=="cold-specific"][col].dropna(); wa=I[I.origin=="warm-specific"][col].dropna()
    pv=stats.ranksums(ca,wa).pvalue
    lo_,hi_=a.get_ylim(); yb=hi_+0.18*(hi_-lo_)
    a.plot([1,1,3,3],[yb-0.02*(hi_-lo_),yb,yb,yb-0.02*(hi_-lo_)],color="0.15",lw=1.0)
    a.annotate(f"cold- vs warm-specific: Wilcoxon rank-sum p = {pv:.3g}",(2,yb),xytext=(0,3),
               textcoords="offset points",ha="center",va="bottom",fontsize=8,color="0.15")
    a.set_ylim(lo_,yb+0.12*(hi_-lo_))
    a.set_xticks(range(len(BOXES))); a.set_xticklabels(TL,fontsize=7.4); a.set_xlim(-0.6,len(BOXES)-0.4)
    a.set_ylabel(ylab)
    print(f"{col}: cold- vs warm-specific rank-sum p = {pv:.3g}")
    if col=="slope_bio1":
        for lab,d in BOXES:
            v=d[col].dropna(); print(f"   slope {lab:<15} median {v.median():+.4f}  >0 in {100*(v>0).mean():.1f}%  vs 0 p={stats.wilcoxon(v).pvalue:.2g}")
fig.legend(handles=[plt.Line2D([0],[0],marker="o",ls="",color=DOT[o],ms=6,label=o) for o in ORD],
           frameon=False,fontsize=8.5,loc="lower center",ncol=3,bbox_to_anchor=(0.5,-0.07))
fig.savefig(f"{G}/plots/sv_purging_svs_minor.png",dpi=130,bbox_inches="tight"); plt.show()
rows=[]
for lab,d in BOXES:
    for k_,dk in (("SVs",d),("insertions",d[d.kind=="ins"]),("deletions",d[d.kind=="del"])):
        v=dk.frac_neg.dropna()
        if len(v)<10: continue
        rows.append(dict(group=lab,kind=k_,n=len(v),median=v.median(),pct_declining=100*(v>0.5).mean(),p_vs_half=stats.wilcoxon(v-0.5).pvalue))
print("\nfraction of gardens declining, pooled and by kind:")
print(pd.DataFrame(rows).round(4).to_string(index=False))
"""

md_null = """## 2. Against the null — SVs vs indels at the same minor-allele count

Rarer variants decline more consistently in this statistic whatever they are, so SVs are compared with **short indels
whose minor allele is carried by the same number of founders**, from the same origin group. Indels are the null: same
estimator, same matching, same filter, same polarisation."""

code_null = r"""
BANDS=[(2,5),(6,11),(12,10**6)]
blab=lambda lo,hi: f"{lo}-{hi}" if hi<10**6 else f"{lo}+"
rng=np.random.default_rng(0)
fig,ax=plt.subplots(1,3,figsize=(13,4.4),sharey=True)
rows=[]
for a,o in zip(ax,ORD):
    style(a,axis="y"); a.axhline(0.5,color="0.35",lw=1.0,ls="--",zorder=1); TL=[]
    for i,(lo,hi) in enumerate(BANDS):
        sel=lambda c: V[(V.cls==c)&(V.origin==o)&(V.n_carriers>=lo)&(V.n_carriers<=hi)].frac_neg.dropna().to_numpy()
        vi,vd=sel("SV"),sel("indel")
        if vi.size>=5: dotbox(a,i-0.2,vi,DOT[o],rng,w=0.34)
        if vd.size>=5: dotbox(a,i+0.2,vd,"0.7",rng,w=0.34)
        p=stats.ranksums(vi,vd).pvalue if vi.size>=10 and vd.size>=10 else np.nan
        TL.append(f"{blab(lo,hi)} carriers\nSV n={vi.size}  indel n={vd.size}\np = {p:.2g}")
        rows.append(dict(origin=o,minor_carriers=blab(lo,hi),n_SV=vi.size,SV=np.median(vi) if vi.size else np.nan,
                         n_indel=vd.size,indel=np.median(vd) if vd.size else np.nan,p=p))
    a.annotate(f"{o}   (coloured = SVs, grey = indels)",xy=(0.02,1.01),xycoords="axes fraction",
               fontsize=8,color=DOT[o] if o!="shared" else "0.3")
    a.set_xticks(range(len(BANDS))); a.set_xticklabels(TL,fontsize=7.3)
    if o=="cold-specific": a.set_ylabel("fraction of gardens where residual < 0\n(0.5 = no tendency)")
fig.tight_layout(); fig.savefig(f"{G}/plots/sv_purging_vs_indels_minor.png",dpi=130,bbox_inches="tight"); plt.show()
print(pd.DataFrame(rows).round(3).to_string(index=False))
"""

md_garden = """## 3. Per garden — do they decline in cold gardens too?

One dot per garden: the median residual of that group's variants there. Filled = the group declines in that garden.
SVs on top, indels (the null) below; one shared y-axis. A purged group sits below zero across the whole temperature
axis; a hitchhiking one only on the side where its carrier lineages lose."""

code_garden = r"""
def garden_medians(cls,o):
    d=V[(V.cls==cls)&(V.origin==o)]
    if len(d)<20: return None
    parts=[("ins",d[d.kind=="ins"].ridx.to_numpy()),("del",d[d.kind=="del"].ridx.to_numpy())] if cls=="SV" else [("indel",d.ridx.to_numpy())]
    med=[]
    for s in D.site.astype(int):
        r=np.concatenate([P[f"{s}_res_{k}_matched"][ri] for k,ri in parts if ri.size]); r=r[~np.isnan(r)]
        med.append(np.median(r) if r.size>=20 else np.nan)
    return np.array(med)
ROWS=[("SV","SVs"),("indel","indels (null)")]
M={(c,o):garden_medians(c,o) for c,_ in ROWS for o in ORD}
allv=np.concatenate([m for m in M.values() if m is not None]); lim=np.nanmax(np.abs(allv))*1.1
fig,ax=plt.subplots(2,3,figsize=(12,6.2),sharex=True,sharey=True)
for i,(c,rl) in enumerate(ROWS):
    for j,o in enumerate(ORD):
        a=ax[i,j]; style(a); med=M[(c,o)]
        if med is None: continue
        g=~np.isnan(med); neg=med[g]<0
        a.axhline(0,color="0.3",lw=1.0)
        a.scatter(D.bio1[g][neg],med[g][neg],s=34,color=DOT[o],edgecolor="0.2",linewidth=0.4,zorder=3)
        a.scatter(D.bio1[g][~neg],med[g][~neg],s=34,facecolor="white",edgecolor=DOT[o],linewidth=1.0,zorder=3)
        a.axhline(np.median(med[g]),color=DOT[o],lw=1.6,ls="--",zorder=2)
        pw=stats.wilcoxon(med[g]).pvalue
        a.annotate(f"{rl}, {o}  (n={int(((V.cls==c)&(V.origin==o)).sum()):,})\nbelow 0 in {int(neg.sum())}/{g.sum()} gardens"
                   f"   median {np.median(med[g]):+.3f}   p = {pw:.2g}",
                   xy=(0.03,0.04),xycoords="axes fraction",va="bottom",fontsize=7.6,color="0.25",
                   bbox=dict(facecolor="white",alpha=0.8,edgecolor="none",pad=1.5))
        a.set_ylim(-lim,lim)
        if i==1: a.set_xlabel("garden temperature  bio1 (C)")
        if j==0: a.set_ylabel("median residual vs matched SNPs\n(< 0 = declines)")
fig.tight_layout(); fig.savefig(f"{G}/plots/sv_purging_by_garden_minor.png",dpi=130,bbox_inches="tight"); plt.show()
"""

md_size = """## 4. Size and sequence content (TE vs other)

Segment size and TE content from the shared event files: `size_bp` of `sv_event_catalog.csv` (the inserted or
deleted segment) and `span_te` of `sv_event_gcargo.csv` (RepeatMasker with RepBase, `_te_classify.py`). **TE = at
least 50% of the segment masked as TE** (`span_te ≥ 0.5`), on sequence alone — not the `TE` class of the 8-class
scheme, which also requires no carried gene. Size is tested **within** each origin group, because restricted SVs are
larger than shared ones, and jointly with TE content and minor-allele count, because size and TE content are
correlated; a kind term (insertion vs deletion) is added as a check on the pooling."""

code_size = r"""
S=V[V.cls=="SV"].copy(); S["lsize"]=np.log10(S.size_bp); S["te"]=(S.span_te>=0.5).astype(int)
bins=[50,100,200,500,2000,1e7]; lab=["51-100","101-200","201-500","501-2k",">2k"]
S["sbin"]=pd.cut(S.size_bp,bins,labels=lab)
rng=np.random.default_rng(0)
fig,ax=plt.subplots(1,3,figsize=(13,4.3),sharey=True)
for a,o in zip(ax,ORD):
    style(a,axis="y"); a.axhline(0.5,color="0.35",lw=1.0,ls="--",zorder=1); d=S[S.origin==o]; TL=[]
    for i,bb in enumerate(lab):
        v=d[d.sbin==bb].frac_neg.dropna().to_numpy()
        if v.size>=5: dotbox(a,i,v,DOT[o],rng)
        TL.append(f"{bb}\nn={v.size}")
    mm=smf.ols("frac_neg ~ lsize + te + lcar",data=d).fit()
    a.annotate(f"{o}   size {mm.params.lsize:+.3f}/log10 bp (p={mm.pvalues.lsize:.2g}), TE {mm.params.te:+.3f} (p={mm.pvalues.te:.2g})",
               xy=(0.02,1.01),xycoords="axes fraction",fontsize=7.6,color=DOT[o] if o!="shared" else "0.3")
    a.set_xticks(range(len(lab))); a.set_xticklabels(TL,fontsize=7.5); a.set_xlabel("SV segment size (bp)")
    if o=="cold-specific": a.set_ylabel("fraction of gardens where residual < 0\n(0.5 = no tendency)")
fig.tight_layout(); fig.savefig(f"{G}/plots/sv_purging_size_minor.png",dpi=130,bbox_inches="tight"); plt.show()
print("size vs TE content: Spearman rho =",round(S[["lsize","te"]].corr(method="spearman").iloc[0,1],3))
for f,lab_ in (("frac_neg ~ (lsize + te) * C(origin, Treatment('shared')) + lcar","(log size + TE) x origin + log minor-allele count"),
               ("frac_neg ~ (lsize + te) * C(origin, Treatment('shared')) + lcar + C(kind)","... + kind (insertion vs deletion)")):
    m=smf.ols(f,data=S).fit()
    print(f"\nfrac_neg ~ {lab_}"); print(m.summary2().tables[1][["Coef.","P>|t|"]].round(4).to_string())
"""

md_ctx = """## 5. Genomic context

Context as everywhere in the project (CDS > UTR > intron > reference TE > promoter ≤ 1 kb > intergenic, located at
the SV's two flanking bases; the catalogue's for SVs, the record's own for indels). SVs as dots and boxes, with the
**mean ± 95% bootstrap CI** as a white dot; the grey diamond is the mean ± 95% CI of **indels in the same context
and origin group**, the null. Small contexts have wide CIs, which the bars show. Tested jointly with size and
minor-allele count."""

code_ctx = r"""
A=S.copy()
rng=np.random.default_rng(0)
fig,ax=plt.subplots(1,3,figsize=(13,4.3),sharey=True)
for a,o in zip(ax,ORD):
    style(a,axis="y"); a.axhline(0.5,color="0.35",lw=1.0,ls="--",zorder=1); d=A[A.origin==o]; TL=[]
    for i,c in enumerate(CTX):
        v=d[d.context==c].frac_neg.dropna().to_numpy()
        if v.size>=5:
            dotbox(a,i,v,DOT[o],rng); mu,lo,hi=mean_ci(v,rng)
            a.errorbar([i],[mu],yerr=[[mu-lo],[hi-mu]],fmt="o",ms=6,mfc="white",mec="k",mew=1.3,ecolor="k",elinewidth=1.6,capsize=3,zorder=5)
        nd=V[(V.cls=="indel")&(V.origin==o)&(V.context==c)].frac_neg.dropna().to_numpy()
        if nd.size>=10:
            mu,lo,hi=mean_ci(nd,rng)
            a.errorbar([i+0.38],[mu],yerr=[[mu-lo],[hi-mu]],fmt="D",ms=5.5,color="0.45",elinewidth=1.3,capsize=2.5,zorder=4)
        TL.append(f"{c}\nn={v.size}")
    a.annotate(o,xy=(0.02,1.01),xycoords="axes fraction",fontsize=8.5,color=DOT[o] if o!="shared" else "0.3")
    a.set_xticks(range(len(CTX))); a.set_xticklabels(TL,fontsize=7.5)
    if o=="cold-specific": a.set_ylabel("fraction of gardens where residual < 0\n(0.5 = no tendency)")
fig.tight_layout()
from matplotlib.lines import Line2D
fig.legend(handles=[Line2D([],[],marker="o",ls="",mfc="white",mec="k",mew=1.3,ms=6,label="SV mean ± 95% CI"),
                    Line2D([],[],marker="D",ls="",color="0.45",ms=5.5,label="indel mean ± 95% CI (same context)")],
           frameon=False,fontsize=8,loc="lower center",bbox_to_anchor=(0.5,0.98),ncol=2)
fig.savefig(f"{G}/plots/sv_purging_context_minor.png",dpi=130,bbox_inches="tight"); plt.show()
t=A.groupby(["context","origin"]).frac_neg.agg(["median","size"])
print("SVs: median fraction of gardens declining (n)")
print(t["median"].unstack().reindex(CTX)[ORD].round(3).astype(str).add(" (").add(t["size"].unstack().reindex(CTX)[ORD].astype(str)).add(")").to_string())
A["ctx3"]=A.context.map({"CDS":"coding","UTR":"coding","intron":"intron","TE":"outside","promoter":"outside","intergenic":"outside"})
for f,lab_ in (("frac_neg ~ C(ctx3, Treatment('outside')) * C(origin, Treatment('shared')) + lcar","context x origin + minor-allele count"),
               ("frac_neg ~ C(ctx3, Treatment('outside')) * C(origin, Treatment('shared')) + lsize * C(origin, Treatment('shared')) + lcar","... + size x origin")):
    m=smf.ols(f,data=A).fit(); tb=m.summary2().tables[1][["Coef.","P>|t|"]]
    print(f"\n{lab_}:"); print(tb[tb.index.str.contains("ctx3")].round(4).to_string())
print("\ncold-specific, genic (CDS+UTR+intron) vs intergenic: mean frac_neg [95% CI]")
for cls_ in ("SV","indel"):
    d=V[(V.cls==cls_)&(V.origin=="cold-specific")]
    g=d[d.context.isin(["CDS","UTR","intron"])].frac_neg.dropna().to_numpy(); n_=d[d.context=="intergenic"].frac_neg.dropna().to_numpy()
    if g.size<5 or n_.size<5: continue
    mg,lg,hg=mean_ci(g,rng); mn,ln,hn=mean_ci(n_,rng)
    print(f"  {cls_:<6} genic {mg:.3f} [{lg:.3f},{hg:.3f}] n={g.size}   intergenic {mn:.3f} [{ln:.3f},{hn:.3f}] n={n_.size}   diff {mg-mn:+.3f}  rank-sum p={stats.ranksums(g,n_).pvalue:.2g}")
print("\ncold-specific: SVs vs indels in the same context (rank-sum)")
for c in CTX:
    a_=A[(A.origin=="cold-specific")&(A.context==c)].frac_neg; b_=V[(V.cls=="indel")&(V.origin=="cold-specific")&(V.context==c)].frac_neg
    if len(a_)>=10 and len(b_)>=10:
        print(f"  {c:<11} SV {a_.median():.3f} (n={len(a_)})  indel {b_.median():.3f} (n={len(b_)})  p={stats.ranksums(a_,b_).pvalue:.2g}")
"""

md_freq = """## 6. Genic vs intergenic, by frequency — are the declining genic SVs the rare ones?

If genic cold-specific SVs were deleterious, the classic expectation is that they sit at **rarer** natural
frequencies than intergenic ones, and that the genic-vs-intergenic difference in decline depends on frequency.
Cold-specific SVs (and cold-specific indels as the reference), genic = CDS + UTR + intron, intergenic = strict
intergenic (promoter and TE excluded). Frequency = the minor allele's carrier count among the founders.

- **Left / middle:** minor-allele spectrum, genic vs intergenic, among SVs that decline in ≥ 65% of gardens
  ("globally declining") and among the rest.
- **Right:** mean fraction of gardens declining per carrier bin (bootstrap 95% CI); solid = SVs, dotted = indels.
  Below: `frac_neg ~ genic × log10 minor-allele count`.

Note the temporal set needs p0 ≥ 0.02, which removes most 2–3-carrier variants — the rarest end is not testable
here."""

code_freq = r"""
V6=V.copy(); V6["reg"]=np.where(V6.context.isin(["CDS","UTR","intron"]),"genic",np.where(V6.context=="intergenic","intergenic","other"))
V6["purged"]=V6.frac_neg>=0.65
CI=V6[(V6.cls=="SV")&(V6.origin=="cold-specific")&V6.reg.isin(["genic","intergenic"])].copy()
N=V6[(V6.cls=="indel")&(V6.origin=="cold-specific")&V6.reg.isin(["genic","intergenic"])].copy()
print("cold-specific SVs by minor-allele count:",CI.n_carriers.value_counts().sort_index().to_dict())
BINS=[(2,4),(5,5),(6,6),(7,8),(9,11),(12,40)]
lab=lambda lo,hi: f"{lo}" if lo==hi else f"{lo}-{hi}"
COL={"genic":"#B2182B","intergenic":"#2166AC"}
fig,ax=plt.subplots(1,3,figsize=(14,4.3))
for a,(pl,pv) in zip(ax[:2],(("globally declining (>=65% of gardens)",True),("not (<65%)",False))):
    style(a,axis="y"); w=0.38
    for k,r in enumerate(("genic","intergenic")):
        x=CI[(CI.reg==r)&(CI.purged==pv)].n_carriers
        share=[((x>=lo)&(x<=hi)).mean() if len(x) else np.nan for lo,hi in BINS]
        a.bar(np.arange(len(BINS))+(k-0.5)*w,share,width=w*0.95,color=COL[r],alpha=0.8,label=f"{r} (n={len(x)})")
    g=CI[(CI.reg=="genic")&(CI.purged==pv)].n_carriers; n=CI[(CI.reg=="intergenic")&(CI.purged==pv)].n_carriers
    pp=stats.ranksums(g,n).pvalue if len(g)>=5 and len(n)>=5 else np.nan
    a.annotate(f"cold-specific SVs, {pl}\ngenic vs intergenic spectrum: rank-sum p = {pp:.2g}",
               xy=(0.98,0.97),xycoords="axes fraction",ha="right",va="top",fontsize=7.8,color="0.25")
    a.set_xticks(range(len(BINS))); a.set_xticklabels([lab(*b) for b in BINS])
    a.set_xlabel("minor-allele carriers among the 231 founders"); a.set_ylabel("share of variants"); a.legend(frameon=False,fontsize=7.5,loc="center right")
a=ax[2]; style(a); a.axhline(0.5,color="0.35",lw=1.0,ls="--")
rng=np.random.default_rng(0); rows=[]
for data,ls,tag in ((CI,"-","SVs"),(N,":","indels")):
    for r in ("genic","intergenic"):
        mu,lo_,hi_=[],[],[]
        for lo,hi in BINS:
            v=data[(data.reg==r)&(data.n_carriers>=lo)&(data.n_carriers<=hi)].frac_neg.to_numpy()
            if v.size<8: mu.append(np.nan); lo_.append(np.nan); hi_.append(np.nan); continue
            bs=[rng.choice(v,v.size,True).mean() for _ in range(1000)]
            mu.append(v.mean()); lo_.append(np.percentile(bs,2.5)); hi_.append(np.percentile(bs,97.5))
            rows.append(dict(cls=tag,region=r,carriers=lab(lo,hi),n=v.size,mean=v.mean()))
        x=np.arange(len(BINS))+(0.08 if r=="intergenic" else -0.08)
        a.errorbar(x,mu,yerr=[np.array(mu)-np.array(lo_),np.array(hi_)-np.array(mu)],fmt="o",ls=ls,color=COL[r],
                   alpha=1 if tag=="SVs" else 0.45,capsize=2,label=f"{tag}, {r}")
a.set_xticks(range(len(BINS))); a.set_xticklabels([lab(*b) for b in BINS])
a.set_xlabel("minor-allele carriers among the 231 founders"); a.set_ylabel("mean fraction of gardens declining")
a.legend(frameon=False,fontsize=7,loc="lower left")
a.annotate("cold-specific: decline vs frequency\nsolid = SVs, dotted = indels",xy=(0.98,0.97),xycoords="axes fraction",
           ha="right",va="top",fontsize=7.8,color="0.25")
fig.tight_layout(); fig.savefig(f"{G}/plots/sv_cold_genic_by_frequency_minor.png",dpi=130,bbox_inches="tight"); plt.show()
print(pd.DataFrame(rows).pivot_table(index="carriers",columns=["cls","region"],values=["mean","n"]).round(3).to_string())
for data,tag in ((CI,"SVs"),(N,"indels")):
    d=data.assign(genic=(data.reg=="genic").astype(int))
    m=smf.ols("frac_neg ~ genic * lcar",data=d).fit()
    print(f"\n{tag}: frac_neg ~ genic x log10 minor-allele count")
    print(m.summary2().tables[1][["Coef.","P>|t|"]].round(4).to_string())
"""

md_sfs = """## 7. The site-frequency spectra — by context, by carrier origin, declining vs not

The founder spectra from `_sv_sfs_context_origin.py` (`SV_UNIT=event COUNT=minor`; all 231 founders, called in
≥ 90%, segregating; SNPs and short indels a random 5% of records; SVs as **events**, insertions and deletions pooled).
Every variant by its **minor allele**: x = the minor allele's carriers (log), origin from the minor allele's carriers.
Context is the project's rule, the catalogue's (checked below). No minor-allele-count floor.

- **7a** all variants pooled, per context.
- **7b** the same split by carrier origin (cold-specific ≥ 2 cold & 0 warm carriers; warm-specific the mirror; shared
  = carriers in both). Table: share with ≤ 3 carriers, fold over SNPs of the same origin and context.
- **7c** cold-specific variants in the temporal set, globally declining (≥ 65% of gardens) vs not, SVs vs indels.
  Only ~3–25 carriers are testable (p0 ≥ 0.02)."""

code_sfs = r"""
S7=dict(np.load(f"{G}/sv_sfs_context_origin_event_minor.npz"))
for v in ("f","n","nc","nw","ctx"):                                  # SV events, insertions and deletions pooled
    S7[f"sv_{v}"]=np.concatenate([S7[f"ins_bubble_{v}"],S7[f"del_bubble_{v}"]])
# check: the SV events here are the catalogue's (called >= 90%, segregating), with the same context
CAT7=pd.read_csv(f"{G}/sv_event_catalog.csv",usecols=["n_carriers","n_called","context"])
CAT7=CAT7[(CAT7.n_called>=0.9*231)&(CAT7.n_carriers>=1)&(CAT7.n_carriers<=CAT7.n_called-1)]
n_here=np.bincount(S7["sv_ctx"],minlength=6); n_cat=CAT7.context.value_counts().reindex(CTX).fillna(0).to_numpy().astype(int)
print("SV events per context, this file vs sv_event_catalog.csv:",dict(zip(CTX,zip(n_here,n_cat))))
assert (n_here==n_cat).all(), "spectra file and event catalogue disagree"
OC={"cold-specific":"#2166AC","shared":"0.3","warm-specific":"#B2182B"}
LN=[("snp","SNPs","0.3","-",1.6),("indel","short indels","0.65","-",1.6),("sv","SVs (events)","#4A3B6B","-",2.0)]
def osel(c,o):
    nc,nw=S7[f"{c}_nc"],S7[f"{c}_nw"]
    return {"all":np.ones(nc.size,bool),"cold-specific":(nc>=2)&(nw==0),"warm-specific":(nw>=2)&(nc==0),"shared":(nc>0)&(nw>0)}[o]
def ecdf(a,v,**k):
    v=np.sort(np.asarray(v,float)); a.step(np.r_[1,v],np.r_[0,np.arange(1,v.size+1)/v.size],where="post",**k)
def logx(a,ticks,lim):
    a.set_xscale("log"); a.set_xticks(ticks); a.set_xticklabels(ticks); a.set_xlim(*lim); a.minorticks_off()
def sfs_grid(origins,fname):
    fig,ax=plt.subplots(len(origins),6,figsize=(17,2.9*len(origins)+0.4),sharex=True,sharey=True,squeeze=False); rows=[]
    for r,o in enumerate(origins):
        for k,x in enumerate(CTX):
            a=ax[r,k]; style(a)
            for c,lab,col,ls,lw in LN:
                n=S7[f"{c}_n"][osel(c,o)&(S7[f"{c}_ctx"]==k)]
                if n.size<20: continue
                ecdf(a,n,color=col,ls=ls,lw=lw,label=lab); rows.append(dict(origin=o,context=x,cls=c,N=n.size,le3=(n<=3).mean()))
            n_sv=(osel("sv",o)&(S7["sv_ctx"]==k)).sum()
            a.annotate(f"{x}\nSVs n={n_sv:,}",xy=(0.97,0.05),xycoords="axes fraction",ha="right",fontsize=7.5,color="0.25")
            if k==0: a.set_ylabel(f"{o}\ncumulative distribution",color=OC.get(o,"0.2"))
            if r==len(origins)-1: a.set_xlabel("minor-allele carriers among the 231 founders")
            logx(a,[1,2,5,10,20,50,100],(0.9,120))
    ax[0,0].set_ylim(0,1.01)
    h,l=ax[0,0].get_legend_handles_labels(); fig.legend(h,l,loc="lower center",bbox_to_anchor=(0.5,0.995),ncol=5,frameon=False,fontsize=8.5)
    fig.tight_layout(); fig.savefig(f"{G}/plots/{fname}",dpi=120,bbox_inches="tight"); plt.show()
    return pd.DataFrame(rows)
print("7a — all variants pooled")
T0=sfs_grid(["all"],"sv_sfs_context_pooled_minor.png")
print("7b — split by carrier origin")
T=sfs_grid(ORD,"sv_sfs_context_by_origin_minor.png")
T=pd.concat([T0,T]); snp=T[T.cls=="snp"].set_index(["origin","context"]).le3
T["fold"]=T.le3.values/snp.reindex(pd.MultiIndex.from_frame(T[["origin","context"]])).values
for c in ("sv","indel"):
    print(f"\n{c}: share with <= 3 minor-allele carriers, fold over SNPs (same origin & context)")
    print(T[T.cls==c].pivot(index="origin",columns="context",values="fold")[CTX].reindex(["all"]+ORD).round(2).to_string())
"""

md_sfs_cds = """**7b′ — CDS only: SVs vs SNPs, per origin.** SV events solid, SNPs dashed, coloured by carrier origin; intergenic
alongside as the reference context. Compare each solid line with the dashed line of **its own colour** — the three
origin classes cover different frequency ranges by definition (restricted variants can't exceed their group's 77
founders), so cold vs shared vs warm lines are not comparable to each other directly."""

code_sfs_cds = r"""
fig,ax=plt.subplots(1,2,figsize=(10,4.2),sharey=True)
print("share with <= 3 minor-allele carriers (SV events vs SNPs), and KS test SV vs SNP within origin")
for a,x in zip(ax,["CDS","intergenic"]):
    style(a); k=CTX.index(x)
    for o in ORD:
        ni=S7["sv_n"][osel("sv",o)&(S7["sv_ctx"]==k)]
        ns=S7["snp_n"][osel("snp",o)&(S7["snp_ctx"]==k)]
        ecdf(a,ni,color=OC[o],lw=2.2,label=f"{o}: SVs (n={ni.size:,})")
        ecdf(a,ns,color=OC[o],lw=1.3,ls="--",label=f"{o}: SNPs (n={ns.size:,})")
        ks=stats.ks_2samp(ni,ns).pvalue
        print(f"  {x:<10} {o:<14} SV {(ni<=3).mean():.2f}  SNP {(ns<=3).mean():.2f}  fold {(ni<=3).mean()/(ns<=3).mean():.2f}  "
              f"median {np.median(ni):.0f} vs {np.median(ns):.0f}  KS p={ks:.2g}")
    a.annotate(x,xy=(0.97,0.05),xycoords="axes fraction",ha="right",fontsize=9,color="0.25")
    logx(a,[2,5,10,20,50,100],(1.8,120)); a.set_xlabel("minor-allele carriers among the 231 founders")
ax[0].set_ylabel("cumulative distribution"); ax[0].set_ylim(0,1.01)
h,l=ax[0].get_legend_handles_labels(); fig.legend(h,l,loc="lower center",bbox_to_anchor=(0.5,0.99),ncol=3,frameon=False,fontsize=8)
fig.tight_layout(); fig.savefig(f"{G}/plots/sv_sfs_cds_sv_vs_snp_by_origin_minor.png",dpi=130,bbox_inches="tight"); plt.show()
"""

code_sfs_purged = r"""
V7=V.copy(); V7["purged"]=V7.frac_neg>=0.65
fig,ax=plt.subplots(1,6,figsize=(17,3.4),sharey=True)
print("cold-specific, temporal set: median minor-allele carriers, declining vs not (n), rank-sum p")
for k,x in enumerate(CTX):
    a=ax[k]; style(a); line=f"  {x:<10}"; txt=[x]
    for cls_,col in (("SV","#4A3B6B"),("indel","0.55")):
        d=V7[(V7.cls==cls_)&(V7.origin=="cold-specific")&(V7.context==x)]
        p_,q_=d[d.purged].n_carriers,d[~d.purged].n_carriers
        if len(p_)<3 or len(q_)<3: txt.append(f"{cls_} n={len(p_)}/{len(q_)}"); continue
        ecdf(a,p_,color=col,lw=2.0,label=f"{cls_}, declining (≥ 65% of gardens)")
        ecdf(a,q_,color=col,lw=1.3,ls="--",label=f"{cls_}, not")
        pv=stats.ranksums(p_,q_).pvalue
        line+=f"  {cls_} {p_.median():.0f} vs {q_.median():.0f} (n={len(p_)}/{len(q_)}, p={pv:.2g})"
        txt.append(f"{cls_} n={len(p_)}/{len(q_)}, p={pv:.2g}")
    print(line)
    a.annotate("\n".join(txt),xy=(0.03,0.97),xycoords="axes fraction",ha="left",va="top",fontsize=7.3,color="0.25")
    logx(a,[2,3,5,10,20],(1.8,30)); a.set_xlabel("minor-allele carriers among the 231 founders")
ax[0].set_ylabel("cold-specific\ncumulative distribution",color=OC["cold-specific"]); ax[0].set_ylim(0,1.01)
h,l=ax[0].get_legend_handles_labels(); fig.legend(h,l,loc="lower center",bbox_to_anchor=(0.5,0.99),ncol=4,frameon=False,fontsize=8.5)
fig.tight_layout(); fig.savefig(f"{G}/plots/sv_sfs_cold_declining_vs_not_by_context_minor.png",dpi=120,bbox_inches="tight"); plt.show()
"""

md_methods = """## As run

- **Temporal residuals** (`_sv_temporal_climate_matched.py`, `SV_UNIT=event SV_MIN_MAC=2 COUNT=minor`): per garden,
  each variant's `s` (plot-replicate logit slope of its pool frequency over generations, minor allele) minus the median
  `s` of SNPs in its own cell of 10 starting-frequency × 5 carrier-climate quantile bins (≥ 20 SNPs per cell); SNPs
  polarised to their minor allele the same way. Event pool frequency = sum of its records' (capped at 1).
- **Per-variant classification** (`_sv_purging_classify.py`, same settings): fraction of gardens with a negative
  residual (≥ 25 gardens), sign test, Spearman and linear slope against garden bio1; origin labels from the minor
  allele's carriers (`nonsnp_event_units.npz`: `ncalc` / `ncalw` / `b1cal` for the called founders).
- **Context** (`_sv_purging_annotate.py`, `SV_TAG=_event2_minor`) for indels; SVs take the catalogue's.
- **Spectra** (`_sv_sfs_context_origin.py`, `SV_UNIT=event COUNT=minor`): project context rule (promoter ≤ 1 kb).
- Jobs: `_submit_purging_minor.sh`."""

nb = new_notebook(cells=[
    new_markdown_cell(md_title), new_code_cell(code_setup),
    new_markdown_cell(md_check), new_code_cell(code_check),
    new_markdown_cell(md_main), new_code_cell(code_main),
    new_markdown_cell(md_null), new_code_cell(code_null),
    new_markdown_cell(md_garden), new_code_cell(code_garden),
    new_markdown_cell(md_size), new_code_cell(code_size),
    new_markdown_cell(md_ctx), new_code_cell(code_ctx),
    new_markdown_cell(md_freq), new_code_cell(code_freq),
    new_markdown_cell(md_sfs), new_code_cell(code_sfs), new_markdown_cell(md_sfs_cds), new_code_cell(code_sfs_cds), new_code_cell(code_sfs_purged),
    new_markdown_cell(md_methods),
])
ep = ExecutePreprocessor(timeout=1800, kernel_name="basic", startup_timeout=180)
ep.preprocess(nb, {"metadata": {"path": os.path.dirname(OUT)}})
with open(OUT, "w") as f:
    nbf.write(nb, f)
print(f"[built+executed] {OUT}")
