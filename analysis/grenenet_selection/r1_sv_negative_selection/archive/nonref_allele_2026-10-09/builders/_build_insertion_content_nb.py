#!/usr/bin/env python
"""Build+execute the inserted-sequence content notebook.

What is IN the insertions that are enriched in cold-origin ecotypes -- coding, non-coding,
TE, novel? Two layers:

  §1-2  WHERE the insertion landed, from the TAIR10 GFF (site context). Fully answerable.
  §3    WHAT the inserted sequence is, by lifting it back into a carrier's assembly and
        reading the annotations computed there with full genomic context.
  §4-5  WHAT CLASS of sequence it is -- the project's one content classification: RepeatMasker
        with RepBase (`_te_classify.py`; TE span, main family, divergence) crossed with the genes
        a carrier assembly places inside the insertion (`_sv_gcargo_classes.py`; 8 classes).
        Event-level labels, attached to each record via record -> event_key -> rep_key.

Load-only from `_insertion_genomic_context.py`, `_liftback_to_assemblies.py`,
`_liftback_recover_short.py`, `_annotate_liftback.py`, `_te_classify.py`
(graffite/sv_repeat_class_records.csv, _events.csv) and `_sv_gcargo_classes.py` (sv_event_gcargo.csv).

Plot style matches notebooks/plots/s_nofilter_climate_scatter.png. `basic` env.
"""
import os
import nbformat as nbf
from nbformat.v4 import new_notebook, new_markdown_cell, new_code_cell
from nbconvert.preprocessors import ExecutePreprocessor
from _nb_definitions import definitions

ROOT = "/global/scratch/users/tbellg/kmate"
OUT = f"{ROOT}/analysis/grenenet_selection/notebooks/sv_insertion_content.ipynb"
os.makedirs(os.path.dirname(OUT), exist_ok=True)

md_title = """# What is in the insertions?

`sv_founder_confound.ipynb` established that ecotypes from **colder origins carry more inserted
sequence** (kb of sequence absent from TAIR10/Col-0; rho = -0.542 with origin bio1), and that those
same ecotypes decline as gardens warm. This notebook asks what that sequence actually *is*.

## Two questions, and only one is answerable from the reference

An insertion is sequence present in a founder and **absent from TAIR10**. So the inserted sequence
has no reference coordinates, and the TAIR10 GFF can only say **where it landed**, never what it
contains:

- **§1-2 — where it landed.** Insertion-site context (CDS / UTR / intron / non-coding exon /
  intergenic, plus a TE-overlap flag) from the TAIR10 `genes_transposons` GFF.
- **§3 — what it carries.** Requires the sequence itself. We lift each inserted sequence back into
  the assembly of a founder that carries it -- where it is an *exact substring* -- and read off the
  annotations already computed on those assemblies **with full genomic context**.
- **§4-5 — what class of sequence it is.** The project's one content classification: the inserted
  sequence masked with RepeatMasker against RepBase (TE span, main TE family, its divergence from the
  consensus), crossed with the genes a carrier assembly places inside the insertion -- 8 classes,
  from `TE` to `nothing identified`.

Why lift back rather than annotate the fragments: **Helixer's minimum record length is 25 kbp** and
its land-plant window is 21-107 kbp. Our median insertion is **754 bp**. Running any ab initio gene
finder on the fragments is out-of-domain, not merely less accurate. The 82 assemblies were annotated
properly; this borrows that work.

## Two things that do not transfer from a classic SFS figure

**The x-axis is not derived allele frequency.** This project has no outgroup, so an insertion absent
from Col-0 may be derived, or ancestral with a Col-0 deletion. Frequency here is the ALT
(insertion-present) frequency among called founders. The *cross-class* comparison survives
unpolarized, because whatever polarization error exists is shared across CDS / intron / intergenic --
but the absolute spectrum is not a DAF spectrum.

**No MAC floor.** Every other section of this arm filters MAC>=12. That is wrong here: purifying
selection lives in the rare tail, which that filter removes. All segregating SV insertions are used
(57.5% are private to a single founder)."""

code_setup = r"""
import os
import numpy as np, pandas as pd, matplotlib as mpl, matplotlib.pyplot as plt
from scipy import stats
plt.rcParams.update({'figure.dpi':110,'font.size':8,'axes.linewidth':0.6})

ROOT="/global/scratch/users/tbellg/kmate"
G=f"{ROOT}/analysis/grenenet_selection/r1_sv_negative_selection/results/sv_adaptive"
os.makedirs(f"{G}/plots",exist_ok=True)
FIT="0.35"; ZERO="0.6"
CLS=["CDS","UTR","exon_noncoding","intron","intergenic"]
CCOL={"CDS":"#D55E00","UTR":"#E69F00","exon_noncoding":"#009E73",
      "intron":"#0072B2","intergenic":"0.55"}

def style(ax,axis="both"):
    ax.set_axisbelow(True); ax.grid(color="0.88",lw=0.7,axis=axis)
    for sp in ax.spines.values(): sp.set_visible(False)
def pfmt(p): return f"{p:.1e}" if p<1e-4 else f"{p:.4f}"
def stat(ax,txt,loc=(0.03,0.03)):
    ax.annotate(txt,xy=loc,xycoords="axes fraction",fontsize=9,color="0.3")

D=pd.read_csv(f"{G}/insertion_context.csv")
D["key"]=D.chrom+"|"+D.rec.astype(str)
Z=np.load(f"{G}/insertion_context.npz",allow_pickle=True)
gfrac=dict(zip(Z["genome_frac_keys"].astype(str),Z["genome_frac"]))

A=pd.read_csv(f"{G}/liftback_annotation.csv",dtype={"asm":str},keep_default_na=False)
for c in ("helixer","liftoff","trash","repeat"):
    A[c]=A[c].fillna("")
A["ok"]=A["ok"].astype(str).str.lower().isin(["true","1"])
M=D.merge(A[["key","ok","helixer","liftoff","trash","repeat","cov","ident"]],on="key",how="left")
M["lifted"]=M.ok.fillna(False).astype(bool)

print(f"{len(D):,} SV insertions | {D['size'].sum()/1e6:.1f} Mb of inserted sequence")
print(f"  size: median {D['size'].median():,.0f} bp, p99 {D['size'].quantile(.99):,.0f}, max {D['size'].max():,.0f}")
print(f"  frequency: median {D.freq.median():.4f}; {100*(D.n_alt==1).mean():.1f}% private to one founder")
print(f"  lifted back to an assembly: {int(M.lifted.sum()):,} ({100*M.lifted.mean():.1f}%)")
print(f"\nsite context:\n{D.genic.value_counts().to_string()}")
print(f"\nTE-overlapping sites: {100*D.te_overlap.mean():.1f}%")
"""

md_s1 = """## 1. Where do insertions land, and is the frequency spectrum different by class?

The classic purifying-selection signature: variants in functionally constrained sequence are held at
**lower frequency**, so their cumulative distribution rises faster. Left panel is that comparison
across site classes; right panel asks whether each class is over- or under-represented relative to
the fraction of the genome it occupies."""

code_s1 = r"""
fig,ax=plt.subplots(1,2,figsize=(13,4.8))
style(ax[0])
for c in CLS:
    v=np.sort(D.loc[D.genic==c,"freq"].values)
    ax[0].plot(v,np.arange(1,v.size+1)/v.size,color=CCOL[c],lw=1.8,
               label=f"{c} (n={v.size:,})")
ax[0].set_xlabel("ALT (insertion) frequency among called founders")
ax[0].set_ylabel("cumulative distribution")
ax[0].set_xlim(0,0.5)
ax[0].legend(frameon=False,fontsize=7.5,loc="lower right")
ks=stats.ks_2samp(D.loc[D.genic=="CDS","freq"],D.loc[D.genic=="intergenic","freq"])
stat(ax[0],f"CDS vs intergenic  KS p = {pfmt(ks.pvalue)}")

obs=D.genic.value_counts(normalize=True)
exp={"CDS":gfrac.get("CDS",np.nan),"UTR":gfrac.get("UTR",np.nan),
     "intron":max(gfrac.get("gene",0)-gfrac.get("exon",0),0),
     "exon_noncoding":max(gfrac.get("exon",0)-gfrac.get("CDS",0)-gfrac.get("UTR",0),0),
     "intergenic":max(1-gfrac.get("gene",0),0)}
style(ax[1],axis="x")
yy=np.arange(len(CLS))[::-1]
lfc=[np.log2(obs.get(c,np.nan)/exp[c]) if exp[c]>0 else np.nan for c in CLS]
ax[1].axvline(0,color=ZERO,lw=0.8,ls=":")
ax[1].barh(yy,lfc,color=[CCOL[c] for c in CLS],alpha=0.85,height=0.6,linewidth=0)
ax[1].set_yticks(yy); ax[1].set_yticklabels(CLS,fontsize=8)
ax[1].set_xlabel("log2 (observed / genome fraction)")
fig.tight_layout(); fig.savefig(f"{G}/plots/ins_site_context.png",dpi=130,bbox_inches="tight"); plt.show()

print("class            n        %      median freq   median size   genome frac   log2 obs/exp")
for c in CLS:
    s=D[D.genic==c]
    print(f"{c:<15}{len(s):>8,}{100*len(s)/len(D):>8.1f}{s.freq.median():>14.4f}"
          f"{s['size'].median():>14,.0f}{exp[c]:>14.3f}{np.log2(obs.get(c,np.nan)/exp[c]):>14.2f}")
for c in CLS:
    if c=="intergenic": continue
    k=stats.ks_2samp(D.loc[D.genic==c,"freq"],D.loc[D.genic=="intergenic","freq"])
    print(f"  {c} vs intergenic: KS p={k.pvalue:.2e}")
"""

md_s2 = """## 2. Insertions carried by cold-origin ecotypes

For each insertion, the **mean origin bio1 of the founders that carry it** -- carrier sets plus
founder origins, no experimental data.

> ### A trap this section has to handle
> `carrier_bio1` is **mathematically coupled to allele frequency**. A singleton has one carrier, so
> its value is that founder's origin exactly -- an extreme. A common insertion averages many carriers
> and regresses to the panel mean. So a naive quartile split preferentially pulls singletons into
> both tails, and any frequency comparison between the groups is confounded *by construction*.
>
> Panel A shows the coupling directly (carrier_bio1 SD collapses as carrier count rises). Panel B is
> therefore **frequency-matched**: cold and warm are split *within* carrier-count strata, so the
> comparison is like-for-like. The unmatched numbers are printed for contrast and should not be
> quoted."""

code_s2 = r"""
STRATA=[(1,1),(2,3),(4,7),(8,20),(21,10**6)]
def split(df):
    q=df.carrier_bio1.quantile([.25,.75])
    g=np.where(df.carrier_bio1<=q.iloc[0],"cold",np.where(df.carrier_bio1>=q.iloc[1],"warm","mid"))
    return df.assign(grp=g)

# frequency-matched group assignment, kept on D so section 3 inherits the SAME matching
D["carrier_grp"]="mid"
for a,b in STRATA:
    sel=(D.n_alt>=a)&(D.n_alt<=b)
    q=D.loc[sel,"carrier_bio1"].quantile([.25,.75])
    D.loc[sel,"carrier_grp"]=np.where(D.loc[sel,"carrier_bio1"]<=q.iloc[0],"cold-carrier",
                             np.where(D.loc[sel,"carrier_bio1"]>=q.iloc[1],"warm-carrier","mid"))
GC={"cold-carrier":"#0072B2","warm-carrier":"#D55E00"}

labs=[f"{a}" if a==b else (f"{a}-{b}" if b<10**5 else f"{a}+") for a,b in STRATA]
sds=[D.loc[(D.n_alt>=a)&(D.n_alt<=b),"carrier_bio1"].std() for a,b in STRATA]
ns=[int(((D.n_alt>=a)&(D.n_alt<=b)).sum()) for a,b in STRATA]
tec,tew,cc,cw=[],[],[],[]
for a,b in STRATA:
    t=split(D[(D.n_alt>=a)&(D.n_alt<=b)]); t=t[t.grp!="mid"]
    tec.append(100*t.loc[t.grp=="cold","te_overlap"].mean())
    tew.append(100*t.loc[t.grp=="warm","te_overlap"].mean())
    comp=pd.crosstab(t.grp,t.genic,normalize="index")*100
    cc.append(comp.loc["cold","CDS"]); cw.append(comp.loc["warm","CDS"])

fig,ax=plt.subplots(1,3,figsize=(15,4.6))
x=np.arange(len(STRATA)); w=0.38
style(ax[0],axis="y")
ax[0].bar(x,sds,color="0.55",width=0.6,linewidth=0)
ax[0].set_xticks(x); ax[0].set_xticklabels(labs,fontsize=8)
ax[0].set_xlabel("carriers of the insertion (n_alt)")
ax[0].set_ylabel("SD of carrier-mean origin bio1")
stat(ax[0],"extreme values are singletons by construction")

for a_,vals_c,vals_w,yl,note in ((ax[1],tec,tew,"% of sites overlapping an annotated TE",
                                  "cold > warm in every stratum"),
                                 (ax[2],cc,cw,"% of that group's insertions in CDS",
                                  "direction flips across strata")):
    style(a_,axis="y")
    a_.bar(x-w/2,vals_c,width=w,color="#0072B2",alpha=0.85,label="cold-carrier",linewidth=0)
    a_.bar(x+w/2,vals_w,width=w,color="#D55E00",alpha=0.85,label="warm-carrier",linewidth=0)
    a_.set_xticks(x); a_.set_xticklabels(labs,fontsize=8)
    a_.set_xlabel("carriers of the insertion (n_alt)"); a_.set_ylabel(yl)
    a_.legend(frameon=False,fontsize=8); stat(a_,note)
fig.tight_layout(); fig.savefig(f"{G}/plots/ins_carrier_climate.png",dpi=130,bbox_inches="tight"); plt.show()

print("COUPLING CHECK -- SD of carrier-mean origin bio1 by carrier count:")
for l,sd,n in zip(labs,sds,ns): print(f"  n_alt {l:<6} n={n:>7,}  sd={sd:.2f}")
u=split(D); u=u[u.grp!="mid"]
print("\nUNMATCHED split (CONFOUNDED -- for contrast, do not quote):")
print(f"  median freq  cold {u.loc[u.grp=='cold','freq'].median():.4f}   warm {u.loc[u.grp=='warm','freq'].median():.4f}")
print(f"  pct private  cold {100*(u.loc[u.grp=='cold','n_alt']==1).mean():.1f}    warm {100*(u.loc[u.grp=='warm','n_alt']==1).mean():.1f}")
print("\nFREQUENCY-MATCHED (the valid comparison):")
print(f"  {'stratum':<10}{'n':>9}{'TE cold':>10}{'TE warm':>10}{'CDS cold':>10}{'CDS warm':>10}")
for l,n,tc,tw,c1,c2 in zip(labs,ns,tec,tew,cc,cw):
    print(f"  {l:<10}{n:>9,}{tc:>10.1f}{tw:>10.1f}{c1:>10.2f}{c2:>10.2f}")
print("\n  TE overlap: cold > warm in %d/%d strata (consistent -> credible)"%(
      sum(1 for a,b in zip(tec,tew) if a>b),len(tec)))
print("  CDS share : cold > warm in %d/%d strata (flips -> not a signal)"%(
      sum(1 for a,b in zip(cc,cw) if a>b),len(cc)))
"""

md_s3 = """## 3. What the inserted sequence carries

Each inserted sequence is aligned back into the assembly of a founder that carries it -- where it is
an exact substring, so this is a lookup, not a fuzzy search -- and intersected with the annotations
computed on that assembly:

| track | what it answers |
|---|---|
| **Helixer** (de novo) | does it carry a predicted gene, *including one absent from Col-0*? |
| **Liftoff TAIR10** | does it overlap a **known** Col-0 gene, i.e. a duplication? |
| **TRASH v2** | is it satellite / tandem repeat? |
| repeat compartment | centromere / telomere / rDNA / **organellar** |

> The track named `02_annotation_RepeatMasker` is **not** a TE-family annotation despite its name --
> it contains only centromere, telomere, 45S/5S rDNA, chloroplast, mitochondria and N_stretch. TE
> family calls come from the dedicated RepeatMasker run on the inserted sequences (§4). What this
> track does give for free is the **organellar-contamination screen**."""

code_s3 = r"""
L=M[M.lifted].copy()
L["carrier_grp"]=L.key.map(D.set_index("key").carrier_grp)   # frequency-matched split from section 2
for c in ("helixer","liftoff","trash","repeat"):
    L[c+"_hit"]=L[c].astype(str).str.len()>0

fig,ax=plt.subplots(1,3,figsize=(15,4.6))
style(ax[0],axis="y")
cats=[("helixer_hit","de novo gene\n(Helixer)","#D55E00"),
      ("liftoff_hit","known Col-0 gene\n(Liftoff)","#0072B2"),
      ("trash_hit","satellite / tandem\n(TRASH)","#009E73"),
      ("repeat_hit","repeat compartment","0.55")]
ax[0].bar(range(4),[100*L[c].mean() for c,_,_ in cats],
          color=[c for _,_,c in cats],alpha=0.85,width=0.6,linewidth=0)
ax[0].set_xticks(range(4)); ax[0].set_xticklabels([l for _,l,_ in cats],fontsize=7)
ax[0].set_ylabel("% of lifted insertions")

style(ax[1])
for g,c in GC.items():
    v=L[L.carrier_grp==g]
    ax[1].bar([i+(0.5 if g=="warm-carrier" else -0.5)*0.38 for i in range(4)],
              [100*v[cc].mean() for cc,_,_ in cats],width=0.38,color=c,alpha=0.85,
              label=g,linewidth=0)
ax[1].set_xticks(range(4)); ax[1].set_xticklabels([l for _,l,_ in cats],fontsize=7)
ax[1].set_ylabel("% of that group's lifted insertions")
ax[1].legend(frameon=False,fontsize=8)
style(ax[1],axis="y")

style(ax[2])
drop=M[(~M.lifted)]
ax[2].hist([np.log10(L["size"]),np.log10(drop["size"])],bins=40,
           color=["#0072B2","0.7"],label=[f"lifted (n={len(L):,})",f"not lifted (n={len(drop):,})"],
           density=True,histtype="stepfilled",alpha=0.65,linewidth=0)
ax[2].set_xlabel("log10 insertion size (bp)"); ax[2].set_ylabel("density")
ax[2].legend(frameon=False,fontsize=8)
stat(ax[2],f"median  lifted {L['size'].median():,.0f} bp   not lifted {drop['size'].median():,.0f} bp")
fig.tight_layout(); fig.savefig(f"{G}/plots/ins_cargo.png",dpi=130,bbox_inches="tight"); plt.show()

print(f"lifted {len(L):,} of {len(M):,} ({100*len(L)/len(M):.1f}%)")
for c,l,_ in cats:
    print(f"  {l.replace(chr(10),' '):<32} {int(L[c].sum()):>8,}  ({100*L[c].mean():>5.1f}%)")
print("\ncargo x site-context (% of lifted, rows = site class):")
print((pd.crosstab(L.genic,L.helixer_hit,normalize="index")*100).round(1).to_string())
print("\nrepeat-compartment breakdown (organellar screen):")
rc=L.loc[L.repeat_hit,"repeat"].value_counts()
print(rc.head(10).to_string())
org=L.repeat.astype(str).str.contains("chloroplast|mitochondria").sum()
print(f"\norganellar (chloroplast/mito): {org:,} = {100*org/len(L):.2f}% of lifted")
"""

md_s4 = """## 4. What class of sequence -- TE content and carried genes

Section 3 read the carrier assembly's annotation tracks one at a time. This section uses the project's
one content classification of SV sequence, the same one every other notebook uses:

- **TE content** -- the inserted sequence masked with RepeatMasker against RepBase (`_te_classify.py`,
  GraffiTE's masking protocol): the fraction masked as TE (`span_te`), the TE family covering most of it,
  and that family's divergence from its RepBase consensus.
- **Carried genes** -- read from the annotation of a carrier's assembly (`_sv_gcargo_classes.py`): a
  TAIR10 gene with >= 50% of its CDS inside the insertion (Liftoff), or a Helixer-only gene whose protein
  matches a non-TE Col-0 gene. TE-derived "genes" never count.

Crossed, they give 8 classes (`cls` of `sv_event_gcargo.csv`): `TE` (no gene, >= 50% TE), `partial TE`
(no gene, TE > 0 and < 50%), four gene classes (a known or an unannotated gene, with or without TE),
`simple repeat` (no gene, no TE, some simple repeat / low complexity) and `nothing identified`. Line plots
pool the four gene classes into **carries a gene** (`cls5`, the 5 groups of the main figures).

**Unit.** The classes are per Truvari event, from the event's representative sequence; each insertion
record here takes its event's class (record -> `event_key` -> `rep_key` -> class).

> ### Two absences that are not biology
> - `nothing identified` means *no library hit*, and a short sequence has little room for one, so its
>   share falls with length. Panel A is the check: read the class composition **within a size bin**,
>   never pooled.
> - Genes are called only for insertions placed in a carrier assembly. An insertion that was not placed
>   (`gene_called` = False) is classed by TE content alone, so the gene classes are a floor."""

code_s4 = r"""
import re
CARGO=["TE","partial TE","known gene + TE","unannotated gene + TE","known gene, no TE","unannotated gene, no TE",
       "simple repeat","nothing identified"]                     # display order of sv_event_gcargo.csv `cls`
KCOL={"TE":"#B04A00","partial TE":"#E8BE97","known gene + TE":"#5E7F46","unannotated gene + TE":"#D48241",
      "known gene, no TE":"#1F3315","unannotated gene, no TE":"#C9A227","simple repeat":"#8C8C8C",
      "nothing identified":"#BDBDBD"}
GRP5=["TE","partial TE","carries a gene","simple repeat","nothing identified"]   # `cls5`: the gene classes pooled
G5COL={"TE":"#B04A00","partial TE":"#E8BE97","carries a gene":"#5E7F46","simple repeat":"#8C8C8C",
       "nothing identified":"#BDBDBD"}
TEC=["TE","partial TE","known gene + TE","unannotated gene + TE"]                # the classes with TE sequence
SZB=[0,100,300,1000,3000,10000,10**9]
SZL=["<100","100-300","300-1k","1k-3k","3k-10k",">10k"]

# record -> its Truvari event -> the event's representative -> content class
RR=pd.read_csv(f"{G}/graffite/sv_repeat_class_records.csv",usecols=["key","event_key"])
EV=pd.read_csv(f"{G}/graffite/sv_repeat_class_events.csv",usecols=["event_key","rep_key","top_family","top_div"])
GG=pd.read_csv(f"{G}/sv_event_gcargo.csv",usecols=["key","cls","cls5","gene_kind","gene_called","span_te"]
               ).rename(columns={"key":"rep_key"})
GG["gene_kind"]=GG.gene_kind.fillna("")
X=RR.merge(EV,on="event_key",how="left").merge(GG,on="rep_key",how="left").drop(columns="rep_key")
D=D.merge(X,on="key",how="left")
print(f"insertion records without a content class: {int(D.cls.isna().sum()):,} of {len(D):,}")
def fam(f):   # one name per family: internal (_I), LTR and TAIR10-copy (_AT#TE#####) entries merged, as sv_insertion_cargo_repeatmasker.ipynb
    f=re.sub(r"_AT\dTE\d+$","",str(f)); return re.sub(r"(_I|-I|_LTR|-LTR|LTR|_INT)$","",f)
D["family"]=np.where(D.cls=="TE",D.top_family.fillna("").map(fam),"")
D["gene_called"]=D.gene_called.fillna(False).astype(bool)
D["szbin"]=pd.cut(D["size"],SZB,labels=SZL)

fig,ax=plt.subplots(1,3,figsize=(15,4.6))

# A -- class share vs insertion length: the library-power check
style(ax[0],axis="y")
sh=(pd.crosstab(D.szbin,D.cls,normalize="index")*100).reindex(columns=CARGO).fillna(0)
bot=np.zeros(len(SZL))
for c in CARGO:
    ax[0].bar(np.arange(len(SZL)),sh[c].values,bottom=bot,width=0.7,color=KCOL[c],
              alpha=0.9,label=c,linewidth=0)
    bot+=sh[c].values
ax[0].set_xticks(np.arange(len(SZL))); ax[0].set_xticklabels(SZL,fontsize=7.5,rotation=20,ha="right")
ax[0].set_xlabel("insertion size (bp)"); ax[0].set_ylabel("% of insertions in that size bin")
ax[0].set_ylim(0,100)
ax[0].legend(frameon=False,fontsize=6.5,ncol=2,loc="upper center",bbox_to_anchor=(0.5,-0.18))

# B -- which TE families (TE class, main RepBase family)
style(ax[1],axis="x")
fam_=D.loc[D.cls=="TE","family"].value_counts().head(15)[::-1]
ax[1].barh(np.arange(len(fam_)),fam_.values,color=KCOL["TE"],alpha=0.9,height=0.65,linewidth=0)
ax[1].set_yticks(np.arange(len(fam_))); ax[1].set_yticklabels(fam_.index,fontsize=7)
ax[1].set_xlabel("TE-class insertions with that main RepBase family")
stat(ax[1],f"{D.loc[D.cls=='TE','family'].nunique()} families total",loc=(0.45,0.03))

# C -- frequency-matched cold/warm, TE class
style(ax[2],axis="y")
w=0.38; x=np.arange(len(STRATA))
labs=[f"{a}" if a==b else (f"{a}-{b}" if b<10**5 else f"{a}+") for a,b in STRATA]
tc,tw=[],[]
for a,b in STRATA:
    t=D[(D.n_alt>=a)&(D.n_alt<=b)]
    tc.append(100*(t.loc[t.carrier_grp=="cold-carrier","cls"]=="TE").mean())
    tw.append(100*(t.loc[t.carrier_grp=="warm-carrier","cls"]=="TE").mean())
ax[2].bar(x-w/2,tc,width=w,color=GC["cold-carrier"],alpha=0.85,label="cold-carrier",linewidth=0)
ax[2].bar(x+w/2,tw,width=w,color=GC["warm-carrier"],alpha=0.85,label="warm-carrier",linewidth=0)
ax[2].set_xticks(x); ax[2].set_xticklabels(labs,fontsize=8)
ax[2].set_xlabel("carriers of the insertion (n_alt)")
ax[2].set_ylabel("% of that group's insertions in the TE class")
ax[2].legend(frameon=False,fontsize=8)
stat(ax[2],"cold > warm in %d/%d strata"%(sum(1 for a,b in zip(tc,tw) if a>b),len(tc)))
fig.tight_layout(); fig.savefig(f"{G}/plots/ins_content_class.png",dpi=130,bbox_inches="tight"); plt.show()

n=len(D)
print("content class                n        %     median size   median freq   % private")
for c in CARGO:
    s=D[D.cls==c]
    print(f"  {c:<24}{len(s):>8,}{100*len(s)/n:>8.1f}{s['size'].median():>14,.0f}"
          f"{s.freq.median():>14.4f}{100*(s.n_alt==1).mean():>12.1f}")
print(f"\nany TE sequence (the four TE classes): {100*D.cls.isin(TEC).mean():.1f}%   "
      f"| sites overlapping an annotated TE: {100*D.te_overlap.mean():.1f}%")
print(f"not placed in any carrier assembly (no gene call, classed by TE alone): {100*(~D.gene_called).mean():.1f}%")
print("\nclass share (%) by insertion size -- the library-power check:")
print(sh.round(1).to_string())
print("\nsite context x content class (% of row):")
print((pd.crosstab(D.genic,D.cls,normalize="index")*100).reindex(columns=CARGO).fillna(0).round(1).to_string())
print("\nFREQUENCY-MATCHED TE-class share:")
print(f"  {'stratum':<10}{'cold':>9}{'warm':>9}")
for l,c1,c2 in zip(labs,tc,tw): print(f"  {l:<10}{c1:>9.1f}{c2:>9.1f}")
"""

md_s4b = """### How the content classes differ

Three views of the same table, because the classes are not interchangeable:

- **Left** applies section 1's purifying-selection test to *cargo* instead of *site* (the 5 groups).
  If the cargo mattered for fitness, the groups would separate here.
- **Middle** crosses the 8 classes against where the insertion landed.
- **Right** is the divergence of the main TE family's hits from their RepBase consensus, for the
  classes that carry TE sequence -- a rough **age proxy**: a recently transposed copy has had little
  time to diverge, so it sits near 0%."""

code_s4b = r"""
fig,ax=plt.subplots(1,3,figsize=(15,4.6))

# A -- frequency spectrum by content group: the section-1 test, applied to cargo
style(ax[0])
for c in GRP5:
    v=np.sort(D.loc[D.cls5==c,"freq"].values)
    ax[0].plot(v,np.arange(1,v.size+1)/v.size,color=G5COL[c],lw=1.8,label=f"{c} (n={v.size:,})")
ax[0].set_xlabel("ALT (insertion) frequency among called founders")
ax[0].set_ylabel("cumulative distribution"); ax[0].set_xlim(0,0.3)
ax[0].legend(frameon=False,fontsize=7,loc="lower right")
k=stats.ks_2samp(D.loc[D.cls5=="TE","freq"],D.loc[D.cls5=="carries a gene","freq"])
stat(ax[0],f"TE vs carries a gene  KS p = {pfmt(k.pvalue)}",loc=(0.30,0.35))

# B -- content composition by where the insertion landed
style(ax[1],axis="y")
comp=(pd.crosstab(D.genic,D.cls,normalize="index")*100).reindex(columns=CARGO).fillna(0).reindex(CLS)
bot=np.zeros(len(CLS))
for c in CARGO:
    ax[1].bar(np.arange(len(CLS)),comp[c].values,bottom=bot,width=0.7,color=KCOL[c],
              alpha=0.9,label=c,linewidth=0)
    bot+=comp[c].values
ax[1].set_xticks(np.arange(len(CLS))); ax[1].set_xticklabels(CLS,fontsize=7,rotation=20,ha="right")
ax[1].set_ylabel("% of insertions landing in that class"); ax[1].set_ylim(0,100)

# C -- divergence of the main TE family from its consensus: a proxy for how long ago the copy arose
style(ax[2])
for c in TEC:
    v=np.sort(D.loc[(D.cls==c)&D.top_div.notna(),"top_div"].values)
    if v.size==0: continue
    ax[2].plot(v,np.arange(1,v.size+1)/v.size,color=KCOL[c],lw=1.8,label=f"{c} (n={v.size:,})")
ax[2].set_xlabel("divergence of the main TE family from its RepBase consensus (%)")
ax[2].set_ylabel("cumulative distribution")
ax[2].legend(frameon=False,fontsize=7,loc="lower right")
stat(ax[2],"left = recent copy, right = diverged",loc=(0.03,0.90))
fig.tight_layout(); fig.savefig(f"{G}/plots/ins_content_classes.png",dpi=130,bbox_inches="tight"); plt.show()

print("content class            median freq   median TE div   median size")
for c in CARGO:
    s=D[D.cls==c]
    print(f"  {c:<24}{s.freq.median():>10.4f}{s.top_div.median():>16.1f}{s['size'].median():>14,.0f}")
"""

md_s5 = """## 5. Which elements, and does the TE discount actually bite?

Two questions the content table raises but cannot answer on its own.

**Is the cold-origin TE excess driven by particular families?** Section 4 compares the TE-class share
of cold- and warm-carrier insertions within frequency-matched strata. A difference could be a few
families expanding, or a broad compositional shift. Panel A tests each main family of the `TE` class
with >=300 frequency-matched insertions against the class-wide cold:warm base rate,
Bonferroni-corrected. Family names merge RepBase's internal, LTR and TAIR10-copy entries, as in
`sv_insertion_cargo_repeatmasker.ipynb`.

**Does the ab initio gene-finder caveat bite?** Section 3 flagged that Helixer hallucinates genes
inside retrotransposon *gag*/*pol* ORFs, which would inflate its de novo gene rate *specifically in
the TE fraction*. Panel B is that rate by content class. The `TE` class carries no non-TE gene by
construction, so a Helixer gene there is a TE ORF or an edge overlap -- the caveat, measured. The
gene classes are partly *defined* by Helixer-only genes and sit high by construction; compare `TE`
with the other no-gene classes, not with them."""

code_s5 = r"""
L["cls"]=L.key.map(D.set_index("key").cls)   # D gained `cls` in section 4, after L was built

TEB=D[D.cls=="TE"]
sub=TEB[TEB.carrier_grp!="mid"]
base=(sub.carrier_grp=="cold-carrier").mean()
ct=pd.crosstab(sub.family,sub.carrier_grp)
ct=ct[ct.sum(axis=1)>=300]
ct["p"]=[stats.binomtest(int(r[0]),int(r[0]+r[1]),base).pvalue
         for r in ct[["cold-carrier","warm-carrier"]].itertuples(index=False)]
ct["p_bonf"]=(ct.p*len(ct)).clip(upper=1)
ct["log2_cw"]=np.log2((ct["cold-carrier"]+1)/(ct["warm-carrier"]+1))
ct=ct.sort_values("log2_cw")

fig,ax=plt.subplots(1,3,figsize=(15,4.8))

# A -- is the cold excess carried by particular families, or is it broad?
style(ax[0],axis="x")
sig=ct.p_bonf<0.05
ax[0].barh(np.arange(len(ct)),ct.log2_cw.values,height=0.7,linewidth=0,
           color=np.where(sig,KCOL["TE"],"0.72"))
ax[0].axvline(0,color=ZERO,lw=0.8,ls=":")
ax[0].set_yticks(np.arange(len(ct))); ax[0].set_yticklabels(ct.index,fontsize=6)
ax[0].set_xlabel("log2 (cold-carrier / warm-carrier), frequency-matched")
stat(ax[0],f"{int((ct.log2_cw>0).sum())}/{len(ct)} families cold-skewed\n"
           f"{int(sig.sum())} Bonferroni-significant",loc=(0.55,0.06))

# B -- the TE discount on the Helixer de novo gene rate
style(ax[1],axis="y")
hx=L.groupby("cls").helixer_hit.mean().reindex(CARGO)*100
ax[1].bar(np.arange(len(CARGO)),hx.values,width=0.62,
          color=[KCOL[c] for c in CARGO],alpha=0.9,linewidth=0)
ax[1].axhline(100*L.helixer_hit.mean(),color=ZERO,lw=0.9,ls="--")
ax[1].set_xticks(np.arange(len(CARGO)))
ax[1].set_xticklabels(CARGO,fontsize=6.5,rotation=30,ha="right")
ax[1].set_ylabel("% carrying a Helixer de novo gene")
stat(ax[1],f"dashed = overall {100*L.helixer_hit.mean():.1f}%",loc=(0.45,0.93))

# C -- ATCOPIA78/ONSEN against the rest of the TE class
style(ax[2])
for nm,msk,c in (("ATCOPIA78 (ONSEN)",TEB.family=="ATCOPIA78","#D55E00"),
                 ("all other TE class",TEB.family!="ATCOPIA78","0.6")):
    v=np.sort(TEB.loc[msk&TEB.top_div.notna(),"top_div"].values)
    ax[2].plot(v,np.arange(1,v.size+1)/v.size,color=c,lw=1.9,label=f"{nm} (n={v.size:,})")
ax[2].set_xlabel("divergence of the main TE family from its RepBase consensus (%)")
ax[2].set_ylabel("cumulative distribution")
ax[2].legend(frameon=False,fontsize=7.5,loc="lower right")
o=TEB[TEB.family=="ATCOPIA78"]
stat(ax[2],f"median divergence {o.top_div.median():.1f}% vs {TEB.loc[TEB.family!='ATCOPIA78','top_div'].median():.1f}%\n"
           f"median size {o['size'].median():,.0f} bp",loc=(0.03,0.88))
fig.tight_layout(); fig.savefig(f"{G}/plots/ins_te_families.png",dpi=130,bbox_inches="tight"); plt.show()

print(f"per-family cold/warm, frequency-matched (TE class; base cold fraction {base:.3f}, families with n>=300):")
print(f"  cold-skewed {int((ct.log2_cw>0).sum())}/{len(ct)}")
print(f"  Bonferroni-significant: {int(sig.sum())}")
print(ct.loc[sig,["cold-carrier","warm-carrier","log2_cw","p_bonf"]].round(4).to_string())
print("\nHelixer de novo gene rate by content class (lifted only):")
print((L.groupby("cls").agg(n=("helixer_hit","size"),pct=("helixer_hit",lambda s:100*s.mean()))
       .reindex(CARGO).round(1)).to_string())
print(f"\n  overall {100*L.helixer_hit.mean():.1f}%  |  excluding the TE class "
      f"{100*L.loc[L.cls!='TE','helixer_hit'].mean():.1f}%")
print(f"\nATCOPIA78 (ONSEN): n={len(o):,}, median divergence {o.top_div.median():.1f}%, "
      f"median size {o['size'].median():,.0f} bp, median freq {o.freq.median():.4f}")
"""

md_close = """## 6. Summary and what is still open

### Established
- Insertion **sites** are classified for all 172,220 insertions, with no MAC floor, so the rare tail
  that carries any purifying signal is intact.
- **73-90% lift back** into a carrier assembly at >=80% coverage and >=95% identity, confirming the
  inserted sequence is an exact substring of the assembly it came from.
- The **organellar screen is clean** -- chloroplast + mitochondrial insertions are a fraction of a
  percent, so the pangenome-singleton contamination worry does not bite here.

### Cargo -- read off §4-5
The first version of this notebook answered the cargo questions with a BLAST-vs-TAIR10 classification
that the project has retired in favour of the one RepeatMasker + carrier-gene classification used
here. The questions stand; the numbers are in the §4-5 output.
- **How much of the cargo is TE?** The share of insertions in the four classes with TE sequence,
  against the 30.4% of insertion *sites* that overlap an annotated TE (section 2, printed together in
  §4). A sequence share well above the site share means elements landing outside existing TE
  annotation, as expected for recent transposition.
- **How much carries a gene?** The four gene classes -- a floor, since unplaced insertions get no gene
  call.
- **Is the cold-origin excess a TE excess, and is it broad?** §4 panel C (TE-class share, cold vs warm,
  within frequency-matched strata) and §5 panel A (how many families are cold-skewed, how many survive
  Bonferroni).
- **ATCOPIA78 / ONSEN.** §5 panel C compares its divergence from the RepBase consensus with the rest
  of the TE class. ATCOPIA78 is ONSEN, the heat-activated retrotransposon; cold-origin founders
  carrying more copies is not what a naive reading predicts, and nothing here tests activation.
  `sv_insertion_cargo_repeatmasker.ipynb` (§7.3) treats it at the event level.
- **Does cargo class predict frequency the way site class does?** §4b panel A against the
  CDS/intergenic gradient of section 1.

### Two caveats that bound the gene numbers
1. **"Overlaps a Helixer gene" is not "carries a gene."** An insertion can clip the edge of a
   predicted gene. The section-3 percentage is an upper bound until the overlap *fraction* is
   computed. The gene classes of §4 use a carried-gene rule (>= 50% of the CDS inside) instead.
2. **The ab initio TE-ORF worry is tested in §5 panel B.** If Helixer read retrotransposon
   *gag*/*pol* as coding, the `TE` class would show a Helixer rate at or above the overall rate; if
   it is the lowest of the no-gene classes, the overall rate is if anything deflated by the TE
   fraction, not inflated by it. Caveat 1 still bounds the number from above.

### Not yet done
- **Tandem repeats** beyond TRASH, via ULTRA (TRF mis-annotates >30% on AT-rich genomes).
- **The beta split.** The per-variant climate slope exists only for the MAC>=12 subset and is indexed
  by the AF-store column order, not panel record order. Joining it needs an ordinal two-pointer walk,
  **not** a `chrom:pos` join -- 2.14% of arch3 positions carry multiple records and a position join
  silently matches the wrong allele. Deliberately deferred rather than done wrongly.
- **The long tail.** Insertions above ~20 kb (p99 = 19.8 kb, max 291 kb) are more plausibly
  segmental duplications or mis-assemblies than insertions, and should be analysed separately."""

nb = new_notebook(cells=[
    new_markdown_cell(md_title), new_markdown_cell(definitions("frame", "unit", "pa", "region", "content", "freq")), new_code_cell(code_setup),
    new_markdown_cell(md_s1), new_code_cell(code_s1),
    new_markdown_cell(md_s2), new_code_cell(code_s2),
    new_markdown_cell(md_s3), new_code_cell(code_s3),
    new_markdown_cell(md_s4), new_code_cell(code_s4),
    new_markdown_cell(md_s4b), new_code_cell(code_s4b),
    new_markdown_cell(md_s5), new_code_cell(code_s5),
    new_markdown_cell(md_close),
])
ep = ExecutePreprocessor(timeout=3600, kernel_name="basic", startup_timeout=180)
ep.preprocess(nb, {"metadata": {"path": os.path.dirname(OUT)}})
with open(OUT, "w") as f:
    nbf.write(nb, f)
print(f"[built+executed] {OUT}")
