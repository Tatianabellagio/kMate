#!/usr/bin/env python
"""Build+execute `sv_main_figures.ipynb`: the main figures of the SV-selection paper, SVs POOLED and frequency-based.

An SV is a presence/absence polymorphism of a segment; insertion vs deletion only records which allele Col-0 carries.
So every panel pools insertions and deletions, and every frequency-based quantity uses the MINOR allele (the allele at
frequency <= 0.5 among the called founders), never the non-Col-0 allele. One source per quantity:
  events, location, content   sv_event_catalog.csv (context at the flanks), sv_event_gcargo.csv (cls / cls5, span_te)
  founder spectra             catalog carriers / called for SVs; classic_sfs.npz for the SNP classes
  genomic length per region   context_genome_share.csv (`_context_genome_share.py`, the same layers)
  burden model                the reported model on minor-allele burdens (final_models_pooled_all, *_minor)
  founder burden + fitness    founder_burden_event_minor.csv; founder_site_dh.npz
  garden frequencies          garden_af_event.npz (`_sv_garden_af.py`: kMate pool frequencies + minor-allele fields)
`basic` env. (The previous by-kind version is in git history.)
"""
import os
import nbformat as nbf
from nbformat.v4 import new_notebook, new_markdown_cell, new_code_cell
from nbconvert.preprocessors import ExecutePreprocessor
from _nb_definitions import definitions

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "notebooks", "sv_main_figures.ipynb")

md_title = """# Selection on structural variants — main figures

Three figures, one per question:

1. **Figure 1** — in the 231 founders, SVs carry the signature of purifying selection, strongest in coding sequence.
2. **Figure 2** — in GrENE-Net, carrying coding SVs costs founders fitness; at the level of the variants, the minor
   alleles of coding SVs are followed against matched SNPs.
3. **Figure 3** — which coding SVs: by what they carry.

**SVs are pooled and frequency-based throughout.** An SV is a presence/absence polymorphism of a segment; whether it is
called an insertion or a deletion only records which allele Col-0 carries. So insertions and deletions are pooled in
every panel, and every frequency-based quantity follows the **minor allele** (the allele at frequency ≤ 0.5 among the
founders called at the event), never the non-Col-0 allele: the folded spectra, the founder burden and the GrENE-Net
loads alike. Unit: the SV **event** (Truvari-collapsed alleles); called in ≥ 90% of the 231 founders throughout;
≥ 2 non-Col-0 carriers for the burden and GrENE-Net panels, singletons included in the spectra (Figure 1a–b, 3a).
Location: an SV is located by its two flanking bases, first match wins: CDS > UTR > intron > reference TE > promoter
(≤ 1 kb upstream) > intergenic (Definitions). Colours: SVs purple, SNPs black, short indels grey."""

code_setup = r"""
import os
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from scipy import stats
import statsmodels.api as sm
plt.rcParams.update({'figure.dpi':120,'font.size':8,'axes.linewidth':0.6,'savefig.bbox':'tight'})
G=os.path.abspath(os.path.join(os.getcwd(),"..","r1_sv_negative_selection","results","sv_adaptive"))
CTX=["CDS","UTR","intron","TE","promoter","intergenic"]
KC={"snp":"0.15","indel":"0.62","sv":"#5B4B8A"}; KL={"snp":"SNPs","indel":"short indels","sv":"SVs"}
def style(ax,axis="both"):
    ax.set_axisbelow(True); ax.grid(color="0.9",lw=0.6,axis=axis)
    for sp in ax.spines.values(): sp.set_visible(False)
def panel(ax,letter): ax.annotate(letter,xy=(-0.12,1.04),xycoords="axes fraction",fontsize=11)
rng=np.random.default_rng(0)
D=pd.read_csv(f"{G}/sv_event_catalog.csv")
GC_=pd.read_csv(f"{G}/sv_event_gcargo.csv",usecols=["key","cls","cls5"]).set_index("key")   # what each event carries
D["cls"]=D.key.map(GC_.cls); D["cls5"]=D.key.map(GC_.cls5)
E=D[D.passes].reset_index(drop=True)                     # the burden / GrENE-Net event set
# founder spectra: SVs from the catalog (carriers c of called k), SNP classes from classic_sfs.npz -- same filter:
# called in >= 90% of founders, segregating, singletons included
SP=D[(D.n_called>=0.9*231)&(D.n_carriers>=1)&(D.n_carriers<=D.n_called-1)]
CS=np.load(f"{G}/classic_sfs.npz")
def ck(name):
    if name.startswith("sv_"):                            # sv_<context> or sv_CDS|<cls5>
        x=name[3:]; ctx,cl=(x.split("|")+[None])[:2]; d=SP[SP.context==ctx]
        if cl: d=d[d.cls5==cl]
        return d.n_carriers.to_numpy(float),d.n_called.to_numpy(float)
    return CS[f"{name}_c"].astype(float),CS[f"{name}_k"].astype(float)
def maf(name): c,k=ck(name); f=c/k; return np.minimum(f,1-f)
def tajD(names):
    # Tajima's D of a class, directly from its variants (no projection); symmetric in c <-> k - c, so it is folded
    names=[names] if isinstance(names,str) else names
    c=np.concatenate([ck(n)[0] for n in names]); k=np.concatenate([ck(n)[1] for n in names])
    h=2*c*(k-c)/(k*(k-1)); n=int(np.median(k)); j=np.arange(1,n); a1=(1/j).sum(); a2=(1/j**2).sum()
    b1=(n+1)/(3*(n-1)); b2=2*(n*n+n+3)/(9*n*(n-1)); c1=b1-1/a1; c2=b2-(n+2)/(a1*n)+a2/a1**2; e1=c1/a1; e2=c2/(a1**2+a2)
    Dt=lambda hh:(hh.sum()-hh.size/a1)/np.sqrt(e1*hh.size+e2*hh.size*(hh.size-1))
    return Dt(h),h,Dt
def tajD_ci(names,B=300):
    d,h,Dt=tajD(names); bs=[Dt(rng.choice(h,h.size)) for _ in range(40 if h.size>20000 else B)]
    return d,np.percentile(bs,2.5),np.percentile(bs,97.5)
pfmt=lambda p: "p < 0.001" if p<=0.001 else f"p = {p:.2g}"
print(f"SV events passing: {len(E):,} ({(E.kind=='ins').sum():,} insertions + {(E.kind=='del').sum():,} deletions, pooled); "
      f"in the spectra (segregating, singletons included): {len(SP):,}")
"""

md_fig1 = """## Figure 1 — Purifying selection on SVs in the founders

**(a)** Folded site-frequency spectra as cumulative distributions of minor-allele frequency (no binning), in coding
sequence (left) and introns (right): SVs (insertions and deletions pooled) against the neutral reference (synonymous
SNPs, dashed) and the known-selected comparator (nonsynonymous SNPs, black). A line above the neutral one = a class
shifted towards rare variants, the footprint of purifying selection. Two-sample Kolmogorov–Smirnov *D* against
synonymous SNPs. **(b)** Tajima's *D* per genomic context, SVs against SNPs of the same context (dumbbells; 95%
bootstrap CI; Δ = SV − SNP), with the synonymous and nonsynonymous SNP references as vertical lines. **(c)** Where
SVs are found: share of SV events in each context divided by the context's share of genomic length (1 = uniform
placement), against SNPs.

*Statistics.* Folded MAF per variant = min(c/k, 1 − c/k), c carriers among k called founders (k ≥ 208 of 231,
1 ≤ c ≤ k − 1; singletons included); folding makes it the same for an insertion and the deletion of the same
segment. Tajima's *D* (Tajima 1989) computed directly from the variants of a class — π = Σ 2c(k − c)/(k(k − 1)),
S = number of variants, sample size = median *k* — with a 95% CI from bootstrap resampling of variants.
**Synonymous SNPs** (the alternate base leaves the amino acid unchanged) are the putatively neutral reference;
**nonsynonymous SNPs** (the amino acid changes, or a stop is gained or lost) the class known to be under purifying
selection; each coding SNP is called from the reference codon and the codon carrying the alternate base (standard
code, TAIR10, `.1` gene models). The stricter 4-fold / 0-fold version gives the same picture (printed below).
*Reading frame (not drawn; printed below):* the share of coding SVs whose length is a multiple of 3, against SVs
elsewhere (1/3 expected by chance), overall and by what the SV carries."""

code_fig1 = r"""
REF=maf("snp_syn")
def ecdf(a,v,**k):
    v=np.sort(v); a.step(np.r_[v[0],v],np.r_[0,np.arange(1,v.size+1)/v.size],where="post",**k)
fig=plt.figure(figsize=(16.5,4.6)); gs_=fig.add_gridspec(1,3,width_ratios=[2.2,1,1],wspace=0.42)
GSH=pd.read_csv(f"{G}/context_genome_share.csv").set_index("context").share.reindex(CTX).to_numpy()
# snp_n = carriers of each SNP's MINOR allele (the `_minor` npz; the non-Col-0 one counted Col-0-polarised carriers)
S=np.load(f"{G}/sv_sfs_context_origin_event_minor.npz"); m=S["snp_n"]>=2; ns=np.bincount(S["snp_ctx"][m],minlength=6); snp_sh=ns/ns.sum(); rs=snp_sh/GSH
TD={name:tajD_ci(name) for name in ["snp_syn","snp_nonsyn","snp_4fold","snp_0fold"]+[f"{k}_{x}" for k in ("snp","sv") for x in CTX]}
order=sorted(CTX,key=lambda x: TD[f"sv_{x}"][0]-TD[f"snp_{x}"][0])
SF=[]
gsa=gs_[0,0].subgridspec(1,2,wspace=0.06); a1=fig.add_subplot(gsa[0,0]); a2=fig.add_subplot(gsa[0,1],sharey=a1)
for a,x,ttl in ((a1,"CDS","coding sequence"),(a2,"intron","introns")):
    style(a); txt=[]
    for name,lab,col,ls,lw in (("snp_syn","synonymous SNPs","0.55","--",1.5),("snp_nonsyn","nonsynonymous SNPs","0.15","-",1.5),(f"sv_{x}","SVs",KC["sv"],"-",2.2)):
        v=maf(name); ks=stats.ks_2samp(v,REF); ecdf(a,v,color=col,ls=ls,lw=lw,label=lab)
        if name!="snp_syn": txt.append((f"{lab}: D = {ks.statistic:.2f}  (n = {v.size:,})",col))
        SF.append(dict(context=x,cls=lab,n=v.size,maf_lt1=(v<0.01).mean(),maf_lt5=(v<0.05).mean(),maf_lt10=(v<0.10).mean(),KS_D=ks.statistic,KS_p=ks.pvalue))
    a.set_xlim(0,0.5); a.set_ylim(0,1.01); a.set_xlabel("minor-allele frequency"); a.set_xticks([0,0.1,0.2,0.3,0.4]+([0.5] if x=="intron" else []))
    a.annotate(ttl,xy=(0.97,0.29),xycoords="axes fraction",ha="right",va="bottom",fontsize=8.5)
    a.annotate("KS vs synonymous SNPs",xy=(0.97,0.22),xycoords="axes fraction",ha="right",va="bottom",fontsize=7,color="0.35")
    for q,(s_,col) in enumerate(txt[::-1]): a.annotate(s_,xy=(0.97,0.14-0.08*q),xycoords="axes fraction",ha="right",va="bottom",fontsize=7,color=col)
a1.set_ylabel("cumulative proportion of variants"); a2.tick_params(labelleft=False); panel(a1,"a")
h_,l_=a1.get_legend_handles_labels(); a1.legend(h_,l_,frameon=False,fontsize=7.2,loc="upper center",bbox_to_anchor=(1.03,-0.15),ncol=3,columnspacing=1.2,handlelength=1.8)
a=fig.add_subplot(gs_[0,1]); style(a,axis="x"); panel(a,"b")
for i,x in enumerate(order):
    s,v_=TD[f"snp_{x}"],TD[f"sv_{x}"]; a.plot([s[0],v_[0]],[i,i],color="0.75",lw=2,zorder=1)
    a.errorbar(s[0],i,xerr=[[s[0]-s[1]],[s[2]-s[0]]],fmt="o",color=KC["snp"],ms=6,capsize=2,zorder=3)
    a.errorbar(v_[0],i,xerr=[[v_[0]-v_[1]],[v_[2]-v_[0]]],fmt="o",color=KC["sv"],ms=6,capsize=2,zorder=3)
    a.annotate(f"Δ = {v_[0]-s[0]:+.2f}",xy=(0.99,i),xycoords=("axes fraction","data"),ha="right",va="center",fontsize=7,color="0.3")
for name,lab,ls in (("snp_syn","synonymous","--"),("snp_nonsyn","nonsynonymous",":")):
    a.axvline(TD[name][0],color="0.35",lw=1,ls=ls); a.annotate(lab,xy=(TD[name][0],len(order)-0.45),fontsize=7,ha="right" if name=="snp_nonsyn" else "left",va="bottom",color="0.35")
a.set_yticks(range(len(order))); a.set_yticklabels(order); a.set_ylim(-0.6,len(order)-0.2)
a.set_xlim(min(TD[f"sv_{x}"][1] for x in CTX)-0.15,TD["snp_syn"][0]+0.95); a.set_xlabel("Tajima's D  (black: SNPs, purple: SVs)")
a=fig.add_subplot(gs_[0,2]); style(a,axis="x"); panel(a,"c"); a.axvline(1,color="0.35",lw=1,ls="--")
nk=E.context.value_counts().reindex(CTX).to_numpy(); sh=nk/nk.sum(); rk=sh/GSH
order_c=[CTX[i] for i in np.argsort(rk)]
for j,x in enumerate(order_c):
    i=CTX.index(x); a.plot([rs[i],rk[i]],[j,j],color="0.75",lw=2,zorder=1)
    a.errorbar(rs[i],j,xerr=1.96*np.sqrt(snp_sh[i]*(1-snp_sh[i])/ns.sum())/GSH[i],fmt="o",color=KC["snp"],ms=6,capsize=2,zorder=3)
    a.errorbar(rk[i],j,xerr=1.96*np.sqrt(sh[i]*(1-sh[i])/nk.sum())/GSH[i],fmt="o",color=KC["sv"],ms=6,capsize=2,zorder=3)
a.set_xscale("log",base=2); a.set_xticks([0.125,0.25,0.5,1,2,4]); a.set_xticklabels(["⅛","¼","½","1","2","4"]); a.set_xlim(0.11,4.6)
a.set_yticks(range(6)); a.set_yticklabels(order_c); a.set_ylim(-0.6,5.8); a.set_xlabel("density vs genomic length\n(black: SNPs, purple: SVs)")
fig.savefig(f"{G}/plots/main_fig1.png",dpi=200); fig.savefig(f"{G}/plots/main_fig1.pdf"); plt.show()
print("Figure 1a  cumulative spectra; KS vs synonymous SNPs:"); print(pd.DataFrame(SF).drop_duplicates(["context","cls"]).round(3).to_string(index=False))
print("\nneutral reference check — synonymous / nonsynonymous vs the stricter 4-fold / 0-fold sites:")
print(pd.DataFrame([dict(cls=n_,n=maf(n_).size,maf_lt5=(maf(n_)<0.05).mean(),TajD=TD[n_][0]) for n_ in ("snp_syn","snp_4fold","snp_nonsyn","snp_0fold")]).round(3).to_string(index=False))
print("\nFigure 1b  Tajima's D [95% CI]:"); print(pd.DataFrame({k_:dict(D=v[0],lo=v[1],hi=v[2]) for k_,v in TD.items()}).T.round(2).to_string())
print("\nFigure 1c  share / genomic share:"); print(pd.DataFrame(dict(genome=GSH,SNPs=rs,SVs=rk),index=CTX).round(2).to_string())
C_=E[E.context=="CDS"]; rows=[]
for lab,d in [("all coding SVs",C_)]+[(f"coding SVs, {c5}",C_[C_.cls5==c5]) for c5 in ["TE","partial TE","carries a gene","simple repeat","nothing identified"]]+[("SVs, other contexts",E[E.context!="CDS"])]:
    x_=int((d.size_bp%3==0).sum()); n=len(d); ci=stats.binomtest(x_,n,1/3).proportion_ci(); rows.append(dict(group=lab,n=n,in_frame=x_/n,lo=ci.low,hi=ci.high))
print("\nreading frame (not drawn; insertions and deletions pooled):"); print(pd.DataFrame(rows).round(3).to_string(index=False))
rows=[]
for nm in ["snp_syn","snp_nonsyn"]+[f"sv_{x}" for x in CTX]:
    c,k=ck(nm); mc=np.minimum(c,k-c)
    for mm in (1,2):
        v=np.minimum(c,k-c)[mc>=mm]/k[mc>=mm]; r0=maf("snp_syn") if mm==1 else (lambda c0,k0:(np.minimum(c0,k0-c0)/k0)[np.minimum(c0,k0-c0)>=2])(*ck("snp_syn"))
        rows.append(dict(cls=nm,min_minor_count=mm,maf_lt5=(v<0.05).mean(),KS_D=stats.ks_2samp(v,r0).statistic))
print("\nrobustness — with singletons (1) and without (minor-allele count >= 2): share MAF < 5%, KS D vs synonymous SNPs")
print(pd.DataFrame(rows).pivot(index="cls",columns="min_minor_count",values=["maf_lt5","KS_D"]).round(3).to_string())
"""

md_fig2 = """## Figure 2 — GrENE-Net: is the selection still acting?

kMate estimates, for every pooled sample, the founder (ecotype) composition from the k-mers and derives each
variant's allele frequency from it; within GrENE-Net a variant therefore moves with the founders that carry it.
The test of selection on SVs is at the founder level (a–b); (c–d) show the same experiment at the level of the
variants themselves, using kMate's stored per-pool allele frequencies (`_sv_garden_af.py`): the founding frequency is
the mean of the 8 seed-mix runs, a garden's frequency the mean over its plots of each plot's frequency at its last
sampled generation (352 pools, 31 gardens). An SV event's frequency is the sum of its alleles' frequencies.

**(a)** The reported burden model (`sv_burden_model.ipynb`): each burden's effect on founder fitness at a garden
of average temperature, in % fitness per carried event (± 95% CI; filled = Wald p < 0.05). Burden = per founder,
events of the class whose **minor allele** it carries / events it is called at, insertions and deletions pooled,
z-scored; the model holds the SNP coding burden, assembly route, founder origin climate and its interaction with
garden climate, every burden's own temperature interaction and random garden slope, and SNP kinship.
**(b)** The same relation in the raw data: founder mean log-fitness over the 31 gardens against the coding SV
burden (minor alleles, SD units), one point per founder coloured by origin temperature, OLS line and 95% band.
**(c)** Population load of the minor allele. Expected number of minor alleles of a class per genome,
*L* = Σ<sub>*v*</sub> *p*<sub>*v*</sub>, *p* = the minor allele's frequency (the non-Col-0 allele's frequency where
that allele is the minor one in the founders, one minus it otherwise), at the start (seed mix) and in each garden.
Per garden: log[*L*<sub>garden</sub>/*L*<sub>0</sub>] for **all coding SVs** minus the same for coding SNPs
(minor alleles too) re-weighted to the SVs' joint distribution of minor-allele carrier count (10 bins) and mean
origin temperature of the minor allele's carriers (quintiles), so the comparison SNPs started at the same
frequencies on the same kind of founders. One dot per garden against the garden's temperature: purifying selection
shows as an offset below zero across the whole range, lineage sorting as a slope. Solid line and band = mean ± 95% CI
over gardens; dotted = OLS on temperature. The p-value is **empirical** (one-sided): gardens share one founder pool,
so the observed mean is compared with 1,000 random sets of coding SNPs with the SVs' carrier-count × carrier-climate
composition. **(d)** Climate of origin × garden climate. For variants whose minor allele is carried only by
cold-origin or only by warm-origin founders (≥ 2 of them), the log load change per garden regressed on garden
temperature (OLS over 31 gardens; slope ± 1.96 SE), for SVs, short indels and SNPs alike. A negative slope = the
class loses more in warmer gardens."""

code_fig2 = r"""
# ---- the reported model, minor-allele burdens (one source with sv_burden_model.ipynb) ----
PA=f"{G}/final_models_pooled_all"; SUF="_x_obio1cobio1cbio1c_re0obio1cgarden_all6_refid_intall_minor"
CO=pd.read_csv(f"{PA}/coef_M2p_reml{SUF}.csv").set_index("term")
SCL=pd.read_csv(f"{PA}/pooled_rate_scale_x_obio1cobio1cbio1c_all6_minor.csv").set_index("context")
PVm={f"sv_{c}":100/(SCL.loc[c,"sd_rate"]*SCL.loc[c,"med_called"]) for c in SCL.index}
# ---- garden frequencies of the MINOR allele ----
GS=np.load(f"{G}/garden_af_event.npz"); KD=GS["kind"].astype(str); KD=np.where(np.isin(KD,["ins","del"]),"sv",KD)
PV=np.where(GS["minor_nonref"][:,None],GS["p"],1-GS["p"]).astype(np.float64)        # frequency of the minor allele
CX=GS["ctx"]; ORG=GS["origin_m"].astype(str); BIO=GS["bio1"]; ZN=GS["zone"].astype(str)
CB=np.array([2,3,4,5,6,8,11,16,26,51,1000]); BQ=np.quantile(GS["b1m"][KD=="snp"],[0.2,0.4,0.6,0.8])
CELL=np.digitize(GS["mn"],CB)*10+np.digitize(GS["b1m"],BQ); zc=np.where(ZN=="cold","#2166AC",np.where(ZN=="hot","#B2182B","0.6"))
def snp_baseline(cell_sv,m_snp):
    cs=pd.Series(cell_sv).value_counts(); cn=pd.Series(CELL[m_snp]).value_counts(); w=(cs/cn).reindex(CELL[m_snp]).fillna(0).to_numpy()
    Ln=np.nansum(PV[m_snp]*w[:,None],0); return np.log(Ln[1:]/Ln[0]), np.isin(cell_sv,cn.index)
def load_diff(p_sv,cell_sv,m_snp):
    base,kp=snp_baseline(cell_sv,m_snp); Ls=np.nansum(p_sv[kp],0); return np.log(Ls[1:]/Ls[0])-base
def matched_null(cell_sv,m_snp,ndraw=1000,seed=1):
    r=np.random.default_rng(seed); base,_=snp_baseline(cell_sv,m_snp); si=np.where(m_snp)[0]; sc_=CELL[si]
    pools={c:si[sc_==c] for c in np.unique(cell_sv)}; sizes={c:int((cell_sv==c).sum()) for c in pools}; out=np.empty(ndraw)
    for t in range(ndraw):
        pick=np.concatenate([r.choice(pools[c],sizes[c]) for c in pools if pools[c].size]); Ls=np.nansum(PV[pick],0); out[t]=(np.log(Ls[1:]/Ls[0])-base).mean()
    return out
def null_p(obs,null,two_sided=False):
    return (np.abs(null-null.mean())>=abs(obs-null.mean())).mean() if two_sided else (null<=obs).mean()
fig,ax=plt.subplots(1,4,figsize=(19,4.3),gridspec_kw=dict(width_ratios=[0.95,0.9,1.0,0.95],wspace=0.55))
# (a) the reported model
a=ax[0]; style(a,axis="x"); panel(a,"a"); a.axvline(0,color="0.35",lw=1,ls="--")
for i,x in enumerate(CTX):
    t=f"sv_{x}"; e,se=CO.loc[t,"estimate"]*PVm[t],CO.loc[t,"se"]*PVm[t]; p=CO.loc[t,"p"]
    a.errorbar(e,i,xerr=1.96*se,fmt="o",ms=6.5,color=KC["sv"],mfc=KC["sv"] if p<0.05 else "white",mew=1.4,capsize=2.5)
    a.annotate(f"p = {p:.2g}",xy=(1.02,i),xycoords=("axes fraction","data"),fontsize=7,color="0.35",va="center",annotation_clip=False)
a.set_yticks(range(6)); a.set_yticklabels(["coding","UTR","intron","reference TE","promoter","intergenic"]); a.set_ylim(5.6,-0.6)
a.set_xlabel("% fitness per carried SV (minor allele)\nat a garden of average temperature (± 95% CI)")
# (b) raw data: founder fitness vs coding SV burden (minor alleles)
a=ax[1]; style(a); panel(a,"b")
FB=pd.read_csv(f"{G}/founder_burden_event_minor.csv",dtype={"founder":str})
Zf=np.load(os.path.join(G,"..","..","..","r3_persite_gwas","results","ecotype_fitness","founder_site_dh.npz"),allow_pickle=True)
assert np.array_equal(Zf["founders"].astype(str),FB.founder.to_numpy())
Y=np.log((Zf["H0"][None,:]+Zf["DH_rel"]+1e-5)/(Zf["H0"][None,:]+1e-5)); ymean=Y.mean(0)
FO=pd.read_csv(f"{G}/sv_origin_partition_founders.csv",dtype={"founder":str}).set_index("founder").reindex(FB.founder)
rate=((FB.ins_all_CDS_all+FB.del_all_CDS_all)/(FB.called_ins_all_CDS_all+FB.called_del_all_CDS_all)).to_numpy(); zb=(rate-rate.mean())/rate.std()
sc_=a.scatter(zb,ymean,c=FO.bio1.to_numpy(),cmap="coolwarm",s=18,alpha=0.85,linewidth=0.3,edgecolor="0.3")
m=sm.OLS(ymean,sm.add_constant(zb)).fit(); xx=np.linspace(zb.min(),zb.max(),50); pr=m.get_prediction(sm.add_constant(xx)); ci=pr.conf_int()
a.plot(xx,pr.predicted_mean,color="0.15",lw=1.5); a.fill_between(xx,ci[:,0],ci[:,1],color="0.5",alpha=0.2,lw=0)
cb=plt.colorbar(sc_,ax=a,pad=0.02,fraction=0.05); cb.set_label("founder origin bio1 (°C)",fontsize=7); cb.ax.tick_params(labelsize=7)
a.set_xlabel("coding SV burden, minor alleles (SD units)"); a.set_ylabel("founder mean log-fitness over 31 gardens")
WT={g:stats.spearmanr(zb[(FO.group==g).to_numpy()],ymean[(FO.group==g).to_numpy()]) for g in ("cold","temperate","warm") if (FO.group==g).any()}
wg=" / ".join(f"{g} {r.statistic:+.2f}" for g,r in WT.items())
a.annotate(f"OLS slope {m.params[1]:+.2f} per SD (p = {m.pvalues[1]:.1g}); Spearman ρ = {stats.spearmanr(zb,ymean).statistic:+.2f}\nwithin origin tertile, ρ: {wg}\nreported model: {CO.loc['sv_CDS','estimate']*PVm['sv_CDS']:+.2f}% per carried event, p = {CO.loc['sv_CDS','p']:.1g}",
           xy=(0.0,-0.30),xycoords="axes fraction",fontsize=7.2,color="0.25",va="top")   # below the axis, off the points
# (c) load per garden: all coding SVs vs coding SNPs, minor alleles, matched on minor carrier count x carrier climate
a=ax[2]; style(a); panel(a,"c"); a.axhline(0,color="0.35",lw=1,ls="--"); snpC=(KD=="snp")&(CX==0); xx=np.linspace(BIO.min()-0.5,BIO.max()+0.5,50)
ms=(KD=="sv")&(CX==0); LD=load_diff(PV[ms],CELL[ms],snpC); NUL=matched_null(CELL[ms],snpC); pe=null_p(LD.mean(),NUL); lr=stats.linregress(BIO,LD)
m_,se_=LD.mean(),LD.std(ddof=1)/np.sqrt(LD.size)
a.axhspan(m_-1.96*se_,m_+1.96*se_,color=KC["sv"],alpha=0.12,lw=0); a.axhline(m_,color=KC["sv"],lw=1.6); a.plot(xx,lr.intercept+lr.slope*xx,color=KC["sv"],lw=1,ls=":")
a.scatter(BIO,LD,s=26,color=KC["sv"],edgecolor="0.2",linewidth=0.4,zorder=3,label=f"coding SVs (n = {int(ms.sum()):,})")
a.set_xlabel("garden temperature  bio1 (°C)"); a.set_ylabel("log load change of the minor allele,\nSVs minus matched coding SNPs")
a.legend(frameon=False,fontsize=7,loc="upper right")
a.annotate(f"{100*m_:+.1f}%, {(LD<0).sum()}/31 gardens < 0, null {pfmt(pe)}\nslope {lr.slope:+.4f} per °C (p = {lr.pvalue:.2g})",xy=(0.02,0.03),xycoords="axes fraction",va="bottom",fontsize=7,color="0.25")
# (d) origin x garden, by the minor allele's carriers
a=ax[3]; style(a,axis="x"); panel(a,"d"); a.axvline(0,color="0.35",lw=1,ls="--"); rows=[]; yl=[]
for i,o in enumerate(("cold-specific","warm-specific")):
    for j,k in enumerate(("sv","indel","snp")):
        mm=(ORG==o)&(KD==k); L=np.nansum(PV[mm],0); dl=np.log(L[1:]/L[0]); r_=stats.linregress(BIO,dl); y=i*4+j
        a.errorbar(r_.slope,y,xerr=1.96*r_.stderr,fmt="o",ms=6,color=KC[k],capsize=2); yl.append((y,f"{o}\n{KL[k]} (n = {int(mm.sum()):,})"))
        rows.append(dict(origin=o,cls=KL[k],n=int(mm.sum()),slope_per_C=r_.slope,se=r_.stderr,p=r_.pvalue,mean_log_change=dl.mean()))
a.set_yticks([y for y,_ in yl]); a.set_yticklabels([l for _,l in yl],fontsize=7); a.set_ylim(6.6,-0.6)
a.set_xlabel("slope of log load change on garden bio1\n(per °C, ± 95% CI)")
a.annotate("< 0: the class loses more in warmer gardens",xy=(0.02,0.02),xycoords="axes fraction",fontsize=7,color="0.35")
fig.savefig(f"{G}/plots/main_fig2.png",dpi=200); fig.savefig(f"{G}/plots/main_fig2.pdf"); plt.show()
print("Figure 2a  reported model (minor-allele burdens), % fitness per carried event:")
print(pd.DataFrame([dict(context=x,pct=CO.loc[f'sv_{x}','estimate']*PVm[f'sv_{x}'],lo=(CO.loc[f'sv_{x}','estimate']-1.96*CO.loc[f'sv_{x}','se'])*PVm[f'sv_{x}'],
                          hi=(CO.loc[f'sv_{x}','estimate']+1.96*CO.loc[f'sv_{x}','se'])*PVm[f'sv_{x}'],p=CO.loc[f'sv_{x}','p']) for x in CTX]).round(4).to_string(index=False))
print(f"\nFigure 2b  OLS {m.params[1]:+.3f} per SD (p = {m.pvalues[1]:.2g}); within tertiles: "+"; ".join(f"{g} rho {r.statistic:+.2f} (p = {r.pvalue:.2g})" for g,r in WT.items()))
print(f"\nFigure 2c  all coding SVs (minor allele): mean {m_:+.4f}, {(LD<0).sum()}/31 below 0; empirical one-sided p {pe:.3f}; slope on garden bio1 {lr.slope:+.4f}/°C (p = {lr.pvalue:.2g})")
print("\nFigure 2d  log load change of the minor allele vs garden bio1, OLS over 31 gardens:"); print(pd.DataFrame(rows).round(5).to_string(index=False))
"""

md_s2 = """### Supplementary to Figure 2c — coding SVs by climate of origin of the minor allele

The same statistic as panel c, for every origin class of coding SV: **all** events, then **shared** (minor allele
carried by cold- and warm-origin founders), **cold-specific** (≥ 2 cold-origin carriers of the minor allele, no
warm-origin) and **warm-specific** (the mirror). Each class is compared with coding SNPs of the **same origin class**,
re-weighted to the class's carrier-count × carrier-temperature composition. One dot per garden, bars = mean ± 95% CI,
empirical p from 1,000 matched SNP sets (two-sided)."""

code_s2 = r"""
fig,a=plt.subplots(figsize=(7.4,4.2)); rows=[]; style(a,axis="y"); a.axhline(0,color="0.35",lw=1,ls="--"); TL=[]
for j,(lab,o) in enumerate((("all",None),("shared","shared"),("cold-specific","cold-specific"),("warm-specific","warm-specific"))):
    mo=np.ones(KD.size,bool) if o is None else (ORG==o); ms=mo&(KD=="sv")&(CX==0); mn=mo&(KD=="snp")&(CX==0)
    d=load_diff(PV[ms],CELL[ms],mn); pe=null_p(d.mean(),matched_null(CELL[ms],mn),two_sided=True)
    a.scatter(j+rng.uniform(-0.16,0.16,d.size),d,c=zc,s=14,alpha=0.8,linewidth=0,zorder=2)
    m_,se_=d.mean(),d.std(ddof=1)/np.sqrt(d.size); a.errorbar(j,m_,yerr=1.96*se_,fmt="_",ms=24,mew=2.5,color=KC["sv"],capsize=6,zorder=3)
    a.annotate(f"{100*m_:+.1f}%\n{(d<0).sum()}/31 < 0\n{pfmt(pe)}",xy=(j,0.97),xycoords=("data","axes fraction"),ha="center",va="top",fontsize=7,color="0.25")
    TL.append(f"{lab}\n(n = {int(ms.sum()):,}; SNPs {int(mn.sum()):,})")
    rows.append(dict(origin=lab,n_events=int(ms.sum()),n_snps=int(mn.sum()),mean=m_,gardens_below=int((d<0).sum()),null_p_two_sided=pe))
a.set_xticks(range(4)); a.set_xticklabels(TL,fontsize=7.3); a.set_xlim(-0.6,3.6)
a.set_ylabel("log load change of the minor allele,\ncoding SVs minus matched same-origin coding SNPs")
fig.savefig(f"{G}/plots/supp_fig2c_by_origin.png",dpi=200); plt.show()
print("Supplement to 2c  coding SVs by origin class of the minor allele vs same-origin matched coding SNPs:"); print(pd.DataFrame(rows).round(4).to_string(index=False))
"""

md_fig3 = """## Figure 3 — Which coding SVs are purified?

**Event set: the burden-test events** — called in ≥ 90% of the 231 founders and minor allele carried by ≥ 2 founders
(minor-allele count ≥ 2), the same events on both axes of (a), in (b) and in (c) (checked in the cell); the SNP
references use the same filter.

**(a)** Nature against experiment, one point per class of coding SV (insertions and deletions pooled). *x*: Tajima's
*D* in the founders, singletons therefore excluded (95% bootstrap CI; vertical lines = synonymous and nonsynonymous SNP
references, minor-allele count ≥ 2 as well). *y*: GrENE-Net
load change of the class's minor alleles relative to matched coding SNPs (Figure 2c statistic), mean ± 95% CI over the
31 gardens. Classes of the SV sequence (`sv_insertion_cargo_repeatmasker.ipynb`; `sv_event_gcargo.csv`): TE content
from RepeatMasker with the RepBase *A. thaliana* library, gene content from the annotation of a carrier's genome
assembly for an insertion and from the Col-0 annotation for a deletion (the TE's own genes not counted). Five groups:
TE (≥ 50% TE, no gene), partial TE (< 50% TE, no gene), carries a gene (with or without TE), simple repeat, nothing
identified. **(b)** The experimental side of (a) garden by garden: load change of each group relative to matched coding
SNPs, one small dot per garden, large marker = mean ± 95% CI. **(c)** What SVs are made of, by context: composition of
SV events (insertions and deletions pooled) by the 8 classes."""

code_fig3 = r"""
# ---- one event set for the whole figure: the burden-test events, called >= 90% and minor-allele count >= 2 ----
BT=D[(D.n_called>=0.9*231)&(np.minimum(D.n_carriers,D.n_called-D.n_carriers)>=2)]
def _td(c,k):
    # Tajima's D of a set of variants (as tajD) + its bootstrap CI, from carriers c of called k
    h=2*c*(k-c)/(k*(k-1)); n=int(np.median(k)); j=np.arange(1,n); a1=(1/j).sum(); a2=(1/j**2).sum()
    b1=(n+1)/(3*(n-1)); b2=2*(n*n+n+3)/(9*n*(n-1)); c1=b1-1/a1; c2=b2-(n+2)/(a1*n)+a2/a1**2; e1=c1/a1; e2=c2/(a1**2+a2)
    Dt=lambda hh:(hh.sum()-hh.size/a1)/np.sqrt(e1*hh.size+e2*hh.size*(hh.size-1)); bs=[Dt(rng.choice(h,h.size)) for _ in range(40 if h.size>20000 else 300)]
    return Dt(h),np.percentile(bs,2.5),np.percentile(bs,97.5)
def _snp_ck(name):
    c=CS[f"{name}_c"].astype(float); k=CS[f"{name}_k"].astype(float); m=np.minimum(c,k-c)>=2; return c[m],k[m]
iC=np.where((KD=="sv")&(CX==0)&(GS["mn"]>=2))[0]; cr=GS["cat_row"][iC]; C5=D.cls5.to_numpy()[cr]  # coding SVs, minor-allele count >= 2
snpC=(KD=="snp")&(CX==0)&(GS["mn"]>=2)                                                          # coding SNPs, the same rule
BTC=BT[BT.context=="CDS"]
assert set(D.key.to_numpy()[cr])==set(BTC.key), "GrENE-Net coding SVs and the burden-test coding events differ"
SUB=[("TE","TE","#B04A00"),("partial TE","partial TE","#D9A273"),("carries a gene","carries a gene","#5E7F46"),
     ("simple repeat","simple repeat","#7A7A7A"),("nothing identified","nothing identified","#AFAFAF"),("all coding SVs",None,"0.2")]
fig,ax=plt.subplots(1,3,figsize=(16,4.3),gridspec_kw=dict(width_ratios=[1,0.8,0.9]))
a=ax[0]; style(a); panel(a,"a"); a.axhline(0,color="0.35",lw=1,ls="--"); rows=[]; DD={}; PN={}; REFD={}
for name,lab,ls in (("snp_syn","synonymous SNPs","--"),("snp_nonsyn","nonsynonymous SNPs",":")):
    d0=_td(*_snp_ck(name))[0]; REFD[lab]=d0; a.axvline(d0,color="0.35",lw=1,ls=ls); a.annotate(lab,xy=(d0,0.99),xycoords=("data","axes fraction"),fontsize=7,ha="center",va="top",color="0.35",bbox=dict(fc="white",ec="none",pad=1))
for lab,cl,col in SUB:
    bt=BTC if cl is None else BTC[BTC.cls5==cl]; d,lo,hi=_td(bt.n_carriers.to_numpy(float),bt.n_called.to_numpy(float))
    idx=iC if cl is None else iC[C5==cl]; dd=load_diff(PV[idx],CELL[idx],snpC); mu,se=dd.mean(),dd.std(ddof=1)/np.sqrt(dd.size); DD[lab]=(dd,col)
    a.errorbar(d,mu,xerr=[[d-lo],[hi-d]],yerr=1.96*se,fmt="o",ms=8 if cl else 6,color=col,capsize=2,mfc=col if cl else "white",mew=1.5)
    OFF={"TE":((-9,-18),"right"),"partial TE":((9,-16),"left"),"carries a gene":((9,9),"left"),"simple repeat":((9,6),"left"),
         "nothing identified":((9,10),"left"),"all coding SVs":((-10,-22),"right")}[lab]
    a.annotate(f"{lab}\n(n = {idx.size})",xy=(d,mu),xytext=OFF[0],textcoords="offset points",ha=OFF[1],fontsize=7.2,color=col if col!="0.2" else "0.3",
               bbox=dict(fc="white",ec="none",pad=0.6,alpha=0.85),zorder=5)
    nl=matched_null(CELL[idx],snpC); PN[lab]=null_p(mu,nl)
    assert len(bt)==idx.size, f"{lab}: {len(bt)} events on x, {idx.size} on y"
    rows.append(dict(cls=lab,n=idx.size,TajD=d,lo=lo,hi=hi,load=mu,load_se=se,gardens_below=int((dd<0).sum()),p_matched_null=PN[lab],null_sd=nl.std()))
YE=[(r["load"]-1.96*r["load_se"],r["load"]+1.96*r["load_se"]) for r in rows]; ylo,yhi=min(y[0] for y in YE),max(y[1] for y in YE)
a.set_ylim(ylo-0.12*(yhi-ylo),yhi+0.16*(yhi-ylo))
xs_=[r["lo"] for r in rows]+[r["hi"] for r in rows]+list(REFD.values()); a.set_xlim(min(xs_)-0.15,max(xs_)+0.15)   # data + both SNP references
a.set_xlabel("Tajima's D in the founders  (← rarer in nature)"); a.set_ylabel("GrENE-Net load change of the minor allele\nvs matched coding SNPs (← lost)")
a=ax[1]; style(a,axis="x"); panel(a,"b"); a.axvline(0,color="0.35",lw=1,ls="--")
for j,(lab,(dd,col)) in enumerate(DD.items()):
    a.scatter(dd,j+rng.uniform(-0.18,0.18,dd.size),color=col,s=9,alpha=0.45,linewidth=0,zorder=2)
    a.errorbar(dd.mean(),j,xerr=1.96*dd.std(ddof=1)/np.sqrt(dd.size),fmt="o",ms=8,color=col,mfc=col if lab!="all coding SVs" else "white",mew=1.5,capsize=3,zorder=3)
    a.annotate(f"{(dd<0).sum()}/31   {pfmt(PN[lab])}",xy=(0.99,j),xycoords=("axes fraction","data"),ha="right",va="center",fontsize=7,color="0.35")
XA=np.concatenate([dd for dd,_ in DD.values()]); xlo,xhi=XA.min(),XA.max(); a.set_xlim(xlo-0.05*(xhi-xlo),xhi+0.5*(xhi-xlo))
a.set_yticks(range(len(DD))); a.set_yticklabels(list(DD)); a.set_ylim(len(DD)-0.5,-0.5); a.set_xlabel("load change vs matched coding SNPs, per garden")
a.annotate("gardens < 0   matched-SNP null",xy=(0.99,-0.45),xycoords=("axes fraction","data"),ha="right",va="center",fontsize=7,color="0.35")
a=ax[2]; style(a,axis="y"); panel(a,"c")
SC=[("TE","#B04A00"),("partial TE","#E8BE97"),("known gene + TE","#5E7F46"),("unannotated gene + TE","#D48241"),("known gene, no TE","#1F3315"),
    ("unannotated gene, no TE","#C9A227"),("simple repeat","#8C8C8C"),("nothing identified","#BDBDBD")]   # the 8 classes (cls)
comp=pd.crosstab(BT.context,BT.cls,normalize="index").reindex(index=CTX,columns=[k for k,_ in SC]).fillna(0); bottom=np.zeros(6)
for key,col in SC:
    v=comp[key].to_numpy(); a.bar(range(6),v,bottom=bottom,color=col,width=0.7,label=key,edgecolor="white",lw=0.5); bottom+=v
for i,c in enumerate(CTX): a.annotate(f"n = {int((BT.context==c).sum()):,}",xy=(i,1.01),ha="center",va="bottom",fontsize=7,color="0.35")
a.set_xticks(range(6)); a.set_xticklabels(CTX); a.set_ylim(0,1.08); a.set_ylabel("share of SV events"); a.legend(frameon=False,fontsize=7,loc="upper center",bbox_to_anchor=(0.5,-0.12),ncol=3)
fig.tight_layout(); fig.savefig(f"{G}/plots/main_fig3.png",dpi=200); fig.savefig(f"{G}/plots/main_fig3.pdf"); plt.show()
print(f"Figure 3 event set: called >= 90% and minor-allele count >= 2: {len(BT):,} SV events, {len(BTC):,} coding (same events on both axes)")
print("SNP references, the same filter: "+", ".join(f"{k} D = {v:+.2f}" for k,v in REFD.items()))
print("Figure 3a:"); print(pd.DataFrame(rows).round(3).to_string(index=False))
print("\nFigure 3c  composition by context (SV events, pooled):"); print(comp.round(3).to_string())
print("\ncoding SVs by class and kind (which allele Col-0 carries):"); print(pd.crosstab(BTC.cls5,BTC.kind).to_string())
"""

md_methods = """## Models and statistics, as run

- **Pooling and the minor allele.** Insertions and deletions are pooled everywhere. Per event, the minor allele is the
  allele at frequency ≤ 0.5 among the founders called at the event (the non-Col-0 allele if its frequency is ≤ 0.5,
  else Col-0's; ties → non-Col-0); founder burdens count it, the GrENE-Net loads follow its frequency, and the SNP
  comparisons use the SNPs' minor alleles the same way.
- **Spectra (Fig. 1a; 3a).** Per variant, carriers *c* among *k* called founders (k ≥ 208 of 231, 1 ≤ c ≤ k − 1;
  singletons included; SVs from `sv_event_catalog.csv`, SNP classes from `classic_sfs.npz`, the same filter); folded
  MAF = min(c/k, 1 − c/k). Two-sample Kolmogorov–Smirnov on MAF against synonymous SNPs (effect size *D* reported).
  Tajima's *D* = (π − S/a₁) / √(e₁S + e₂S(S−1)) with the Tajima (1989) constants for n = median called founders of the
  class; CI from bootstrap resampling of variants (300 draws; 40 for the SNP classes).
- **Density (Fig. 1c).** Share of SV events in a context ÷ exact base-pair share of the context (Chr1–5, the same
  layers and first-match rule; `context_genome_share.csv`); 95% CI from the binomial SE of the share.
- **Founder burden (Fig. 2a–b).** The reported model of `sv_burden_model.ipynb`, fitted on minor-allele burdens
  (`_sv_burden_pooled_models.R`, POOL_SET=all6, CRTAG=_minor); main effects at an average-temperature garden, Wald
  95% CI, in % fitness per carried event. Panel b is the unadjusted founder-level view of the same burden.
- **Allele frequencies in GrENE-Net (Fig. 2c–d, 3a–b).** kMate's stored per-pool allele frequencies (every plot at its
  last sampled generation, 352 pools) and the seed-mix founding frequency (mean of 8 runs); garden frequency = mean over
  the garden's plots; SV event = sum of its alleles' frequencies, capped at 1; the minor allele's frequency is that, or
  one minus it. SNPs and short indels a random 10% of records (`_sv_garden_af.py`).
- **Load (Fig. 2c, 3a–b).** *L* = Σ<sub>v</sub> *p*<sub>v</sub> of the minor allele over all events of the class;
  matched SNP set = coding SNPs re-weighted by (SV count / SNP count) per cell of minor-allele carrier count (10 bins)
  × mean origin bio1 of the minor allele's carriers (SNP quintiles). **Test:** the 31 gardens share one founder pool,
  so garden counts are descriptive only; the p-value is empirical — 1,000 random sets of coding SNPs, one SNP per
  event drawn within the event's cell, same statistic.
- **Origin × garden (Fig. 2d).** Origin labels from the minor allele's carriers: cold-specific = ≥ 2 cold-origin and 0
  warm-origin carriers (origin tertiles of founder bio1), warm-specific the mirror. Per class, log[*L*<sub>garden</sub>/
  *L*<sub>0</sub>] per garden, OLS on garden bio1 over 31 gardens."""


nb = new_notebook(cells=[
    new_markdown_cell(md_title), new_markdown_cell(definitions("frame", "unit", "pa", "region", "content", "freq", "filter", "burden")), new_code_cell(code_setup),
    new_markdown_cell(md_fig1), new_code_cell(code_fig1),
    new_markdown_cell(md_fig2), new_code_cell(code_fig2),
    new_markdown_cell(md_s2), new_code_cell(code_s2),
    new_markdown_cell(md_fig3), new_code_cell(code_fig3),
    new_markdown_cell(md_methods),
])
if __name__ == "__main__":
    ep = ExecutePreprocessor(timeout=3600, kernel_name="basic", startup_timeout=180)
    ep.preprocess(nb, {"metadata": {"path": os.path.dirname(OUT)}})
    with open(OUT, "w") as f:
        nbf.write(nb, f)
    print(f"[built+executed] {OUT}")
