#!/usr/bin/env python
"""Build+execute `sv_allele_change_te.ipynb`: do TE-content coding SV alleles fall in frequency in the GrENE-Net
gardens, beyond their size, starting frequency and carriers' origin climate? The allele-level counterpart of the cargo
burden model (`sv_burden_cargo.ipynb`). `basic` env, compute node."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _main_fig_common import build, new_markdown_cell, new_code_cell, code_setup_burden as code_setup
from _nb_definitions import definitions
import _sv_te_common as TC                           # shared: allele table, stratified shuffle, trajectories, SNP baseline

md_title = """# Allele-level test: do TE coding SV alleles fall in frequency in the gardens?

The burden models (`sv_burden_cargo.ipynb`) ask whether **founders** carrying more TE-content coding SVs do worse in
the GrENE-Net gardens. Here the same question is asked of the **alleles**: for each SV event, does its minor allele
rise or fall from the seed mix to the last sampled generation, garden by garden? If TE-content coding SVs are costly,
their alleles should fall more than

* non-TE coding SV alleles **of the same size** (content, not size), and
* TE SV alleles **in intergenic sequence** (location: a TE costs when it sits in a gene),

and, if the cost grows with temperature as the burden model says, the fall should steepen in warmer gardens.

**What this adds to the burden model, and what it does not.** No mixed model and no burden aggregation: every allele
is one observation, and each allele's size, starting frequency and carriers' origin climate are held fixed directly
(a stratified label shuffle, §3). But *A. thaliana* is almost completely selfing and the experiment ran ~3
generations, so an allele's frequency change is essentially the summed fitness of the founders carrying it: this is
the same garden data aggregated by allele instead of by founder, **not independent data**, and it cannot separate an
SV from the other variants its carriers share. The independent line of evidence is the founders' natural variation
(frequency spectra, `sv_main_fig1.ipynb`)."""

md_specific = """## What is specific to this notebook

- **Alleles.** Every passing SV event (catalog `passes`: called in ≥ 90% of founders, ≥ 2 non-Col-0 carriers), followed
  by its **minor allele** (the allele carried by ≤ half of the called founders), whose minor-allele carrier count is
  ≥ 2 — the `sv_main_fig2.ipynb` set. Insertions and deletions pooled.
- **Frequency change, Δp** (the lead statistic). Per garden: the minor allele's frequency at each plot's last sampled
  generation, averaged over the garden's plots, minus its seed-mix frequency *p*₀ (mean of the 8 seed-mix runs)
  — kMate pool frequencies, `garden_af_event.npz` (`_sv_garden_af.py`). Per allele: the mean of Δp over the 31
  gardens, and the OLS slope of Δp on garden temperature (bio1, °C).
- **Selection coefficient, s** (secondary). Per garden the slope of logit frequency on generation (t = 0 seed mix,
  generations 1–3; garden frequency = mean over plots, clipped to [0.001, 0.999]), `garden_sgslope_event.npz`; sign
  flipped where the minor allele is Col-0's. Per allele: mean over gardens and slope on garden temperature.
- **Classes.** Exactly the cargo burden model's: location by the content models' cascade, TE when `span_te` ≥ 0.5
  (*Genomic region*, *Content* above), read from `sv_event_classes.csv`.
- **One table.** Every per-allele quantity here (Δp, its slope, *s*, *p*₀, carrier climate and ancestry, the classes)
  is computed once, in `sv_allele_change.csv` / `sv_allele_change_gardens.npz` (`_sv_allele_change_table.py`); the
  stratified shuffle, the trajectories and the matched-SNP baseline are the shared code of `_sv_te_common.py`.
- **Covariates held fixed.** Size (log10 bp, catalog `size_bp`); starting frequency (logit *p*₀ of the minor allele);
  **carrier climate** = mean origin bio1 of the founders carrying the minor allele (`b1m`). The last one is the
  strongest predictor of an allele's change (local adaptation: alleles from warm-origin founders rise in warm
  gardens), and TE coding SVs come from slightly colder founders than non-TE ones, so it must be held."""

code_load = TC.code_alleles + r"""
print(f"{len(D):,} SV events (minor allele carried by >= 2 founders), {len(BIO)} gardens; minor allele = Col-0's for {100*(~D.minor_nonref).mean():.1f}%")
print(f"gardens with no frequency for an allele (NaN): {100*np.isnan(DP).mean():.2f}% of allele x garden cells\n")
T=D.groupby(["loc","cont"]).agg(n=("dp","size"),median_size_bp=("size_bp","median"),median_p0=("p0","median"),
     carrier_climate=("b1m","mean"),mean_dp_x1e3=("dp",lambda v:1e3*v.mean()),
     rel_change=("dp","sum"),p0sum=("p0","sum"),dp_slope_x1e3=("dp_slope",lambda v:1e3*v.mean()))
T["rel_change"]=T.rel_change/T.p0sum; T=T.drop(columns="p0sum").reindex(LOCS,level=0)
print("BY CLASS: mean frequency change (x 1e-3), relative change (sum dp / sum p0), slope of dp on garden bio1 (x 1e-3 per degC)")
print(T.round(3).to_string())
"""

md_overview = """## 1. Every class at a glance

**a** mean Δp of the class's alleles (± 95% CI, bootstrap over alleles), **b** the mean slope of Δp on garden
temperature. Raw class means, nothing held fixed: classes differ in size, starting frequency and carrier climate,
which §2 shows matter, so these are a description, not the test. Minor alleles are rare (median *p*₀ 2–5%) and most
fall in most gardens, so every class's mean Δp is negative; the question is which fall more."""

code_overview = r"""
COL={"TE":"#7A2E00","non-TE":"#C9A27E"}
def boot_ci(v,B=2000,seed=0):
    v=v[~np.isnan(v)]; r=np.random.default_rng(seed); b=r.choice(v,(B,v.size)).mean(1); return np.percentile(b,[2.5,97.5])
fig,axs=plt.subplots(1,2,figsize=(12,3.4),gridspec_kw=dict(wspace=0.3))
for a,(y,lab) in zip(axs,(("dp","mean frequency change, Δp (× 10⁻³)"),("dp_slope","slope of Δp on garden bio1 (× 10⁻³ per °C)"))):
    style(a,axis="y"); a.axhline(0,color="0.4",lw=0.8)
    for i,l in enumerate(LOCS):
        for j,c in enumerate(("TE","non-TE")):
            v=D.loc[(D["loc"]==l)&(D.cont==c),y].to_numpy(); lo,hi=boot_ci(v); m=np.nanmean(v)
            a.errorbar(i+(j-0.5)*0.3,1e3*m,yerr=[[1e3*(m-lo)],[1e3*(hi-m)]],fmt="o",color=COL[c],ms=5,capsize=2,label=c if i==0 else None)
    a.set_xticks(range(len(LOCS))); a.set_xticklabels([LOCL[l] for l in LOCS]); a.set_ylabel(lab)
axs[0].legend(fontsize=7.5); axs[0].annotate("a",xy=(-0.1,1.03),xycoords="axes fraction",fontsize=11); axs[1].annotate("b",xy=(-0.1,1.03),xycoords="axes fraction",fontsize=11)
save(fig,"allele_change_by_class",nb=True); plt.show()
"""

md_conf = """## 2. What else moves an allele: size, starting frequency, carrier climate

Coding SV alleles, binned by each covariate (deciles), mean Δp per bin, TE and non-TE apart. **Carrier climate** is
by far the strongest: alleles carried by warm-origin founders hold up (they rise in the warm gardens), those of
cold-origin founders fall — local adaptation, the founder-climate term of the burden model. Starting frequency matters
mechanically (a rare allele can only fall by a little in absolute terms). TE and non-TE coding SVs overlap in all three
only partly (TE: longer, rarer, slightly colder carriers), which is why the test in §3 holds all three fixed at once."""

code_conf = r"""
C=D[D["loc"]=="cds"]
fig,axs=plt.subplots(1,3,figsize=(15,3.3),gridspec_kw=dict(wspace=0.28))
for a,(x,lab,f) in zip(axs,(("ls","SV length (bp)",lambda v:10**v),("p0","starting frequency p₀ (minor allele)",lambda v:v),
                           ("b1m","carrier climate: mean origin bio1 of carriers (°C)",lambda v:v))):
    style(a,axis="y"); a.axhline(0,color="0.4",lw=0.8)
    q=pd.qcut(C[x],10,duplicates="drop"); g=C.groupby([q,"cont"],observed=True).agg(x=(x,"median"),y=("dp","mean"),n=("dp","size")).reset_index()
    for c in ("TE","non-TE"):
        d=g[(g.cont==c)&(g.n>=10)]; a.plot(f(d.x),1e3*d.y,"o-",color=COL[c],ms=4,lw=1.2,label=c)
    if x=="ls": a.set_xscale("log")
    a.set_xlabel(lab); a.set_ylabel("mean Δp (× 10⁻³)")
axs[0].legend(fontsize=7.5)
for a,l_ in zip(axs,"abc"): a.annotate(l_,xy=(-0.1,1.03),xycoords="axes fraction",fontsize=11)
save(fig,"allele_change_covariates",nb=True); plt.show()
import statsmodels.formula.api as smf
rows=[]
for y in ("dp","dp_slope"):
    m=smf.ols(f"{y} ~ ls + lp0 + b1m",data=C).fit(cov_type="HC3")
    for t in ("ls","lp0","b1m"): rows.append(dict(response=y,covariate=dict(ls="log10 size",lp0="logit p0",b1m="carrier climate")[t],
                                               coef_x1e3=1e3*m.params[t],p=m.pvalues[t]))
print("coding SV alleles, the three covariates together (OLS, HC3 SEs):"); print(pd.DataFrame(rows).round(4).to_string(index=False))
print(f"\nTE vs non-TE coding alleles: median size {C[C.TE].size_bp.median():.0f} vs {C[~C.TE].size_bp.median():.0f} bp; "
      f"median p0 {C[C.TE].p0.median():.3f} vs {C[~C.TE].p0.median():.3f}; carrier climate {C[C.TE].b1m.mean():.2f} vs {C[~C.TE].b1m.mean():.2f} °C")
"""

md_origin = """### Where the alleles come from: carrier climate by class

Are TE coding SVs mainly alleles of cold-origin founders? **a** histograms of carrier climate (temperature on the
vertical axis) — each variant placed at the mean home bio1 of the founders carrying its minor allele — for TE · CDS,
non-TE · CDS, TE · intergenic and non-TE · intergenic, beside the 231 founders' own home bio1 (grey); solid line = the
class mean, dashed = the founders' mean. On each comparison class: its test against TE · CDS, Mann-Whitney (a shift)
and Kolmogorov-Smirnov (any difference in shape).
**b** the origin class of the minor allele, from the
founders' thirds by home bio1 (77 cold / 77 temperate / 77 warm; `sv_origin_partition_founders.csv`): **cold-specific**
= carried by ≥ 2 cold founders and no warm one, **warm-specific** the reverse, **shared** = carried by both cold and warm
founders, **other** = neither (temperate-only carriers, or a single cold or warm carrier)."""

code_origin = r"""
FO=pd.read_csv(f"{G}/sv_origin_partition_founders.csv")
OCL={"TE · CDS":(D["loc"]=="cds")&D.TE,"non-TE · CDS":(D["loc"]=="cds")&~D.TE,"TE · intergenic":(D["loc"]=="intergenic")&D.TE,
     "non-TE · intergenic":(D["loc"]=="intergenic")&~D.TE}
OCOL={"TE · CDS":("#7A2E00","-",2.2),"non-TE · CDS":("0.3","-",1.6),"TE · intergenic":("#D9925B","--",1.6),"non-TE · intergenic":("0.6","--",1.4)}
v0=D.loc[OCL["TE · CDS"],"b1m"].to_numpy(); PTXT={}
for nm in ("non-TE · CDS","TE · intergenic","non-TE · intergenic"):
    v1=D.loc[OCL[nm],"b1m"].to_numpy()
    PTXT[nm]=f"vs TE · CDS:  Mann-Whitney p = {stats.mannwhitneyu(v0,v1).pvalue:.2g}  ·  KS p = {stats.ks_2samp(v0,v1).pvalue:.2g}"
VAL=[FO.bio1.to_numpy()]+[D.loc[m,"b1m"].to_numpy() for m in OCL.values()]; LAB=["founders"]+list(OCL)
COLS=["0.7"]+[OCOL[nm][0] for nm in OCL]
BINS=np.arange(np.floor(min(v.min() for v in VAL)),np.ceil(max(v.max() for v in VAL))+0.75,0.75)
fig,axs=plt.subplots(1,5,figsize=(10.5,3.6),sharey=True,gridspec_kw=dict(wspace=0.12))
for a,lab,v,col in zip(axs,LAB,VAL,COLS):
    a.set_axisbelow(True); a.grid(color="0.92",lw=0.6,axis="y")
    for sp_ in ("top","right"): a.spines[sp_].set_visible(False)
    a.hist(v,bins=BINS,density=True,orientation="horizontal",color=col,lw=0)
    a.axhline(v.mean(),color="0.1",lw=1.4); a.axhline(FO.bio1.mean(),color="0.45",lw=0.9,ls="--")
    a.set_xticks([]); a.set_xlabel(f"{lab}\nn = {v.size:,}\nmean {v.mean():.2f} °C",fontsize=7.5)
    if lab in PTXT:
        mw=stats.mannwhitneyu(VAL[1],v).pvalue; ks_=stats.ks_2samp(VAL[1],v).pvalue
        a.annotate(f"vs TE · CDS\nMW p = {mw:.2g}\nKS p = {ks_:.2g}",xy=(0.97,0.98),xycoords="axes fraction",ha="right",va="top",fontsize=7,color="0.25")
axs[0].set_ylabel("carrier climate (°C)\nmean home bio1 of the minor allele's carriers",fontsize=8)
axs[0].annotate("— class mean   - - founders' mean",xy=(0.03,0.02),xycoords="axes fraction",fontsize=6.5,color="0.35")
save(fig,"allele_carrier_climate_by_class",nb=True); plt.show()
fig,a=plt.subplots(figsize=(11,2.9)); style(a,axis="x"); ORD=["cold-specific","shared","warm-specific","other"]; OC={"cold-specific":"#2166AC","shared":"0.75","warm-specific":"#B2182B","other":"0.9"}
names=list(OCL); sh=pd.DataFrame({nm:D.loc[m,"org"].value_counts(normalize=True).reindex(ORD).fillna(0) for nm,m in OCL.items()}).T
left=np.zeros(len(names))
for o in ORD:
    a.barh(range(len(names)),sh[o],left=left,color=OC[o],label=o,edgecolor="white",lw=0.6)
    for i_,(l_,w_) in enumerate(zip(left,sh[o])):
        if w_>0.04: a.text(l_+w_/2,i_,f"{100*w_:.0f}%",ha="center",va="center",fontsize=7.5,color="white" if o in ("cold-specific","warm-specific") else "0.2")
    left+=sh[o].to_numpy()
a.set_yticks(range(len(names))); a.set_yticklabels(names,fontsize=8); a.invert_yaxis(); a.set_xlim(0,1); a.set_xlabel("share of the class's minor alleles, by origin class")
a.legend(fontsize=7.5,ncol=4,loc="lower center",bbox_to_anchor=(0.5,1.0),frameon=False)
a.annotate("b",xy=(-0.12,1.08),xycoords="axes fraction",fontsize=11)
save(fig,"allele_carrier_origin_class",nb=True); plt.show()
T=pd.DataFrame({nm:dict(n=int(m.sum()),carrier_bio1_mean=D.loc[m,"b1m"].mean(),carrier_bio1_median=D.loc[m,"b1m"].median()) for nm,m in OCL.items()}).T
print(pd.concat([T,sh.round(3)],axis=1).to_string()); print(f"\nfounders' mean home bio1: {FO.bio1.mean():.2f} °C")
a_=D.loc[OCL["TE · CDS"]]
for nm in ("non-TE · CDS","TE · intergenic","non-TE · intergenic"):
    b_=D.loc[OCL[nm]]; ab=pd.concat([a_.assign(k=1),b_.assign(k=0)])
    print(f"TE · CDS vs {nm}: carrier bio1 {a_.b1m.mean():.2f} vs {b_.b1m.mean():.2f} °C (Mann-Whitney p {stats.mannwhitneyu(a_.b1m,b_.b1m).pvalue:.3g}); "
          f"cold-specific {100*(a_.org=='cold-specific').mean():.1f}% vs {100*(b_.org=='cold-specific').mean():.1f}% "
          f"(chi-square p {stats.chi2_contingency(pd.crosstab(ab.k,ab.org=='cold-specific'))[1]:.3g})")
# are the carrier-climate distributions different? shift (Mann-Whitney), any difference in shape (KS, Anderson-Darling),
# and the 13-16 degC band where the founders have a second peak. Every test here treats alleles as independent draws; alleles
# that share carriers are not, so these p-values are somewhat optimistic. KS_perm_p (classes pooled, labels shuffled 10,000
# times) only checks the KS asymptotics; it rests on the same exchangeability.
rows=[]; v0=D.loc[OCL["TE · CDS"],"b1m"].to_numpy(); r_=np.random.default_rng(3)
band=lambda v: ((v>=13)&(v<16)).mean()
for nm in ("non-TE · CDS","TE · intergenic","non-TE · intergenic"):
    v1=D.loc[OCL[nm],"b1m"].to_numpy(); ks=stats.ks_2samp(v0,v1); ad=stats.anderson_ksamp([v0,v1]); mw=stats.mannwhitneyu(v0,v1)
    pool=np.r_[v0,v1]; nks=np.empty(10000)
    for b in range(10000):
        pr=r_.permutation(pool); nks[b]=stats.ks_2samp(pr[:v0.size],pr[v0.size:]).statistic
    n_band0=int(((v0>=13)&(v0<16)).sum()); n_band1=int(((v1>=13)&(v1<16)).sum())
    fb=stats.fisher_exact([[n_band0,v0.size-n_band0],[n_band1,v1.size-n_band1]])
    rows.append(dict(comparison=f"TE · CDS vs {nm}",mean_diff_degC=v0.mean()-v1.mean(),MannWhitney_p=mw.pvalue,KS_D=ks.statistic,KS_p=ks.pvalue,
                     KS_perm_p=(nks>=ks.statistic).mean(),AndersonDarling_p=ad.pvalue,
                     share_13_16C_TEcds=band(v0),share_13_16C_other=band(v1),band_Fisher_p=fb[1]))
print("\nARE THE CARRIER-CLIMATE DISTRIBUTIONS DIFFERENT? (TE · CDS against each class)")
print(pd.DataFrame(rows).round(4).to_string(index=False))
print(f"\nfounders with home bio1 in 13-16 degC: {band(FO.bio1.to_numpy()):.3f} of the 231")
print("(Anderson-Darling p is capped by scipy to the range 0.001-0.25)")
"""

md_test = """## 3. The test: stratified label shuffle

For a contrast between two classes (A vs B), the alleles of both are put into strata of **size (deciles of log10
length) × starting frequency (quintiles of logit *p*₀) × carrier climate (terciles)**, computed over the two classes
together. The A / B labels are shuffled **within strata** (5,000 times) and the difference of class means recomputed.
Each shuffle keeps every allele's actual trajectory across the 31 gardens and keeps, in every stratum, the real number
of A and B alleles — so the shuffled classes have the real classes' size, frequency and carrier-climate composition,
and any correlation between alleles (shared carriers) stays in the null. The **null mean** is the difference those
three covariates alone produce; **excess = observed − null mean** is the part they do not explain; p two-sided,
|null − null mean| ≥ |excess|.

Contrasts: **TE · CDS vs non-TE · CDS** (content at fixed size) and **TE · CDS vs TE in each other location**
(location at fixed size). Δp, mean over gardens and slope on garden temperature."""

code_test = TC.code_shuffle + r"""
STATS=["dp","dp_slope","s","s_slope"]; RES=[]; NULLS={}
def contrast(name,d,lab,**kw):
    d=d.reset_index(drop=True); obs,nl=shuffle_null(lab,strata(d,**kw),d[STATS].to_numpy()); NULLS[name]=(obs,nl); RES.extend(summarise(name,obs,nl,STATS))
C=D[D["loc"]=="cds"]; contrast("TE·CDS vs non-TE·CDS",C,C.TE.to_numpy())
for l in ("intergenic","promoter","intron","utr"):
    d=D[D.TE&D["loc"].isin(["cds",l])]; contrast(f"TE·CDS vs TE·{LOCL[l]}",d,(d["loc"]=="cds").to_numpy())
d=D[~D.TE&D["loc"].isin(["cds","intergenic"])]; contrast("non-TE·CDS vs non-TE·intergenic",d,(d["loc"]=="cds").to_numpy())
R=pd.DataFrame(RES); R["p<0.05"]=R.p<0.05
print(f"STRATIFIED LABEL SHUFFLE ({NSH} replicates; strata: size decile x p0 quintile x carrier-climate tercile)\n")
print(R[R.statistic.isin(["dp","dp_slope"])].round(4).to_string(index=False))
"""

md_null = """### The two key contrasts against their nulls

Null distributions of the difference (TE · CDS minus the comparison class) under the stratified shuffle; the grey line
is the null mean (what size, starting frequency and carrier climate alone produce), the coloured line the observed
difference."""

code_null = r"""
fig,axs=plt.subplots(2,2,figsize=(12,6),gridspec_kw=dict(wspace=0.25,hspace=0.45))
for i,name in enumerate(("TE·CDS vs non-TE·CDS","TE·CDS vs TE·intergenic")):
    obs,nl=NULLS[name]
    for j,(st_,lab) in enumerate((("dp","difference in mean Δp (× 10⁻³)"),("dp_slope","difference in Δp slope on bio1 (× 10⁻³ per °C)"))):
        a=axs[i,j]; style(a,axis="y"); k=STATS.index(st_)
        a.hist(1e3*nl[:,k],bins=60,color="0.75"); a.axvline(1e3*nl[:,k].mean(),color="0.35",lw=1.2,ls="--"); a.axvline(1e3*obs[k],color="#7A2E00",lw=2)
        r_=R[(R.contrast==name)&(R.statistic==st_)].iloc[0]
        a.set_xlabel(lab); a.set_ylabel("shuffles")
        a.annotate(f"{name}\nexcess {r_.excess_x1e3:+.2f}, p = {r_.p:.2g}",xy=(0.02,0.97),xycoords="axes fraction",va="top",fontsize=8)
save(fig,"allele_change_shuffle_nulls",nb=True); plt.show()
"""

md_garden = """## 4. Garden by garden: does the excess fall steepen with temperature?

The same shuffle, garden by garden: for each garden, TE · CDS minus non-TE · CDS (and minus TE · intergenic) mean Δp,
**minus the null mean of that garden** — the excess the covariates do not explain, with the null's 95% band. A cost that
grows with temperature shows as an excess drifting downwards from the cold to the warm gardens."""

code_garden = r"""
fig,axs=plt.subplots(1,2,figsize=(12,3.6),gridspec_kw=dict(wspace=0.25)); GR=[]
for a,(name,d,labf) in zip(axs,(("TE·CDS vs non-TE·CDS",D[D["loc"]=="cds"],lambda d:d.TE.to_numpy()),
                                ("TE·CDS vs TE·intergenic",D[D.TE&D["loc"].isin(["cds","intergenic"])],lambda d:(d["loc"]=="cds").to_numpy()))):
    idx=d.index.to_numpy(); d=d.reset_index(drop=True); lab=labf(d)
    obs,nl=shuffle_null(lab,strata(d),DP[idx],B=2000,seed=4)          # per-garden differences, gardens as the statistics
    ex=obs-nl.mean(0); lo,hi=np.percentile(nl-nl.mean(0),[2.5,97.5],axis=0)
    style(a,axis="y"); a.axhline(0,color="0.4",lw=0.8)
    a.vlines(BIO,1e3*lo,1e3*hi,color="0.85",lw=4,label="null 95%, per garden",zorder=1)
    a.scatter(BIO,1e3*ex,c=BIO,cmap="coolwarm",s=22,edgecolor="0.3",lw=0.3,zorder=3)
    lr=stats.linregress(BIO,ex); xx=np.array([BIO.min(),BIO.max()]); a.plot(xx,1e3*(lr.intercept+lr.slope*xx),color="0.2",lw=1.2)
    # the slope's null: the same regression on every shuffle's per-garden excess
    nsl=np.array([stats.linregress(BIO,v-nl.mean(0)).slope for v in nl]); p_sl=(np.abs(nsl)>=abs(lr.slope)).mean()
    a.set_xlabel("garden temperature, bio1 (°C)"); a.set_ylabel("excess Δp, observed − null mean (× 10⁻³)")
    a.annotate(f"{name}\nslope {1e3*lr.slope:+.3f} × 10⁻³ per °C (shuffle p = {max(p_sl,1/len(nsl)):.2g})\nexcess below 0 in {(ex<0).sum()}/31 gardens",
               xy=(0.98,0.97),xycoords="axes fraction",ha="right",va="top",fontsize=7.5)
    GR.append(dict(contrast=name,mean_excess_x1e3=1e3*ex.mean(),gardens_below_0=int((ex<0).sum()),slope_x1e3_per_degC=1e3*lr.slope,shuffle_p_slope=max(p_sl,1/len(nsl))))
axs[0].legend(fontsize=7,loc="lower left")
save(fig,"allele_change_by_garden",nb=True); plt.show()
print(pd.DataFrame(GR).round(4).to_string(index=False))
"""

md_traj = """## 5. Trajectories over generations, garden by garden (the gene-grid layout)

The same layout as the per-variant garden grids of `genes/figures/*/grid.png` (`genes/dissection/plot_variant_garden_grid.py`):
one small panel per garden, ordered cold → warm by garden bio1 in reading order, generation on x (0 = founding seed
mix). Here each panel carries **classes of SV alleles** instead of one variant.

**Source.** The plot pools of generations 1–3 — kMate's per-sample frequencies merged per site × plot, weighted by
flowers collected (`common/results/pool_matrices`, `build_pool_matrix.py`; identical to the per-sample
`gen_matrices` merged the way the gene grids merge them, checked to their float16 precision) — with SV events summed
from their member alleles exactly as for the gen-9 table, and every plot's last sampled generation checked equal to
the gen-9 pool `garden_af_event.npz` is built from (`garden_afgen_event.npz`, `_sv_garden_af.py` `GARDEN_STAT=gen`).
p₀: the mean of the 8 seed-mix runs (`af_store/p0_nonsnp.npy`, equal to `group_means.npz` p0, the gene grids' founding
line). Minor allele throughout.

**Statistic.** Per plot pool and class: **relative frequency change** = Σ w (p − p₀) / Σ w p₀ over the class's
alleles — the change in the class's summed frequency as a share of where it started (0 = no change, −0.2 = a fifth
of the class's starting frequency lost). Faint dots = plot pools, bold line = mean over the garden's pools per
generation (the gene grids' recipe). **Matching**: the comparison classes are reweighted to TE · CDS's distribution of
starting frequency (deciles of logit p₀); TE · CDS alleles weight 1. Size is not matched (§3 holds it), so TE vs non-TE
coding here is content and size together; TE · CDS vs TE · intergenic compares TEs of similar size."""

code_traj = TC.code_traj + r"""
CLS={"TE · CDS":(D["loc"]=="cds")&D.TE,"non-TE · CDS":(D["loc"]=="cds")&~D.TE,"TE · intergenic":(D["loc"]=="intergenic")&D.TE,
     "non-TE · intergenic":(D["loc"]=="intergenic")&~D.TE}
CCOL={"TE · CDS":("#7A2E00","-",2.0),"non-TE · CDS":("0.35","-",1.5),"TE · intergenic":("#D9925B","--",1.5),"non-TE · intergenic":("0.65","--",1.3)}
REF=CLS["TE · CDS"].to_numpy()
def weights(by): return {nm:(np.ones(int(m.sum())) if nm=="TE · CDS" else match_weights(REF,m.to_numpy(),by)) for nm,m in CLS.items()}
W1=weights([("lp0",10)]); W2=weights([("lp0",10),("b1m",3)])
PR={nm:pool_rel(m.to_numpy(),W1[nm]) for nm,m in CLS.items()}
gardens=sorted(SITE_B1,key=SITE_B1.get); ncol=6; nrow=int(np.ceil(len(gardens)/ncol))
# y-range from the GARDEN MEANS (the lines), so their differences are readable; plot pools beyond it are not dropped but
# drawn as triangles pinned to the panel edge (every pool still visible and still in the mean)
GMN=pd.concat([PR[nm].groupby(["site","generation"]).rel.mean() for nm in CLS]); pad=0.12*(GMN.max()-GMN.min())
YLO,YHI=GMN.min()-pad,GMN.max()+2.2*pad
fig,axes=plt.subplots(nrow,ncol,figsize=(2.15*ncol,1.9*nrow),sharex=True,sharey=True); axes=axes.ravel(); n_edge=0
for a,site in zip(axes,gardens):
    a.axhline(0,ls="--",lw=0.7,color="#999",zorder=1)
    for nm,(col,ls,lw) in CCOL.items():
        s_=PR[nm][PR[nm].site==site]
        jx=(s_.generation+np.random.default_rng(site).uniform(-.09,.09,len(s_))).to_numpy(); y=s_.rel.to_numpy()
        if nm in ("TE · CDS","non-TE · CDS","TE · intergenic"):
            inr=(y>=YLO)&(y<=YHI); a.scatter(jx[inr],y[inr],s=5,color=col,alpha=0.3,edgecolors="none",zorder=2)
            for side,mk,lim in ((y>YHI,"^",YHI),(y<YLO,"v",YLO)):
                if side.any(): a.scatter(jx[side],np.full(side.sum(),lim),s=9,marker=mk,color=col,alpha=0.5,edgecolors="none",zorder=2,clip_on=False); n_edge+=int(side.sum())
        m=pd.concat([pd.Series({0:0.0}),s_.groupby("generation").rel.mean()]).sort_index()
        a.plot(m.index,m.values,ls=ls,marker="o",color=col,lw=lw*1.3,ms=3.6,mec="white",mew=0.5,zorder=4,label=nm)
    a.annotate(f"garden {site}",xy=(0.055,0.95),xycoords="axes fraction",fontsize=7,va="top",ha="left",color="0.2")
    a.annotate(f"bio1 {SITE_B1[site]:.1f} °C",xy=(0.055,0.81),xycoords="axes fraction",fontsize=7,va="top",ha="left",color=CMAPG(NORM(SITE_B1[site])))
    a.set_xticks([0,1,2,3]); a.tick_params(labelsize=7); style(a,axis="y")
for a in axes[len(gardens):]: a.axis("off")
axes[0].set_ylim(YLO,YHI)
h_,l_=axes[0].get_legend_handles_labels(); fig.legend(h_,l_,loc="lower right",bbox_to_anchor=(0.98,0.04),fontsize=8,frameon=False)
fig.supxlabel("generation  (0 = founding seed mix)   ·   gardens ordered by bio1, cold → warm   ·   ▲▼ plot pools beyond the axis, at the edge",fontsize=10,y=0.005)
fig.supylabel("relative frequency change of the class\n(share of its starting frequency; p₀-matched to TE · CDS)",fontsize=10,x=0.02)
save(fig,"allele_traj_garden_grid",nb=True); plt.show()
print(f"y-axis {YLO:.2f} to {YHI:.2f} (set by the garden means); plot pools beyond it drawn at the edge: {n_edge} of "
      f"{sum(len(PR[nm]) for nm in ('TE · CDS','non-TE · CDS','TE · intergenic'))} dots")
"""

md_trajpool = """### Gardens pooled by temperature

The 31 gardens in six temperature groups (sextiles of bio1, 5–6 gardens each). Per group and generation: the mean over
the group's gardens of each garden's mean over its plot pools (gardens weighted equally; a garden not sampled in a
generation drops out of that generation). Bands: 95% bootstrap over alleles (each class's alleles resampled, weights
held). Top row p₀-matched; middle row matched on p₀ × carrier climate (deciles × terciles) — carrier climate is the
strongest predictor of an allele's change (§2); bottom row **TE · CDS against TE · intergenic only, matched on p₀ ×
carrier climate × size** (quintiles of log10 length): TE SVs in intergenic sequence span the TE coding SVs' lengths, so
this pair can be size-matched (non-TE SVs cannot: almost none reach TE coding lengths)."""

code_trajpool = r"""
W3={"TE · CDS":np.ones(int(CLS["TE · CDS"].sum())),"TE · intergenic":match_weights(REF,CLS["TE · intergenic"].to_numpy(),[("lp0",10),("b1m",3),("ls",5)])}
fig,axes=plt.subplots(3,6,figsize=(17,9),sharex=True,sharey="row",gridspec_kw=dict(wspace=0.08,hspace=0.25)); TR={}
for row,(Wm,lab) in enumerate(((W1,"p₀ matched"),(W2,"p₀ × carrier climate matched"),(W3,"p₀ × carrier climate × size"))):
    for nm,(col,ls,lw) in CCOL.items():
        if nm not in Wm: continue
        T=group_traj(CLS[nm].to_numpy(),Wm[nm]); TR[(row,nm)]=T; lo,hi=np.nanpercentile(T[1:],[2.5,97.5],axis=0)
        for q in range(6):
            a=axes[row,q]; t=np.arange(len(GENS)+1)
            a.plot(t,T[0,q],ls=ls,marker="o",color=col,lw=lw,ms=3.5,mec="white",mew=0.5,label=nm); a.fill_between(t,lo[q],hi[q],color=col,alpha=0.1,lw=0)
    for q in range(6):
        a=axes[row,q]; style(a,axis="y"); a.axhline(0,ls="--",lw=0.7,color="#999"); a.set_xticks(range(4))
        n_g=sum(1 for k in SITE_B1 if GRP6[k]==q)
        a.annotate(f"{GL6[q]}  ({n_g} gardens)",xy=(0.04,0.05),xycoords="axes fraction",fontsize=7.5,color=CMAPG(q/5))
    axes[row,0].set_ylabel(f"relative frequency change\n({lab})",fontsize=8.5)
for a in axes[2]: a.set_xlabel("generation")
axes[0,0].legend(fontsize=7,loc="upper left")
save(fig,"allele_traj_temperature_groups",nb=True); plt.show()
rows=[]
for row,lab in ((0,"p0 matched"),(1,"p0 x carrier climate"),(2,"p0 x carrier climate x size")):
    T0=TR[(row,"TE · CDS")]
    for nm in ("non-TE · CDS","TE · intergenic","non-TE · intergenic"):
        if (row,nm) not in TR: continue
        d=T0[:,:,-1]-TR[(row,nm)][np.random.default_rng(9).permutation(301),:,-1]
        for q in range(6):
            lo,hi=np.nanpercentile(d[1:,q],[2.5,97.5]); rows.append(dict(matching=lab,comparison=f"TE · CDS − {nm}",gardens=GL6[q],gen3=T0[0,q,-1]-TR[(row,nm)][0,q,-1],lo=lo,hi=hi))
print("TE · CDS minus each comparison at generation 3, by temperature group (relative frequency change, 95% bootstrap):")
print(pd.DataFrame(rows).round(3).to_string(index=False))
"""

md_trajsnp = """### Against matched SNPs: carrier ancestry (kinship) held

Each class against its own **matched SNP baseline**: SNPs from the same 10% sample as `garden_af_event.npz` (minor
allele carried by ≥ 2 founders), reweighted so their joint distribution over **starting frequency** (deciles of logit
p₀) × **carrier climate** (terciles) × **carrier ancestry** (terciles of the carriers' mean kinship PC1 and of PC2) equals
the class's. Carrier ancestry = the mean score, on the top principal components of the kinship matrix the burden models
use (`onestage_all/kinship.csv`), of the founders carrying the minor allele (`_sv_garden_af.py` `pcm`). So every SV
allele is set against SNP alleles carried by as many founders, from as cold or warm a climate, and from the same part
of the relatedness structure — the allele-level counterpart of the burden model's kinship term. Plotted: the class's
relative frequency change **minus** its matched SNPs', by temperature group and generation (0 = no difference from the
genomic background). Bands: 95% bootstrap over the class's alleles (SNP weights held). The top five kinship PCs carry
only ~16% of the kinship variance — they capture broad population structure, not close relatedness."""

code_trajsnp = r"""
fig,axes=plt.subplots(1,6,figsize=(17,3.4),sharey=True,gridspec_kw=dict(wspace=0.08)); EXR=[]
for nm,(col,ls,lw) in CCOL.items():
    m=CLS[nm].to_numpy(); w,cover,nsnp=snp_weights(m); B_=snp_group_traj(w)
    T=group_traj(m,np.ones(int(m.sum())))                                          # each class unweighted, against its own matched SNPs
    X_=T-B_[None]; lo,hi=np.nanpercentile(X_[1:],[2.5,97.5],axis=0)
    print(f"{nm}: {cover:.1%} of its alleles fall in a cell with SNPs; {nsnp:,} SNPs carry weight")
    for q in range(6):
        a=axes[q]; t=np.arange(len(GENS)+1); a.plot(t,X_[0,q],ls=ls,marker="o",color=col,lw=lw,ms=3.5,mec="white",mew=0.5,label=nm)
        a.fill_between(t,lo[q],hi[q],color=col,alpha=0.1,lw=0)
        EXR.append(dict(cls=nm,gardens=GL6[q],gen3_excess=X_[0,q,-1],lo=lo[q,-1],hi=hi[q,-1],gen3_class=T[0,q,-1],gen3_snps=B_[q,-1]))
for q,a in enumerate(axes):
    style(a,axis="y"); a.axhline(0,ls="--",lw=0.7,color="#999"); a.set_xticks(range(4)); a.set_xlabel("generation")
    a.annotate(f"{GL6[q]}",xy=(0.04,0.05),xycoords="axes fraction",fontsize=7.5,color=CMAPG(q/5))
axes[0].set_ylabel("relative frequency change minus\nmatched SNPs (p₀ × climate × ancestry)",fontsize=8.5)
h_,l_=axes[0].get_legend_handles_labels(); fig.legend(h_,l_,loc="lower center",bbox_to_anchor=(0.5,-0.1),ncol=4,fontsize=8,frameon=False)
save(fig,"allele_traj_vs_snps_kinship",nb=True); plt.show()
print("\nEXCESS OVER MATCHED SNPs at generation 3 (class minus SNPs; 95% bootstrap over the class's alleles)")
print(pd.DataFrame(EXR).round(3).to_string(index=False))
"""

md_trajsite = """### The same, one line per garden

Each class's relative frequency change minus its matched SNPs' (p₀ × carrier climate × carrier ancestry, as above),
**garden by garden**: per garden and generation, the mean over the garden's plot pools of the class minus the same for
its SNP baseline. Thin lines = gardens, coloured by garden bio1; bold = the temperature group's mean over its gardens
(the line of the figure above). One row per class, one column per temperature group. A garden's line stops where it
was not sampled (generation 3 exists for 20 of the 31 gardens)."""

code_trajsite = r"""
fig,axes=plt.subplots(4,6,figsize=(17,11),sharex=True,sharey=True,gridspec_kw=dict(wspace=0.08,hspace=0.12)); ROWSG=[]
for r,nm in enumerate(CLS):
    E=garden_excess(CLS[nm].to_numpy())
    for q in range(6):
        a=axes[r,q]; style(a,axis="y"); a.axhline(0,ls="--",lw=0.7,color="#999"); sel=[x for x in E.index if GRP6[x]==q]
        for site in sel:
            v=E.loc[site]; ok_=v.notna(); a.plot(np.array(v.index)[ok_],v[ok_],color=CMAPG(NORM(SITE_B1[site])),lw=1,alpha=0.8,marker="o",ms=2.2)
            if v.notna().iloc[-1]: ROWSG.append(dict(cls=nm,garden=site,bio1=SITE_B1[site],gen3_excess=v.iloc[-1]))
        mean_=E.loc[sel].mean(0); a.plot(mean_.index,mean_.values,color=CCOL[nm][0],lw=2.6,zorder=5)
        if r==0: a.annotate(f"{GL6[q]}",xy=(0.04,0.93),xycoords="axes fraction",va="top",fontsize=8,color=CMAPG(q/5))
        if q==0: a.set_ylabel(f"{nm}\nminus matched SNPs",fontsize=8.5,color=CCOL[nm][0])
        a.set_xticks(range(4))
for a in axes[-1]: a.set_xlabel("generation")
save(fig,"allele_traj_vs_snps_by_garden",nb=True); plt.show()
G3=pd.DataFrame(ROWSG)
print("GENERATION 3, garden by garden: excess over matched SNPs against garden bio1 (OLS over the gardens sampled in generation 3)")
for nm in CLS:
    d=G3[G3.cls==nm]; lr=stats.linregress(d.bio1,d.gen3_excess)
    print(f"  {nm:20s} {len(d)} gardens; slope {lr.slope:+.4f} per °C (p {lr.pvalue:.3g}); below 0 in {(d.gen3_excess<0).sum()}/{len(d)}; "
          f"warmest third (bio1 >= {np.quantile(BIO,2/3):.1f}): mean {d[d.bio1>=np.quantile(BIO,2/3)].gen3_excess.mean():+.3f}")
"""

md_size = """## 6. Content at each size

Within coding SVs, the TE vs non-TE contrast separately below and above 500 bp (the cargo notebook's size split), each
with the same stratified shuffle (strata recomputed within the size class). If size were the driver, the content
contrast should vanish within a size class."""

code_size = r"""
rows=[]
for nm,m in (("< 500 bp",D.size_bp<500),(">= 500 bp",D.size_bp>=500)):
    d=D[(D["loc"]=="cds")&m].reset_index(drop=True); obs,nl=shuffle_null(d.TE.to_numpy(),strata(d,nsize=5),d[["dp","dp_slope"]].to_numpy())
    for r_ in summarise(f"TE·CDS vs non-TE·CDS, {nm}",obs,nl,["dp","dp_slope"]): r_.update(n_TE=int(d.TE.sum()),n_nonTE=int((~d.TE).sum())); rows.append(r_)
print("CONTENT CONTRAST WITHIN SIZE CLASSES (strata: size quintile x p0 quintile x carrier-climate tercile, within the class)\n")
print(pd.DataFrame(rows).round(4).to_string(index=False))
"""

md_robust = """## 7. Robustness

* **Strata.** Finer size bins (20), kind (insertion / deletion) added as a further stratum, and **carrier ancestry**
  (terciles of the carriers' mean kinship PC1 and PC2) added — the kinship control for the test of §3.
* **Regression instead of shuffle.** OLS on coding alleles, TE content with log size, logit *p*₀ and carrier climate
  as covariates (HC3 SEs, which treat alleles as independent — anti-conservative where alleles share carriers; the
  shuffle does not have that problem), plus TE × log size: does the TE effect depend on size?"""

code_robust = r"""
rows=[]
C=D[D["loc"]=="cds"].reset_index(drop=True)
for nm,kw in (("default (10 size bins)",{}),("20 size bins",dict(nsize=20)),("+ kind stratum",dict(kind=True)),("20 size bins + kind",dict(nsize=20,kind=True)),
                ("+ carrier ancestry (kinship PC1 x PC2 terciles)",dict(anc=True)),("+ carrier ancestry, 5 size bins",dict(nsize=5,anc=True))):
    obs,nl=shuffle_null(C.TE.to_numpy(),strata(C,**kw),C[["dp","dp_slope"]].to_numpy(),B=2000)
    for r_ in summarise(f"TE·CDS vs non-TE·CDS, {nm}",obs,nl,["dp","dp_slope"]): rows.append(r_)
print("STRATA CHECKS (2,000 shuffles each)\n"); print(pd.DataFrame(rows).round(4).to_string(index=False))
import statsmodels.formula.api as smf
rows=[]
for y in ("dp","dp_slope","s","s_slope"):
    for f in (f"{y} ~ TE + ls + lp0 + b1m", f"{y} ~ TE * ls + lp0 + b1m"):
        m=smf.ols(f,data=C.assign(TE=C.TE.astype(float))).fit(cov_type="HC3")
        for t in [t for t in ("TE","ls","TE:ls") if t in m.params.index]:
            rows.append(dict(response=y,model="TE x size" if "*" in f else "additive",term=t,coef_x1e3=1e3*m.params[t],p=m.pvalues[t]))
print("\nOLS, coding SV alleles (ls = log10 size; covariates logit p0 and carrier climate in every model)\n"); print(pd.DataFrame(rows).round(4).to_string(index=False))
"""

md_s = """## 8. The selection coefficient *s*, and why Δp leads

The same contrasts on *s* are in the §3 table (rows `s`, `s_slope`). They point the same way but are noisier: these
minor alleles are rare and many reach zero in a garden, where the logit frequency sits at the clipping floor (0.001),
so an allele's *s* is dominated by whether it was lost and by the arbitrary floor. Below: the distribution of *s* for
coding alleles, with the pile-up of lost alleles; and the share of gardens in which an allele's frequency is zero at
the last generation."""

code_s = r"""
C=D[D["loc"]=="cds"]
fig,axs=plt.subplots(1,2,figsize=(12,3.2),gridspec_kw=dict(wspace=0.25))
a=axs[0]; style(a,axis="y")
for c in ("non-TE","TE"): a.hist(C.loc[C.cont==c,"s"],bins=60,color=COL[c],alpha=0.65,density=True,label=c)
a.set_xlabel("s, mean over gardens (per generation)"); a.set_ylabel("density"); a.legend(fontsize=7.5)
lost=((DP[C.index.to_numpy()]+C.p0.to_numpy()[:,None])<=1e-3).mean(1)
a=axs[1]; style(a,axis="y")
for c in ("non-TE","TE"): a.hist(lost[(C.cont==c).to_numpy()],bins=np.linspace(0,1,21),color=COL[c],alpha=0.65,density=True,label=c)
a.set_xlabel("share of gardens where the allele's frequency is ≤ 0.001 at the last generation"); a.set_ylabel("density")
for a,l_ in zip(axs,"ab"): a.annotate(l_,xy=(-0.1,1.03),xycoords="axes fraction",fontsize=11)
save(fig,"allele_change_s_distribution",nb=True); plt.show()
print(R[R.statistic.isin(["s","s_slope"])].round(4).to_string(index=False))
"""

if __name__ == "__main__":
    build("sv_allele_change_te.ipynb", [
        new_markdown_cell(md_title), new_markdown_cell(definitions("frame", "unit", "pa", "region", "content", "sizeframe", "filter")),
        new_markdown_cell(md_specific), new_code_cell(code_setup), new_code_cell(code_load),
        new_markdown_cell(md_overview), new_code_cell(code_overview),
        new_markdown_cell(md_conf), new_code_cell(code_conf),
        new_markdown_cell(md_origin), new_code_cell(code_origin),
        new_markdown_cell(md_test), new_code_cell(code_test),
        new_markdown_cell(md_null), new_code_cell(code_null),
        new_markdown_cell(md_garden), new_code_cell(code_garden),
        new_markdown_cell(md_traj), new_code_cell(code_traj),
        new_markdown_cell(md_trajpool), new_code_cell(code_trajpool),
        new_markdown_cell(md_trajsnp), new_code_cell(code_trajsnp),
        new_markdown_cell(md_trajsite), new_code_cell(code_trajsite),
        new_markdown_cell(md_size), new_code_cell(code_size),
        new_markdown_cell(md_robust), new_code_cell(code_robust),
        new_markdown_cell(md_s), new_code_cell(code_s),
    ])
