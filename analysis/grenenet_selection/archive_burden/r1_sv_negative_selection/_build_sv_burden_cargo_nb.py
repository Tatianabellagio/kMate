#!/usr/bin/env python
"""Build+execute `sv_burden_cargo.ipynb`: the founder burden model with SV CONTENT as well as location.

The reported model (`sv_burden_model.ipynb`) classifies an SV only by WHERE it is. This refits the same
model with every SV event classified by WHAT it adds or removes (TE / non-TE) x WHERE it is, insertions and
deletions pooled. Inputs: `_sv_burden_cargo_build.py` -> `_sv_burden_cargo_export.py` ->
`_submit_cargo_burden.sh` (`_sv_burden_pooled_models.R`, POOL_SET=cargo10). `basic` env.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _main_fig_common import build, new_markdown_cell, new_code_cell, code_setup_burden as code_setup
import _build_sv_cds_genes_nb as CG          # the gene analysis (sv_cds_genes.ipynb), reused verbatim in section 10
from _nb_definitions import definitions

md_title = """# Cargo-aware burden model: what an SV brings or removes, and where

## Details of this notebook

**Question.** The reported founder burden model (`sv_burden_model.ipynb`) classifies every SV event only by
**where** it sits. It says nothing about **what** the event adds or removes: a TE inserted into a
promoter and a gene fragment inserted into a promoter count the same. This notebook refits that model
with each SV classified by **content × location**, to ask whether the burden effects depend on the
sequence an SV carries.

**What changes, and what does not.** Only the classification of SV events. The same 18,418 passing events
enter. Per founder, the new classes add up exactly to the reported model's six contexts (checked in
`_sv_burden_cargo_export.py`). Response, covariates, kinship, random effects, estimation and the event set
are the reported model's.

| | reported model (`all6`) | this notebook (`cargo10`) |
|---|---|---|
| classification | one location per event: CDS > UTR > intron > **reference TE** > promoter > intergenic | **content** (TE / non-TE) × **location** (CDS > UTR > intron > promoter > intergenic) |
| "TE" means | the event sits inside an annotated reference TE | the event **adds or removes** sequence that is at least half TE |
| burden terms | 6 | 10 |
| insertions / deletions | pooled | pooled |

**Classes.**
- **Content.** What an insertion adds (its ALT) or a deletion removes (its REF). `TE` = at least half of
  that sequence is TE: classes `te_full` + `te_most` of the GraffiTE-protocol classification
  (`r1_sv_negative_selection/TE_CLASSIFICATION_PIPELINE.md`; RepeatMasker -s, RepBase *A. thaliana* library,
  simple repeats and satellites not counted as TE). `nTE` = everything else.
- **Location.** Gene structure only, at the SV's two flanking bases (*Genomic region* in Definitions), first
  match wins: CDS > UTR > intron > promoter (≤ 1 kb upstream of a TSS, outside gene bodies) > intergenic; gene
  models without the TE-derived "protein-coding" genes. The reference-TE layer is **not** a location here. That
  layer is what made "a TE deleted from a promoter" impossible to express in the reported cascade, where
  such a deletion is labelled `TE`.
- **Pooling.** A TE inserted into a promoter and a TE deleted from a promoter are the same class,
  `sv_TEpromoter`.

**Burdens.** Per founder and class: events whose **minor allele** the founder carries / events genotyped, z-scored
across the 231 founders, as the reported model does:

```
sv_<class> = z( (minor alleles carried, ins + del) / (events called, ins + del) )
```

The minor allele is the one at frequency ≤ 0.5 among the event's called founders, presence or absence of the
segment, whichever is rarer (for most insertions the segment's presence, for most deletions its absence). The burden
therefore does not depend on which allele Col-0 carries. `sv_TEpromoter` is the rate of promoter TE presence/absence sites at
which the founder carries the rarer state. It does not say whether having or lacking the TE is what matters.

Events: Truvari-collapsed SV events (> 50 bp), called in ≥ 90% of founders, ≥ 2 carriers, no origin filter.
An event's content and location are those of its first record.

**The model, as run.**

```r
y ~ snp_CDS + sv_TEcds + sv_TEutr + sv_TEintron + sv_TEpromoter + sv_TEintergenic
            + sv_nTEcds + sv_nTEutr + sv_nTEintron + sv_nTEpromoter + sv_nTEintergenic + cactus
    + sv_<class>:bio1c   for each of the ten classes
    + obio1c + obio1c:bio1c
    + (1 | garden) + (1 | kin) + (0 + obio1c | garden)
    + (0 + sv_<class> | garden)   for each of the ten classes
```

`lme4qtl::relmatLmer` on 231 founders × 31 gardens = 7,161 rows. y = founder log-fitness in the garden;
`bio1c` = garden mean annual temperature, centred; `obio1c` = founder origin bio1 (local-adaptation
control); `snp_CDS` = SNP coding burden; `cactus` = assembly route; `kin` = founder effect with SNP-kinship
covariance. The independent founder intercept is pruned (`RE_DROP=fid`), as in the reported model.
Settings: `_submit_cargo_burden.sh` (identical to the reported model's `_submit_refit_ctx.sh` tasks 0–8,
plus `POOL_SET=cargo10 BURDEN_FILE=founder_burden_event_cargo.csv`). Outputs:
`results/sv_adaptive/final_models_cargo/`.

**Map of the notebook.** §1–7 fit the content × location model and compare it with the reported model.
§8–10 follow up its strongest result, the coding-sequence burden: what TE sequence is in coding exons (§8),
which TEs carry the effect (§9, refits splitting LTR from other TEs, with and without ONSEN), and which genes
coding SVs land in (§10, expression breadth and gene families). §11 reads it all together.

**Caveats to carry through every section.**
- **Collinearity.** Every burden tracks how many rare alleles a founder carries overall, so the ten correlate
  strongly (§2). Single coefficients are imprecise. The contrasts in §5 (TE vs non-TE at one location)
  are the readable quantities.
- **Interaction p-values are provisional.** The reported notebook judges interactions on a permutation
  null (1,000 refits with garden temperatures shuffled), because garden slopes at the variance boundary
  make the model's own SEs too small. That null has **not** been run for this model. Here interactions
  carry Wald and likelihood-ratio p-values only, which are anti-conservative.
- **Small classes.** TE content in CDS, UTR and intron holds only a few hundred events each (§1), so
  those burdens are noisy measures."""

code_load = r"""
PA=f"{G}/final_models_cargo"
MT="_minor"                                                # burdens count each event's MINOR allele (CRTAG=_minor)
MODE="rate"                                                # rate: carried / called (reported); count: z(carried)
MS="_count" if MODE=="count" else ""                       # the fits' file tag for count burdens
PS2="cargo12t"                                             # burden model 2: TE / non-TE x the six locations of model 1
SUF=f"_x_obio1cobio1cbio1c_re0obio1cgarden_{PS2}_refid"+MS+"_intall"+MT
SCS=f"_x_obio1cobio1cbio1c_{PS2}"+MS+MT
PR=f"{G}/final_models_pooled_all"                                   # the reported model, for comparison
SUFR="_x_obio1cobio1cbio1c_re0obio1cgarden_all6_refid"+MS+"_intall"+MT; SCSR="_x_obio1cobio1cbio1c_all6"+MS+MT
LOCS=["cds","utr","intron","rte","promoter","intergenic"]; LOCN={"cds":"CDS","utr":"UTR","intron":"intron","rte":"reference TE",
                                                        "promoter":"promoter","intergenic":"intergenic"}
CT=[f"sv_TE{l}" for l in LOCS]+[f"sv_nTE{l}" for l in LOCS]
COLT={"cds":"#7A2E00","utr":"#A3480F","intron":"#C96A2B","rte":"#D9834A","promoter":"#E39A5C","intergenic":"#F2C79E"}
COLN={"cds":"#2F2551","utr":"#4A3B6B","intron":"#6B5A8E","rte":"#7E6F9E","promoter":"#9084AE","intergenic":"#C6BCD8"}
def parts(t):
    s=t.split(":")[0].replace("sv_","")
    return ("TE",s[2:]) if s.startswith("TE") else ("nTE",s[3:])
def LAB(t):
    c,l=parts(t); return f"{'TE' if c=='TE' else 'non-TE'} content · {LOCN[l]}"
def COL(t):
    c,l=parts(t); return (COLT if c=="TE" else COLN)[l]
CO=pd.read_csv(f"{PA}/coef_M2p_reml{SUF}.csv").set_index("term")
VC=pd.read_csv(f"{PA}/varcomp_M2p_reml{SUF}.csv")
VV=pd.read_csv(f"{PA}/vcov_M2p_reml{SUF}.csv",index_col=0)
LLR=pd.read_csv(f"{PA}/loglik_M2p_reml{SUF}.csv").iloc[0]
ll=lambda d,n,s: pd.read_csv(f"{d}/loglik_{n}{s}.csv").iloc[0]
LRT={t: stats.chi2.sf(2*(ll(PA,"M2p_ml",SUF).logLik-ll(PA,f"M2p_ml_drop_{t}",SUF).logLik),1) for t in CT}
SCL=pd.read_csv(f"{PA}/pooled_rate_scale{SCS}.csv").set_index("context")
VPS={f"sv_{c}": SCL.loc[c,"sd_rate"]*SCL.loc[c,"med_called"] for c in SCL.index}
_SB=pd.read_csv(f"{G}/founder_burden_event_minor.csv")   # the fitted SNP term: z(minor coding SNPs carried) in count mode (2026-10-16), z(rate) in rate mode
VPS["snp_CDS"]=(_SB.snp_all_CDS_all.std(ddof=1) if MODE=="count" else (_SB.snp_all_CDS_all/_SB.called_snp_all_CDS_all).std(ddof=1)*_SB.called_snp_all_CDS_all.median())   # minor alleles per SD
PV=lambda t: 100/VPS[t.split(":")[0]]                    # per SD -> % fitness per carried variant
COR=pd.read_csv(f"{PR}/coef_M2p_reml{SUFR}.csv").set_index("term")
SCR=pd.read_csv(f"{PR}/pooled_rate_scale{SCSR}.csv").set_index("context")
VPR={f"sv_{c}": SCR.loc[c,"sd_rate"]*SCR.loc[c,"med_called"] for c in SCR.index}
# main effects: Freedman-Lane permutation p (20,000, `_sv_burden_main_perm_count.py`) for model 2 and model 1
PM2=pd.read_csv(f"{PA}/perm_main_effects_{PS2}{MS}{MT}.csv").set_index("term")["PERMUTATION p"]
PM1=pd.read_csv(f"{PR}/perm_main_effects_all6{MS}{MT}.csv").set_index("term")["PERMUTATION p"]
print(f"burden model 2: logLik (REML) {LLR.logLik:.3f}, df {int(LLR.df)}, singular {LLR.singular}")
print("\nvariants per SD of each burden (the per-carried-variant divisor):")
for t in CT: print(f"  {t:18s} {VPS[t]:8.1f}")
"""

md_counts = """## 1 · What enters the model

Passing SV events per burden term: content (rows) × location (columns), each cell one term with its total and
the insertion / deletion split; colour on a log scale. Each class's burden pools both. TE content is mostly insertions, because few deletions remove TE
sequence. Non-TE content in coding sequence is mostly deletions."""

code_counts = r"""
CAT=pd.read_csv(f"{G}/sv_event_catalog.csv"); EVC=pd.read_csv(f"{G}/graffite/sv_repeat_class_events.csv")   # families (§8)
A=CAT[CAT.passes].merge(pd.read_csv(f"{G}/sv_event_classes.csv",usecols=["key","span_te","te"]),on="key",validate="1:1")   # content: one source (`_sv_event_classes.py`)
A["loc"]=A.context.map({"CDS":"cds","UTR":"utr","intron":"intron","TE":"rte","promoter":"promoter","intergenic":"intergenic"})   # location: the catalogue's `context` (model 1's six)
assert A["loc"].notna().all()
A["cont"]=np.where(A.te,"TE","nTE")
A["cls"]="sv_"+A.cont+A["loc"]
n=pd.crosstab(A.cls,A.kind).reindex(CT).fillna(0).astype(int)
# content (rows) x location (columns): each cell one burden term, its total and the insertion / deletion split
from matplotlib.colors import LogNorm
ROWS=[("TE","TE content"),("nTE","non-TE content")]; COLS=LOCS; CN=LOCN
tot=n.sum(1); cmap=plt.get_cmap("YlOrBr"); norm=LogNorm(vmin=tot.min(),vmax=tot.max())
fig,a=plt.subplots(figsize=(11,2.6))
for r,(c,clab) in enumerate(ROWS):
    for x,l in enumerate(COLS):
        t=f"sv_{c}{l}"; v=int(tot[t]); dark=norm(v)>0.6; tc="white" if dark else "0.15"
        a.add_patch(plt.Rectangle((x,r),1,1,facecolor=cmap(norm(v)),edgecolor="white",lw=2))
        a.text(x+0.5,r+0.42,f"{v:,}",ha="center",va="center",fontsize=10,color=tc)
        a.text(x+0.5,r+0.72,f"ins {n.loc[t,'ins']:,} · del {n.loc[t,'del']:,}",ha="center",va="center",fontsize=6.6,color=tc)
a.set_xlim(0,len(COLS)); a.set_ylim(len(ROWS),0)
a.set_xticks(np.arange(len(COLS))+0.5); a.set_xticklabels([CN[l] for l in COLS],fontsize=8.5); a.xaxis.tick_top()
a.set_yticks(np.arange(len(ROWS))+0.5); a.set_yticklabels([lab for _,lab in ROWS],fontsize=8.5)
for sp_ in a.spines.values(): sp_.set_visible(False)
a.tick_params(length=0)
cb=fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=cmap),ax=a,fraction=0.03,pad=0.02); cb.set_label("passing SV events (log scale)",fontsize=8)
save(fig,"cargo_burden_counts",nb=True); plt.show()
t=n.assign(total=n.sum(1)); t.index=[LAB(i) for i in t.index]
print(t.to_string()); print(f"\ntotal passing events: {int(n.values.sum()):,} (every passing event of the burden model)")
"""

md_cor = """## 2 · How separable are the ten burdens?

Correlation across the 231 founders between the ten standardised burdens, and each predictor's variance
inflation factor within the model's fixed effects. A VIF of 10 means the coefficient's variance is ten
times what it would be with an uncorrelated predictor. The reported six-context model has the same
problem (its VIFs are listed for reference), for the same reason: every burden tracks how many rare alleles a
founder carries overall."""

code_cor = r"""
FB=pd.read_csv(f"{G}/founder_burden_event_{PS2}{MT}.csv",dtype={"founder":str})   # model 2's table (`_sv_burden_class_build.py --loc6`)
bur=lambda car,cal: car if MODE=="count" else car/cal          # the burden as the model enters it
Z=pd.DataFrame({t:bur(FB[f"ins_all_{t[3:]}_all"]+FB[f"del_all_{t[3:]}_all"],
                      FB[f"called_ins_all_{t[3:]}_all"]+FB[f"called_del_all_{t[3:]}_all"]) for t in CT})
Z=(Z-Z.mean())/Z.std()
FR=pd.read_csv(f"{G}/founder_burden_event{MT}.csv",dtype={"founder":str}).set_index("founder")
LG=pd.DataFrame({"snp_CDS":bur(FR.snp_all_CDS_all,FR.called_snp_all_CDS_all),"cactus":FR.is_cactus.astype(float)})   # as fitted (count in count mode since 2026-10-16)
Z.index=FB.founder; Z=Z.join(LG[["snp_CDS","cactus"]]); Z["obio1c"]=FB.set_index("founder").bio1
Cm=Z[CT].corr()
fig,axs=plt.subplots(1,2,figsize=(13,4.6),gridspec_kw=dict(wspace=0.45,width_ratios=[1.15,1]))
a=axs[0]; im=a.imshow(Cm.values,cmap="RdBu_r",vmin=-1,vmax=1)
a.set_xticks(range(len(CT))); a.set_yticks(range(len(CT)))
lab=[LAB(t).replace(" content · "," · ") for t in CT]
a.set_xticklabels(lab,rotation=55,ha="right",fontsize=7); a.set_yticklabels(lab,fontsize=7)
for i in range(len(CT)):
    for j in range(len(CT)):
        a.text(j,i,f"{Cm.values[i,j]:.2f}",ha="center",va="center",fontsize=5.6,
               color="white" if abs(Cm.values[i,j])>0.6 else "0.2")
plt.colorbar(im,ax=a,fraction=0.04)
a.annotate("a   correlation between burdens",xy=(0,1.03),xycoords="axes fraction",fontsize=8.6,fontweight="bold",color="0.3")
P=Z[["snp_CDS"]+CT+["cactus","obio1c"]].astype(float); P=(P-P.mean())/P.std()
vif=pd.Series(np.diag(np.linalg.inv(np.corrcoef(P.values.T))),index=P.columns)
a=axs[1]; style(a,axis="x"); y=np.arange(len(vif))[::-1]
a.barh(y,vif.values,color=["0.4"]+[COL(t) for t in CT]+["0.7","#8C6D1F"],height=0.66)
a.axvline(10,color="0.4",lw=0.9,ls=(0,(4,2)))
a.set_yticks(y); a.set_yticklabels(["SNPs, coding"]+lab+["assembly route","origin climate"],fontsize=7)
a.set_xlabel("variance inflation factor",fontsize=8.5)
a.annotate("b   VIF in the fixed effects",xy=(0,1.03),xycoords="axes fraction",fontsize=8.6,fontweight="bold",color="0.3")
save(fig,"cargo_burden_collinearity",nb=True); plt.show()
print("VIF, burden model 2:"); print(vif.round(1).to_string())
R6=LG[["snp_CDS","cactus"]].copy()
for c in ["CDS","UTR","intron","TE","promoter","intergenic"]:
    R6[f"sv_{c}"]=bur(FR[f"ins_all_{c}_all"]+FR[f"del_all_{c}_all"],FR[f"called_ins_all_{c}_all"]+FR[f"called_del_all_{c}_all"])
R6["obio1c"]=FR.bio1; R6=(R6-R6.mean())/R6.std()
print("\nVIF, burden model 1:")
print(pd.Series(np.diag(np.linalg.inv(np.corrcoef(R6.values.T))),index=R6.columns).round(1).to_string())
"""

md_main = """## 3 · The burden effects

Each burden's effect at a garden of **average temperature** (13.5 °C; `bio1c` is centred), in % fitness
per carried event and as the fitted coefficient per SD of the burden, 95% CI. Filled markers: Freedman-Lane permutation
p < 0.05. Below, burden model 1's six location terms, for comparison."""

code_main = r"""
def forest(terms,co,pvf,suffix,fname,lab=LAB,col=COL,title="",pm=None):
    fig,axs=plt.subplots(1,2,figsize=(12.6,0.42*len(terms)+1.4),gridspec_kw=dict(wspace=0.55))
    yy=np.arange(len(terms))[::-1]*1.0
    for ax,mode,xl in ((axs[0],"pv","% fitness per carried event  (95% CI)"),
                       (axs[1],"sd","coefficient per SD of the burden  (95% CI)")):
        style(ax); ax.axvline(0,color="0.5",lw=1,ls=(0,(4,2)),zorder=0)
        for k,t in enumerate(terms):
            n=t+suffix; kf=pvf(t) if mode=="pv" else 1.0
            e,se=co.loc[n,"estimate"]*kf,co.loc[n,"se"]*kf; p=pm[t] if (pm is not None and not suffix) else co.loc[n,"p"]
            ax.errorbar(e,yy[k],xerr=1.96*se,fmt="o",ms=6,lw=1.5,capsize=2.5,color=col(t),
                        markerfacecolor=col(t) if p<0.05 else "white",zorder=3)
        ax.set_yticks(yy); ax.set_yticklabels([lab(t) for t in terms],fontsize=8); ax.set_xlabel(xl,fontsize=8.5)
    for k,t in enumerate(terms):
        axs[1].annotate(("perm p = " if (pm is not None and not suffix) else "p = ")+f"{(pm[t] if (pm is not None and not suffix) else co.loc[t+suffix,'p']):.3g}",xy=(1.03,yy[k]),xycoords=("axes fraction","data"),
                        ha="left",va="center",fontsize=7,color="0.35")
    if title: axs[0].annotate(title,xy=(0,1.04),xycoords="axes fraction",fontsize=8.6,fontweight="bold",color="0.3")
    save(fig,fname,nb=True); plt.show()
forest(CT,CO,PV,"","cargo_burden_main",title="a   burden model 2: content x location",pm=PM2)
R6T=["sv_CDS","sv_UTR","sv_intron","sv_TE","sv_promoter","sv_intergenic"]
L6={"sv_CDS":"CDS","sv_UTR":"UTR","sv_intron":"intron","sv_TE":"reference TE (location)","sv_promoter":"promoter",
    "sv_intergenic":"intergenic"}
forest(R6T,COR,lambda t:100/VPR[t.split(":")[0]],"","cargo_burden_main_reported",
       lab=lambda t:L6[t],col=lambda t:"#4A3B6B",title="b   burden model 1: location only",pm=PM1)
rows=[]
for t in CT:
    rows.append(dict(term=LAB(t),events_per_SD=round(VPS[t],1),pct_per_event=CO.loc[t,"estimate"]*PV(t),
                     ci_lo=(CO.loc[t,"estimate"]-1.96*CO.loc[t,"se"])*PV(t),ci_hi=(CO.loc[t,"estimate"]+1.96*CO.loc[t,"se"])*PV(t),
                     beta_SD=CO.loc[t,"estimate"],z=CO.loc[t,"z"],wald_p=CO.loc[t,"p"],perm_p=PM2[t]))
print("BURDEN EFFECTS at an average-temperature garden (burden model 2)\n")
print(pd.DataFrame(rows).round(4).to_string(index=False))
"""

md_inter = """## 4 · How the effects change with garden temperature

Each burden's interaction with garden temperature: the change in its effect per °C of garden mean
annual temperature, with Wald, likelihood-ratio (that one interaction dropped from the ML fit, 1 df) and
**permutation** p-values. Filled markers: permutation p < 0.05.

**Significance is judged on the permutation null.** Each of 1,000 replicates shuffles which temperature belongs
to which garden and refits this model on the same minor-allele burden table, so founders keep their burdens and
kinship and only the garden ↔ temperature pairing is destroyed (`_submit_perm_minor.sh`). The model's own Wald and
LRT p-values are anti-conservative here, because the interactions rest on 31 gardens and some garden slopes sit at
the variance boundary; the null SD of z (printed) shows by how much."""

code_inter = r"""
TI=[f"{t}:bio1c" for t in CT]
# PERMUTATION NULL (garden temperatures shuffled across gardens, model refitted; `_submit_perm_minor.sh`), on the same
# minor-allele burden table as this fit
import glob as _glob
_pf=_glob.glob(f"{PA}/perm/perm_M2p_reml{SUF}_*.csv")
if _pf:
    PERM=pd.concat([pd.read_csv(x) for x in _pf],ignore_index=True)
    NPERM=int(PERM.seed.nunique())
    PP={t:(np.sum(np.abs(PERM[PERM.term==f"{t}:bio1c"].z.to_numpy())>=abs(CO.loc[f"{t}:bio1c","z"]))+1)/(NPERM+1) for t in CT}
    PSD={t:PERM[PERM.term==f"{t}:bio1c"].z.std(ddof=1) for t in CT}
else:                                                      # no permutation null for this fit (count burdens): LRT p
    NPERM=0; PP=dict(LRT); PSD={t:np.nan for t in CT}
    print("NO PERMUTATION NULL for this fit: 'perm p' below is the likelihood-ratio p\n")
fig,a=plt.subplots(figsize=(7.4,0.42*len(CT)+1.4)); style(a); a.axvline(0,color="0.5",lw=1,ls=(0,(4,2)))
yy=np.arange(len(CT))[::-1]
for k,t in enumerate(CT):
    e,se=CO.loc[f"{t}:bio1c","estimate"]*PV(t),CO.loc[f"{t}:bio1c","se"]*PV(t)
    a.errorbar(e,yy[k],xerr=1.96*se,fmt="o",ms=6,lw=1.5,capsize=2.5,color=COL(t),
               markerfacecolor=COL(t) if PP[t]<0.05 else "white")
    a.annotate(f"perm p = {PP[t]:.3g}",xy=(1.02,yy[k]),xycoords=("axes fraction","data"),fontsize=7,color="0.35",va="center")
a.set_yticks(yy); a.set_yticklabels([LAB(t) for t in CT],fontsize=8)
a.set_xlabel("change in % fitness per carried event, per °C of garden temperature (95% CI)",fontsize=8)
save(fig,"cargo_burden_interactions",nb=True); plt.show()
rows=[dict(term=LAB(t),pct_per_event_per_degC=CO.loc[f"{t}:bio1c","estimate"]*PV(t),
           beta_SD_per_degC=CO.loc[f"{t}:bio1c","estimate"],z=CO.loc[f"{t}:bio1c","z"],
           wald_p=CO.loc[f"{t}:bio1c","p"],LRT_p=LRT[t],perm_p=PP[t],null_SD_z=PSD[t]) for t in CT]
print(f"BURDEN x GARDEN TEMPERATURE (permutation null: {NPERM} replicates)\n"); print(pd.DataFrame(rows).round(4).to_string(index=False))
print(f"\npermutation p < 0.05: {[LAB(t) for t in CT if PP[t]<0.05]}")
"""

md_contrast = """## 5 · The questions this model was built for

Contrasts between coefficients of the **same fit**, on the per-carried-event scale, with SEs from the
fitted covariance matrix (`vcov`), so the correlation between the two estimates is accounted for.

- **TE vs non-TE at the same location.** Does an event that adds or removes TE sequence in a promoter
  cost more or less than one that adds or removes other sequence there? This is the content question
  directly, and it compares two burdens that share a location, so collinearity hurts it less than single
  coefficients.
- **TE in promoters vs TE in intergenic sequence.** Does TE content matter more next to a gene?

Each is tested for the main effect (average-temperature garden) and for the temperature interaction. The
interaction contrasts inherit the caveat of §4."""

code_contrast = r"""
def contrast(t1,t2,suffix=""):
    n1,n2=t1+suffix,t2+suffix; a1,a2=PV(t1),PV(t2)
    e=a1*CO.loc[n1,"estimate"]-a2*CO.loc[n2,"estimate"]
    v=a1**2*VV.loc[n1,n1]+a2**2*VV.loc[n2,n2]-2*a1*a2*VV.loc[n1,n2]
    se=np.sqrt(v); return e,se,2*stats.norm.sf(abs(e/se))
PAIRS=[(f"sv_TE{l}",f"sv_nTE{l}",f"TE vs non-TE content, {LOCN[l]}") for l in LOCS]+\
      [("sv_TEpromoter","sv_TEintergenic","TE content: promoter vs intergenic"),
       ("sv_nTEpromoter","sv_nTEintergenic","non-TE content: promoter vs intergenic")]
rows=[]
for t1,t2,lab in PAIRS:
    for suf,what in (("","main effect (% per event)"),(":bio1c","x temperature (% per event per °C)")):
        e,se,p=contrast(t1,t2,suf); rows.append(dict(contrast=lab,quantity=what,difference=e,se=se,
                                                     ci_lo=e-1.96*se,ci_hi=e+1.96*se,p=p))
R=pd.DataFrame(rows)
fig,axs=plt.subplots(1,2,figsize=(12.6,3.9),gridspec_kw=dict(wspace=0.75))
for a,(what,L) in zip(axs,[("main effect (% per event)","a   main effect"),("x temperature (% per event per °C)","b   x garden temperature")]):
    style(a); a.axvline(0,color="0.5",lw=1,ls=(0,(4,2))); d=R[R.quantity==what].reset_index(drop=True)
    yy=np.arange(len(d))[::-1]
    for k,r in d.iterrows():
        a.errorbar(r.difference,yy[k],xerr=1.96*r.se,fmt="o",ms=6,lw=1.5,capsize=2.5,color="0.25",
                   markerfacecolor="0.25" if r.p<0.05 else "white")
    a.set_yticks(yy); a.set_yticklabels(d.contrast,fontsize=7.6); a.set_xlabel(f"difference, {what}",fontsize=8)
    a.annotate(L,xy=(0,1.04),xycoords="axes fraction",fontsize=8.6,fontweight="bold",color="0.3")
save(fig,"cargo_burden_contrasts",nb=True); plt.show()
print("CONTRASTS (first minus second; filled = p < 0.05)\n"); print(R.round(4).to_string(index=False))
"""

md_fit = """## 6 · Does content improve the model?

Both models are fitted by maximum likelihood on the same 7,161 rows with the same response and
covariates, so their AICs compare directly. The cargo model spends more parameters: four more burdens,
each with an interaction and a random garden slope. It earns them only if its log-likelihood rises by
more than that cost."""

code_fit = r"""
a=ll(PA,"M2p_ml",SUF); b=ll(PR,"M2p_ml",SUFR)
T=pd.DataFrame([dict(model="burden model 1: location only (6 burdens)",logLik=b.logLik,df=int(b.df),AIC=2*b.df-2*b.logLik,singular=b.singular),
                dict(model="burden model 2: content x location (12 burdens)",logLik=a.logLik,df=int(a.df),AIC=2*a.df-2*a.logLik,singular=a.singular)])
T["dAIC_vs_model1"]=T.AIC-T.AIC.iloc[0]
print(T.round(2).to_string(index=False))
print(f"\nthe cargo model has {int(a.df-b.df)} more parameters; its log-likelihood is {a.logLik-b.logLik:+.2f} higher")
"""

md_vc = """## 7 · Variance components

Random-effect variances of the REML fit. A random garden slope near zero sits at the boundary; with ten
slopes several are expected there, which is what makes the fit singular. The reported six-context model
is also singular."""

code_vc = r"""
v=VC.copy(); v["label"]=[(LAB(x) if isinstance(x,str) and x.startswith("sv_") else x) for x in v.var1]
print(v[["grp","label","vcov"]].to_string(index=False)); print(f"\nsingular: {LLR.singular}")
"""

md_comp = """## 8 · What TE sequence is in coding exons?

The 334 passing events whose added (insertion) or removed (deletion) sequence is at least half TE and whose
flanks sit in protein-coding CDS, compared with the TE-content events everywhere else. **a** superfamily
composition; **b** the commonest families in coding exons (library entries of one family merged, so ONSEN
= every `ATCOPIA78` entry). Below, size, age (divergence from the consensus) and minor-allele frequency among founders.
TE genes carry no CDS rows in this annotation, and the TE-derived "protein-coding" genes are removed from the
gene models (Definitions), so these are TE sequences in host protein-coding exons, not TEs inside TE genes."""

code_comp = r"""
import re
A2=A.merge(EVC[["rep_key","top_superfamily","top_family","top_div"]],left_on="key",right_on="rep_key")
SFM={"RC/Helitron":"Helitron","LTR/Copia":"LTR/Copia","LTR/Gypsy":"LTR/Gypsy","LINE/L1":"LINE/L1","DNA/MULE-MuDR":"MuDR",
     "DNA/MuDR":"MuDR","DNA/PIF-Harbinger":"PIF-Harbinger","DNA/Harbinger":"PIF-Harbinger","DNA/hAT":"hAT","DNA/HAT":"hAT",
     "DNA/CMC-EnSpm":"CACTA","DNA/En-Spm":"CACTA","SINE/tRNA":"SINE","SINE":"SINE"}
A2["sf"]=A2.top_superfamily.map(SFM).fillna("other TE")
A2["fam"]=A2.top_family.map(lambda f: re.sub(r"(_I|-I|_LTR|-LTR|LTR|_INT)$","",re.sub(r"_AT\dTE\d+$","",str(f))))
TEA=A2[A2.cont=="TE"]; IN=TEA[TEA["loc"]=="cds"]; OUT_=TEA[TEA["loc"]!="cds"]
SFO=["LTR/Copia","LTR/Gypsy","LINE/L1","Helitron","MuDR","PIF-Harbinger","hAT","CACTA","SINE","other TE"]
comp=pd.DataFrame({"events_in_CDS":IN.sf.value_counts(),"pct_in_CDS":100*IN.sf.value_counts(normalize=True),
                   "pct_TE_events_elsewhere":100*OUT_.sf.value_counts(normalize=True)}).reindex(SFO).fillna(0)
fig,axs=plt.subplots(1,2,figsize=(13,3.9),gridspec_kw=dict(wspace=0.4,width_ratios=[1.25,1]))
a=axs[0]; style(a,axis="y"); x=np.arange(len(SFO))
a.bar(x-0.19,comp.pct_in_CDS,width=0.36,color="#7A2E00",label=f"TE content in CDS ({len(IN)} events)")
a.bar(x+0.19,comp.pct_TE_events_elsewhere,width=0.36,color="0.72",label=f"TE content elsewhere ({len(OUT_):,} events)")
a.set_xticks(x); a.set_xticklabels(SFO,fontsize=7.4,rotation=30,ha="right"); a.set_ylabel("% of events",fontsize=8.5)
a.legend(fontsize=7,frameon=False)
a.annotate("a   superfamily",xy=(0,1.04),xycoords="axes fraction",fontsize=8.6,fontweight="bold",color="0.3")
a=axs[1]; style(a,axis="x"); tf=IN.fam.value_counts().head(12); y=np.arange(len(tf))[::-1]
cols=[("#D62728" if f=="ATCOPIA78" else "#1F4E79" if IN[IN.fam==f].sf.iloc[0].startswith("LTR") else "0.6") for f in tf.index]
a.barh(y,tf.values,color=cols,height=0.66); a.set_yticks(y)
a.set_yticklabels([("ONSEN (ATCOPIA78)" if f=="ATCOPIA78" else f) for f in tf.index],fontsize=7.4)
a.set_xlabel("TE-content coding events",fontsize=8.5)
a.annotate("b   commonest families (blue = LTR, red = ONSEN)",xy=(0,1.04),xycoords="axes fraction",fontsize=8.6,
           fontweight="bold",color="0.3")
save(fig,"cargo_burden_cds_te_composition",nb=True); plt.show()
print("SUPERFAMILY COMPOSITION, TE-content events in CDS vs elsewhere\n"); print(comp.round(1).to_string())
print(f"\nkinds in CDS: {IN.kind.value_counts().to_dict()}")
for lab,d in (("in CDS",IN),("elsewhere",OUT_)):
    print(f"TE content {lab:10s}: median size ins {d[d.kind=='ins'].size_bp.median():.0f} bp, del {d[d.kind=='del'].size_bp.median():.0f} bp; "
          f"median divergence {d.top_div.median():.1f}%; median minor-allele frequency {(np.minimum(d.n_carriers,d.n_called-d.n_carriers)/d.n_called).median():.3f}")
"""

md_ltr = """## 9 · Which TEs carry the coding effect?

§8 showed TE sequence in coding exons is mostly LTR retrotransposons, with ONSEN the commonest family. Two
refits of the same model split the coding TE burden:

- **`cargo11`**: LTR (Copia + Gypsy + unassigned LTR, 245 events) and other TE (89 events) as separate burdens;
- **`cargo11n`**: the same, with ONSEN removed from the LTR burden (its 28 events leave the model).

Everything else is unchanged. The contrast LTR − other uses the fitted covariance, as in §5. The
interaction p-values carry the caveat of §4."""

code_ltr = r"""
rows=[]; CMP=[]
for ps,lab in ((PS2,"TE vs non-TE"),("cargo11_loc6","LTR split"),("cargo11n_loc6","LTR split, ONSEN removed")):
    S_=f"_x_obio1cobio1cbio1c_re0obio1cgarden_{ps}_refid{MS}_intall{MT}"
    C_=pd.read_csv(f"{PA}/coef_M2p_reml{S_}.csv").set_index("term"); V_=pd.read_csv(f"{PA}/vcov_M2p_reml{S_}.csv",index_col=0)
    sc_=pd.read_csv(f"{PA}/pooled_rate_scale_x_obio1cobio1cbio1c_{ps}{MS}{MT}.csv").set_index("context")
    m_=ll(PA,"M2p_ml",S_); CMP.append(dict(model=lab,logLik=m_.logLik,df=int(m_.df),AIC=2*m_.df-2*m_.logLik))
    k={}
    for t in [x for x in C_.index if x.startswith("sv_") and x.split(":")[0].endswith("cds")]:
        c=t.split(":")[0][3:]; k[t]=100/(sc_.loc[c,"sd_rate"]*sc_.loc[c,"med_called"])
        lrt=np.nan
        if ":" in t: lrt=stats.chi2.sf(2*(m_.logLik-ll(PA,f"M2p_ml_drop_{t.split(':')[0]}",S_).logLik),1)
        rows.append(dict(model=lab,term=t.split(":")[0],quantity="x temperature (%/event/°C)" if ":" in t else "main (%/event)",
                         estimate=C_.loc[t,"estimate"]*k[t],se=C_.loc[t,"se"]*k[t],p=C_.loc[t,"p"],LRT_p=lrt,events_per_SD=100/k[t]))
    if ps!=PS2:
        a_=[x for x in C_.index if x.startswith("sv_TEltr") and x.endswith("cds")][0]
        for suf,q in (("","main (%/event)"),(":bio1c","x temperature (%/event/°C)")):
            n1,n2=a_+suf,"sv_TEothcds"+suf; e=k[n1]*C_.loc[n1,"estimate"]-k[n2]*C_.loc[n2,"estimate"]
            se=np.sqrt(k[n1]**2*V_.loc[n1,n1]+k[n2]**2*V_.loc[n2,n2]-2*k[n1]*k[n2]*V_.loc[n1,n2])
            rows.append(dict(model=lab,term="contrast: LTR - other TE",quantity=q,estimate=e,se=se,p=2*stats.norm.sf(abs(e/se)),LRT_p=np.nan,events_per_SD=np.nan))
RL=pd.DataFrame(rows)
NM={"sv_TEcds":"TE in CDS","sv_nTEcds":"non-TE in CDS","sv_TEltrcds":"LTR TE in CDS","sv_TEothcds":"other TE in CDS",
    "sv_TEltrNoOnsencds":"LTR TE in CDS, no ONSEN","contrast: LTR - other TE":"LTR − other TE"}
fig,axs=plt.subplots(1,2,figsize=(12.6,4.4),gridspec_kw=dict(wspace=0.6))
for a,(q,L) in zip(axs,[("main (%/event)","a   main effect, % fitness per carried event"),
                        ("x temperature (%/event/°C)","b   x garden temperature, per °C")]):
    style(a); a.axvline(0,color="0.5",lw=1,ls=(0,(4,2))); d=RL[RL.quantity==q].reset_index(drop=True); yy=np.arange(len(d))[::-1]
    for i,r in d.iterrows():
        c={"TE vs non-TE":"#7A2E00","LTR split":"#1F4E79","LTR split, ONSEN removed":"#4E81BD"}[r.model]
        a.errorbar(r.estimate,yy[i],xerr=1.96*r.se,fmt="D" if "contrast" in r.term else "o",ms=6,lw=1.5,capsize=2.5,color=c,
                   markerfacecolor=c if r.p<0.05 else "white")
    a.set_yticks(yy); a.set_yticklabels([f"{NM[t]}  [{m}]" for t,m in zip(d.term,d.model)],fontsize=6.8)
    a.annotate(L,xy=(0,1.03),xycoords="axes fraction",fontsize=8.6,fontweight="bold",color="0.3")
save(fig,"cargo_burden_ltr_split",nb=True); plt.show()
print(RL.round(4).to_string(index=False))
CM=pd.DataFrame(CMP); CM["dAIC_vs_TE_nonTE"]=CM.AIC-CM.AIC.iloc[0]; print("\nfit (ML):"); print(CM.round(2).to_string(index=False))
"""

md_size = """## 9b · TE content, or size, or frequency?

TE sequence in coding exons is mostly whole elements, and rarer than other coding SVs; non-TE coding SVs are mostly
short. So the TE · CDS cost could be a cost of **large** coding SVs, or of **rare** ones, rather than of TE content.
Here the distributions, how size and TE content relate, and the **frequency** split (`POOL_SET=cargo12f`: minor-allele
count among called founders ≤ 5 rare / > 5 common, each coding class split in two, every other term unchanged; the
decisive comparison is rare TE vs rare non-TE, same frequency, different content).

**Every size test is in `sv_burden_size_vs_te.ipynb`** (content × size split, size instead of content, size as a
covariate, continuous TE fraction × length, sequencing panels, the size-conditioned label shuffle) and the size × location
model in `sv_burden_size.ipynb`; they are not repeated here."""

md_size_dist = """### The distributions

**a** SV length of coding SVs, TE vs non-TE content (log scale; dashed = the 500 bp split used in
`sv_burden_size_vs_te.ipynb`). **b** minor-allele count among called founders (dashed = the split at 5). **c** both at
once, one point per coding SV. The counts in each cell of the two splits are printed below."""

code_size_dist = r"""
B12=A[A["loc"]=="cds"].copy(); B12["mac"]=np.minimum(B12.n_carriers,B12.n_called-B12.n_carriers)
CCOL={"TE":"#7A2E00","nTE":"0.45"}; CLAB={"TE":"TE content","nTE":"non-TE content"}
fig,axs=plt.subplots(1,3,figsize=(15,3.8),gridspec_kw=dict(wspace=0.32))
a=axs[0]; style(a,axis="y"); bins=np.logspace(np.log10(50),np.log10(B12.size_bp.max()),40)
for c in ("nTE","TE"):
    v=B12[B12.cont==c].size_bp; a.hist(v,bins=bins,histtype="stepfilled",alpha=0.45,color=CCOL[c],label=f"{CLAB[c]} (n = {len(v)}, median {v.median():.0f} bp)")
a.axvline(500,color="0.2",ls="--",lw=1); a.set_xscale("log"); a.set_xlabel("SV length (bp)"); a.set_ylabel("coding SVs"); a.legend(fontsize=7,frameon=False)
a.annotate("a",xy=(-0.12,1.03),xycoords="axes fraction",fontsize=11)
a=axs[1]; style(a,axis="y"); mb=np.arange(-0.5,106,2)
for c in ("nTE","TE"):
    v=B12[B12.cont==c].mac; a.hist(v,bins=mb,histtype="stepfilled",alpha=0.45,color=CCOL[c],density=True,label=f"{CLAB[c]} (median {v.median():.0f})")
a.axvline(5.5,color="0.2",ls="--",lw=1); a.set_xlabel("minor-allele count (founders carrying the minor allele)"); a.set_ylabel("share of coding SVs (density)")
a.set_xlim(-1,60); a.legend(fontsize=7,frameon=False); a.annotate("b",xy=(-0.12,1.03),xycoords="axes fraction",fontsize=11)
a=axs[2]; style(a); jit=np.random.default_rng(0).uniform(-0.3,0.3,len(B12))
for c in ("nTE","TE"):
    m=(B12.cont==c).to_numpy(); a.scatter(B12.size_bp[m],B12.mac[m]+jit[m],s=7,alpha=0.45,color=CCOL[c],lw=0,label=CLAB[c])
a.axvline(500,color="0.2",ls="--",lw=1); a.axhline(5.5,color="0.2",ls="--",lw=1); a.set_xscale("log"); a.set_yscale("symlog",linthresh=10)
a.set_xlabel("SV length (bp)"); a.set_ylabel("minor-allele count"); a.legend(fontsize=7,frameon=False,markerscale=2)
a.annotate("c",xy=(-0.12,1.03),xycoords="axes fraction",fontsize=11)
save(fig,"cargo_burden_cds_size_freq_dist",nb=True); plt.show()
print("coding SVs per cell")
print("  by size:\n"+pd.crosstab(B12.cont.map(CLAB),np.where(B12.size_bp>=500,">= 500 bp","< 500 bp")).to_string())
print("  by frequency:\n"+pd.crosstab(B12.cont.map(CLAB),np.where(B12.mac<=5,"rare (MAC <= 5)","common (MAC > 5)")).to_string())
print(f"  Spearman(size, MAC) among coding SVs: {stats.spearmanr(B12.size_bp,B12.mac).statistic:+.2f}")
"""

code_size = r"""
def split_section(ps,T4,cqs,fname):
    S_=f"_x_obio1cobio1cbio1c_re0obio1cgarden_{ps}_refid{MS}_intall{MT}"
    C_=pd.read_csv(f"{PA}/coef_M2p_reml{S_}.csv").set_index("term"); V_=pd.read_csv(f"{PA}/vcov_M2p_reml{S_}.csv",index_col=0)
    SC_=pd.read_csv(f"{PA}/pooled_rate_scale_x_obio1cobio1cbio1c_{ps}{MS}{MT}.csv").set_index("context")
    k_=lambda t: 100/(SC_.loc[t[3:],"sd_rate"]*SC_.loc[t[3:],"med_called"])
    l_=lambda n: pd.read_csv(f"{PA}/loglik_{n}{S_}.csv").iloc[0]
    LR_={t: stats.chi2.sf(2*(l_("M2p_ml").logLik-l_(f"M2p_ml_drop_{t}").logLik),1) for t,_,_ in T4}
    fig,axs=plt.subplots(1,2,figsize=(12.5,2.9),gridspec_kw=dict(wspace=0.75)); yy=np.arange(4)[::-1]
    for a,(suf,xl) in zip(axs,(("","% fitness per carried event, average-temperature garden"),(":bio1c","change per °C of garden temperature"))):
        style(a); a.axvline(0,color="0.5",lw=1,ls=(0,(4,2)))
        for k,(t,lab,col) in enumerate(T4):
            e,se=C_.loc[t+suf,"estimate"]*k_(t),C_.loc[t+suf,"se"]*k_(t); p=C_.loc[t+suf,"p"] if not suf else LR_[t]
            a.errorbar(e,yy[k],xerr=1.96*se,fmt="o",ms=6.5,lw=1.5,capsize=2.5,color=col,mfc=col if p<0.05 else "white")
            a.annotate(("p = " if not suf else "LRT p = ")+f"{p:.2g}",xy=(1.02,yy[k]),xycoords=("axes fraction","data"),fontsize=7,color="0.35",va="center")
        a.set_yticks(yy); a.set_yticklabels([l for _,l,_ in T4],fontsize=8); a.set_xlabel(xl,fontsize=8)
    save(fig,fname,nb=True); plt.show()
    for t,lab,_ in T4:
        print(f"  {lab:28s} main {C_.loc[t,'estimate']*k_(t):+.2f}% (p {C_.loc[t,'p']:.3g})   x temp {C_.loc[t+':bio1c','estimate']*k_(t):+.3f}%/°C (LRT p {LR_[t]:.3g})")
    rows=[]
    for a_,b_,q in cqs:
        for suf,w in (("","main"),(":bio1c","x temperature")):
            ka,kb=k_(a_),k_(b_); ta,tb=a_+suf,b_+suf
            d=C_.loc[ta,"estimate"]*ka-C_.loc[tb,"estimate"]*kb; se=np.sqrt(V_.loc[ta,ta]*ka**2+V_.loc[tb,tb]*kb**2-2*V_.loc[ta,tb]*ka*kb)
            rows.append(dict(question=q,contrast=f"{a_[3:]} − {b_[3:]}",quantity=w,difference=d,se=se,p=2*stats.norm.sf(abs(d/se))))
    print("\n  CONTRASTS (first minus second; % per carried event, or per °C)\n"); print(pd.DataFrame(rows).round(4).to_string(index=False))
    m_=l_("M2p_ml"); m10=pd.read_csv(f"{PA}/loglik_M2p_ml{SUF}.csv").iloc[0]
    print(f"\n  ML fit vs burden model 2: dAIC {(2*m_.df-2*m_.logLik)-(2*m10.df-2*m10.logLik):+.1f} ({int(m_.df)} vs {int(m10.df)} df)")
print("CODING SVs BY CONTENT x FREQUENCY (cargo12f, minor alleles)\n")
split_section("cargo12f_loc6",[("sv_TEcdsR","TE · CDS, rare (MAC <= 5)","#7A2E00"),("sv_TEcdsC","TE · CDS, common (MAC > 5)","#E39A5C"),
                          ("sv_nTEcdsR","non-TE · CDS, rare","#3A3A3A"),("sv_nTEcdsC","non-TE · CDS, common","#A3A3A3")],
              [("sv_TEcdsR","sv_nTEcdsR","content, among rare"),("sv_TEcdsC","sv_nTEcdsC","content, among common"),
               ("sv_TEcdsR","sv_TEcdsC","frequency, within TE"),("sv_nTEcdsR","sv_nTEcdsC","frequency, within non-TE")],"cargo_burden_cds_freq")
"""

md_sizete = """### How size and TE content relate

At the level of single SVs, length predicts TE content well: whole TEs are kilobases long, so a TE insertion is long
by construction (the peak at 3–10 kb is mostly full-length LTR elements), and a short sequence gives RepeatMasker
little to match, so short TE-derived SVs are under-called as TE. **a** share of SVs that are TE (≥ 50% TE) by length,
coding SVs and all passing SVs. **b** founder level: a founder's TE · CDS burden against the mean log length of the
coding SVs it carries (minor alleles).

The two are separable because they only partly overlap at the founder level, and every test that holds one fixed
points the same way: at the same size, TE and non-TE coding SVs differ in their temperature dependence, and size as a
covariate is null while TE · CDS keeps its interaction (`sv_burden_size_vs_te.ipynb` §1, §3). What the data cannot separate is TE
content from being a whole, long element: above 3 kb almost every coding SV is a TE, so long non-TE coding SVs are few."""

code_sizete = r"""
bins=[50,100,300,500,1000,3000,10000,1e9]; lab=["50-99","100-299","300-499","500-999","1-3k","3-10k",">10k"]
fig,axs=plt.subplots(1,2,figsize=(13,3.8),gridspec_kw=dict(wspace=0.3))
a=axs[0]; style(a,axis="y"); x=np.arange(len(lab)); rows=[]
for k_,(nm,d,col) in enumerate((("coding SVs",A[A["loc"]=="cds"],"#7A2E00"),("all passing SVs",A,"0.55"))):
    sh=d.assign(b=pd.cut(d.size_bp,bins,labels=lab,right=False)).groupby("b",observed=False).apply(lambda g: 100*(g.cont=="TE").mean())
    a.bar(x+(k_-0.5)*0.38,sh.to_numpy(),width=0.36,color=col,label=nm)
    te_=d.cont=="TE"; ls_=np.log10(d.size_bp)
    auc=stats.mannwhitneyu(ls_[te_],ls_[~te_]).statistic/(te_.sum()*(~te_).sum())
    rows.append(dict(set=nm,AUC_log_length_predicts_TE=round(auc,3),Spearman_span_te_log_length=round(stats.spearmanr(ls_,d.span_te).statistic,2)))
a.set_xticks(x); a.set_xticklabels(lab,fontsize=8); a.set_xlabel("SV length (bp)"); a.set_ylabel("% of SVs that are TE (>= 50% TE)")
a.legend(fontsize=7.5,frameon=False); a.annotate("a",xy=(-0.1,1.03),xycoords="axes fraction",fontsize=11)
FBz=pd.read_csv(f"{G}/founder_burden_event_cargo11z_loc6_minor.csv",dtype={"founder":str})   # `_sv_burden_class_build.py --loc6`
szv=(FBz.ins_all_cdssz_all+FBz.del_all_cdssz_all)/(FBz.called_ins_all_cdssz_all+FBz.called_del_all_cdssz_all)
te=(FBz.ins_all_TEcds_all+FBz.del_all_TEcds_all)/(FBz.called_ins_all_TEcds_all+FBz.called_del_all_TEcds_all)
ok_=np.isfinite(szv)&np.isfinite(te); szv,te=szv[ok_],te[ok_]
a=axs[1]; style(a); a.scatter(10**szv,100*te,s=14,color="#7A2E00",alpha=0.6,lw=0); a.set_xscale("log")
a.set_xlabel("founder's mean length of carried coding SVs (bp, geometric mean)"); a.set_ylabel("TE · CDS burden (% of events called)")
a.annotate(f"r = {np.corrcoef(szv,te)[0,1]:+.2f}",xy=(0.03,0.92),xycoords="axes fraction",fontsize=8.5,color="0.3")
a.annotate("b",xy=(-0.1,1.03),xycoords="axes fraction",fontsize=11)
save(fig,"cargo_burden_size_vs_te",nb=True); plt.show()
print(pd.DataFrame(rows).to_string(index=False))
d=A[A["loc"]=="cds"]
print(f"\ncoding SVs >= 2 kb: {int((d.size_bp>=2000).sum())}, of which non-TE {int(((d.size_bp>=2000)&(d.cont!='TE')).sum())}")
"""

md_genes = """## 10 · Which genes do coding SVs land in?

Every passing coding SV event (TE and non-TE content, 1,312 events in 1,031 genes), against all 26,778
protein-coding genes (TE-derived ones excluded), **length-matched** throughout: a gene with more coding sequence is a bigger target,
so each expectation is the value among random genes with the same CDS-length distribution (20 CDS-length
bins, 2,000 draws). The code is `sv_cds_genes.ipynb`'s, run here unchanged.

- **Expression (housekeeping axis).** 1001 Genomes transcriptome, rosettes, 874 samples: the fraction of
  samples expressing the gene (≥ 5 raw counts). A housekeeping gene is expressed in essentially every
  accession. One tissue, so this is breadth across accessions, not tissues.
- **Gene families.** Keyword classes on the GO Consortium gene name.
- **GO.** TAIR GO propagated to the plant GO slim. Hit genes are less annotated overall, so slim terms read
  as an almost uniform depletion; that is annotation depth, not function."""

md_g_counts = """### 10a · How many genes, and how long"""
md_g_expr = """### 10b · Housekeeping or not: expression breadth across accessions

**a** expression breadth of hit genes against the length-matched background. **b** share of genes broadly
expressed (≥ 90% of samples) and silent (< 10%), observed (bars) vs length-matched expectation (ticks)."""
md_g_fam = """### 10c · Which gene families

**a** share of hit genes per family class (bars) against the length-matched expectation (ticks). **b** the
enrichment ratio for each hit set (any coding SV, TE content, non-TE content, LTR content)."""
md_g_go = """### 10d · GO annotation depth, and the plant GO slim"""
md_g_te = """### 10e · The genes carrying TE sequence in their exons, and the ONSEN-hit genes"""

md_read = """## 11 · Reading it

Numbers from the 2026-10-09 rebuild (minor-allele burdens; TE content = ≥ 50% of the SV's sequence; flank location).

**Only TE-content coding SVs carry a cost.** At an average-temperature garden, TE content in CDS costs −2.54% per
carried event (95% CI −4.64 to −0.43, p = 0.018); non-TE content in CDS is null (−0.49%, p = 0.34). The TE vs non-TE
difference in CDS is not significant on its own (−2.05 percentage points, p = 0.084). The reported model's single
coding term, which pools the two, is −0.85% (p = 0.066).

**The temperature dependence is what separates them.** The cost of TE-content coding SVs grows by 0.46% per event per
°C of garden temperature (garden-temperature permutation p = 0.002, 1,000 replicates; LRT p = 7 × 10⁻⁴); for non-TE
coding SVs it is −0.02% per °C (permutation p = 0.75). The TE − non-TE difference in the interaction is p = 0.001. The
reported model's coding × temperature term (−0.12% per °C, permutation p = 0.046) is a blend of the two. TE content in
CDS is the smallest class (334 events, 316 insertions; 5.5 events per SD of the burden), so a few events weigh a lot;
these are TE sequences in host protein-coding exons (TE genes have no CDS rows in this annotation, and TE-derived
"protein-coding" genes are removed from the gene models; §8).

**Other terms.** TE content in UTRs has a weaker temperature dependence (−0.22% per °C, LRT p = 0.027, permutation
p = 0.078; different from non-TE UTR SVs, p = 0.024). Non-TE promoter SVs become slightly beneficial in warm gardens
(+0.05% per °C, permutation p = 0.011). TE-content intergenic SVs lean positive (+0.71% per event, p = 0.0035; non-TE
intergenic +0.16%, p = 0.44). TE content in promoters has no effect (−0.13%, p = 0.64), no temperature dependence
(permutation p = 0.68), and does not differ from non-TE promoter SVs (main p = 0.48, interaction p = 0.20): the
TE-into-promoter hypothesis gets no support.

**The cargo model fits better** than the location-only reported model: ΔAIC = −45.5 on the same rows, 12 more
parameters, log-likelihood +34.8.

**Gene content does not change this** (`sv_burden_gene_cargo.ipynb`): with every content class also split by whether
the SV carries a gene, TE content in CDS remains the robust term (−2.77% per event, p = 0.015; × temperature LRT
p = 0.003) and gene-carrying SVs have no main effect. This model, without the gene split, is kept as the model of record.

**What TE sequence is in coding exons (§8).** LTR retrotransposons: Copia 51% and Gypsy 19% of the 334 events, against
12% and 6% of TE-content events elsewhere. Helitrons (3% vs 25%) and MuDR (3% vs 16%), the commonest TE insertions
genome-wide, are strongly depleted. 316 of the 334 are insertions, mostly full-length (median 4.2 kb), and younger than
TE events elsewhere (median divergence 2.5% vs 5.3%).

**The coding effect is not specific to LTR retrotransposons (§9).** Split by superfamily, LTR and other TE sequence in
CDS have the same temperature dependence (−0.46% and −0.45% per °C; LRT p = 0.003 and 0.031; contrast p = 0.997) and
main effects that do not differ (−2.42% and −2.90%; contrast p = 0.84); splitting them makes the fit worse (ΔAIC +8.1).
**ONSEN does not drive it:** without its 28 events the LTR interaction is as strong (−0.54% per °C, LRT p = 7 × 10⁻⁴).

**Frequency (§9b).** Rare and common TE coding SVs have similar costs and temperature slopes (rare −3.40%, × temperature
LRT p = 0.036; common −2.29%, LRT p = 0.006; within-TE difference p = 0.90 for the interaction). Among common coding SVs,
TE content differs from non-TE content in temperature dependence (p = 0.012); among rare ones the same difference is
weaker (p = 0.071). Size is treated separately in `sv_burden_size_vs_te.ipynb`; in brief, the average cost of TE coding
SVs cannot be separated from their length, while their temperature dependence follows TE content.

**Where coding SVs land (§10).** Not in housekeeping genes. Of the 1,011 hit genes with 1001T expression, 14% are
expressed in at least 90% of rosette samples, against 43% for length-matched genes; 65% are silent in almost every
accession, against 33% expected. For TE-content hits it is 5% broad and 80% silent. F-box genes carry 3.0× the expected
coding SVs (3.9× for TE content) and receptor-like kinases 1.6× (2.4×). Unnamed genes are over-represented, and hit genes
carry fewer GO annotations. Coding SVs that reach ≥ 2 carriers sit mostly where disrupting coding sequence is tolerated
in a standard rosette — genes silent there, in families known for presence/absence variation — yet they cost fitness in
the gardens. Either these genes matter in the field, in other tissues or conditions, or the coding burden marks something
correlated with carrying many such SVs. One tissue in one condition: "silent" means silent in rosettes, not
non-functional.

**What would firm this up.**
- Splitting the coding burden by expression class (broadly expressed vs silent genes), to see whether the cost runs
  through the few SVs in broadly expressed genes or through the majority in silent ones.
- A reduced model with only the CDS term split by content, to see whether that alone carries the AIC gain."""

md_methods = """## As run

1. `_sv_burden_cargo_build.py` (env kmate): founder burdens by content × location per direction, Truvari
   events located by their flanks, ≥ 90% founder call rate, ≥ 2 carriers, origins `all` and `shared` →
   `results/sv_adaptive/founder_burden_cargo.csv`. Asserts the pass filter equals the catalog's `passes`
   for every event.
2. `_sv_burden_cargo_export.py`: renames the classes into the model's column convention
   (`{ins,del}_<origin>_<class>_all`) → `founder_burden_event_cargo.csv`. Asserts that, per founder, carried
   and called totals over the ten classes equal the reported table's totals over its six contexts.
3. `_submit_cargo_burden.sh` → `_sv_burden_pooled_models.R` with `POOL_SET=cargo10 INTER_SET=all
   BURDEN_FILE=founder_burden_event_cargo.csv` and the reported model's settings (`BURDEN_ORIGIN=all
   ONESTAGE_DIR=onestage_all EXTRA_FIXED="obio1c + obio1c:bio1c" EXTRA_RE="(0 + obio1c | garden)"
   RE_DROP=fid BURDEN_MODE=rate`). Tasks 0 M1p_reml, 1 M2p_reml, 2 M2p_ml, 3–12 M2p_ml_drop_<term>.
4. §9: the same submit script with `POOL_SET=cargo11` (coding TE split into LTR and other TE) and
   `POOL_SET=cargo11n` (same, ONSEN removed), `--array=0-13`; the sub-classes come from the same build.
5. §10: `_sv_cds_genes.py` (gene table, plant GO slim; TAIR GAF + go-basic / goslim_plant, GO release
   2026-07-26) and the 1001T summary `data/eqtl/expr_1001T_gene_summary.csv` (from
   `TG_data_20180606.Rdata`); the code is `_build_sv_cds_genes_nb.py`'s.
6. Inputs as of 2026-10-07: RepBase-only TE classification, flank location, TE-derived genes excluded from the
   gene models; fits in `final_models_cargo/` from that date.
7. This notebook: `_build_sv_burden_cargo_nb.py`.

Not run: the garden-temperature permutation null for the interactions (the reported model's
`perm/` set), the equalised-count refits, and the jackknife / trimming diagnostics."""

# ---- COUNT version text (BURDEN_MODE=count; numbers from the count fits of 2026-10-10, 18,397 events) ----
def _sub(s, pairs):
    for a, b in pairs:
        assert a in s, f"count text: {a[:60]!r} not found"
        s = s.replace(a, b)
    return s

md_title_count = """# Burden model 2: what an SV brings or removes, and where

**Question.** Burden model 1 (`sv_burden_model_count.ipynb`) classifies every SV event only by **where** it sits. It says
nothing about **what** the event adds or removes: a TE inserted into a promoter and a gene fragment inserted into a
promoter count the same. Burden model 2 crosses **content** with **location**, to ask whether the burden effects depend on
the sequence an SV carries.

| | burden model 1 (`all6`) | burden model 2 (`cargo12t`) |
|---|---|---|
| classification | location: CDS > UTR > intron > reference TE > promoter > intergenic | **content** (TE / non-TE) × the **same six locations** |
| "TE" means | location: the event sits inside an annotated reference TE | content: the event **adds or removes** sequence that is at least half TE |
| burden terms | 6 | 12 |
| insertions / deletions | pooled | pooled |

**Classes.** Content: what an insertion adds (its ALT) or a deletion removes (its REF); `TE` = at least half of that
sequence is TE (GraffiTE-protocol RepeatMasker, RepBase *A. thaliana*), `nTE` = everything else. Location: the event
catalogue's `context`, burden model 1's six locations at the SV's flanking bases, so both models place every event
identically and model 2's terms add up, founder by founder, to model 1's. A TE inserted into a promoter and a TE deleted
from a promoter are the same class.

**Burdens.** Per founder and class, the **number** of events whose **minor allele** it carries, z-scored across the 231
founders (`_sv_burden_class_build.py --loc6`, from the master inputs `sv_event_carriers.npz`, `sv_event_classes.csv`,
`sv_event_catalog.csv` → `founder_burden_event_cargo12t_minor.csv`). Events: the 18,397 called in ≥ 90% of founders
with ≥ 2 minor-allele carriers.

**The model.** Burden model 1's covariates and random effects with these 12 burdens, each with its own
garden-temperature interaction and random garden slope (`lme4qtl::relmatLmer`, 231 founders × 31 gardens).

**Significance.** Main effects: Freedman-Lane permutation (20,000). Interactions: 1,000 garden-temperature permutations of
this model (§4). The variant refits of §9 and §9b (`cargo11`, `cargo11n`, `cargo12f`, on the same six locations) have no
permutation null and carry Wald / likelihood-ratio p, which are anti-conservative. p < 0.05, uncorrected.

**Caveats.** Collinearity: every burden tracks how many rare alleles a founder carries overall (§2), so single
coefficients are imprecise and the contrasts of §5 are the readable quantities. Small classes: TE content in CDS, UTR
and intron holds only a few hundred events each (§1)."""

md_inter_count = _sub(md_inter, [
    ("""refits this model on the same minor-allele burden table, so founders keep their burdens and
kinship and only the garden ↔ temperature pairing is destroyed (`_submit_perm_minor.sh`).""",
     """refits this model on the same count burdens (minor alleles carried), so founders keep their burdens and
kinship and only the garden ↔ temperature pairing is destroyed (`_submit_perm_count.sh`, tasks 200–299, burden model 2)."""),
])

md_ltr_count = """## 9 · Which TEs carry the coding effect?

TE sequence in coding exons is mostly LTR retrotransposons, with ONSEN the commonest family. Two refits of burden model 2
split the coding TE burden, everything else unchanged (six locations, `LOC6=1`):

- **`cargo11`**: LTR (superfamily LTR*: Copia, Gypsy, unassigned LTR) and other TE as separate burdens;
- **`cargo11n`**: the same, with ONSEN (family ATCOPIA78) removed from the LTR burden (its events leave the model).

Superfamily and family come from the class table (`te_superfamily`, `te_family`). The contrast LTR − other uses the
fitted covariance, as in §5. These refits have no permutation null: their interactions carry LRT p-values, which are
anti-conservative (§4)."""

md_size_count = """## 9b · TE content, or size, or frequency?

TE sequence in coding exons is mostly whole elements, and rarer than other coding SVs; non-TE coding SVs are mostly
short. So the TE · CDS cost could be a cost of **large** coding SVs, or of **rare** ones, rather than of TE content.
Here the **frequency** split (`POOL_SET=cargo12f`, six locations: minor-allele count among called founders ≤ 5 rare / > 5
common, each coding class split in two, every other term unchanged; the decisive comparison is rare TE vs rare non-TE,
same frequency, different content).

**Every size test is in `sv_burden_size_vs_te_count.ipynb`** (content × size split, size instead of content, size as a
covariate, continuous TE fraction × length, sequencing panels, the size-conditioned label shuffle) and the size × location
model in `sv_burden_size_count.ipynb`; they are not repeated here."""

md_read_count = """## 11 · Reading it

Burden model 2: count burdens (minor alleles carried, z-scored), 18,397 passing events, TE content = ≥ 50% of the SV's
sequence, the six locations of burden model 1. Main effects: Freedman-Lane permutation p; §4 interactions:
garden-temperature permutation p (1,000 replicates); §9 / §9b refits: Wald and LRT p. p < 0.05, uncorrected.

**Only TE-content coding SVs carry a cost.** At an average-temperature garden, TE content in CDS costs −2.60% per carried
event (95% CI −4.70 to −0.50, permutation p = 0.016); non-TE content in CDS is null (−0.44%, p = 0.40). The TE vs non-TE
difference in CDS is not significant on its own (−2.16 percentage points, p = 0.067).

**The temperature dependence is what separates them.** The cost of TE-content coding SVs grows by 0.43% per event per °C
of garden temperature (permutation p = 0.003; null SD of z 1.03); for non-TE coding SVs it is −0.03% per °C (permutation
p = 0.54). The TE − non-TE difference in the interaction is −0.40% per °C (p = 0.0037). TE content in CDS is the smallest
class (334 events, 316 insertions; 5.6 events per SD of the burden), so a few events weigh a lot.

**Other terms.** TE content inside reference TEs is positive (+0.64% per event, p = 0.033), and TE content in intergenic
sequence leans positive (+0.64%, p = 0.051); neither differs from its non-TE counterpart (p ≥ 0.20). TE content in UTRs has
a weaker temperature dependence (−0.22% per °C, permutation p = 0.076; different from non-TE UTR SVs, p = 0.040). Non-TE
promoter SVs become slightly beneficial in warm gardens (+0.07% per °C, permutation p = 0.011). TE content in promoters has
no effect (−0.38%, p = 0.24), no temperature dependence (p = 0.86) and does not differ from non-TE promoter SVs (main
p = 0.23, interaction p = 0.089). It sits below TE content in intergenic sequence (−1.02 percentage points, p = 0.041), a
difference that comes from the positive intergenic term.

**Model 2 fits better than model 1**: ΔAIC = −47.3 on the same rows, 18 more parameters, log-likelihood +41.6.

**The coding effect is not specific to LTR retrotransposons (§9).** LTR and other TE sequence in CDS have the same
temperature dependence (−0.43% per °C each; LRT p = 0.0044 and 0.047; contrast p = 0.98) and main effects that do not
differ (−2.47%, p = 0.048, and −2.94%, p = 0.15; contrast p = 0.85); splitting them makes the fit worse (ΔAIC +9.5).
**ONSEN does not drive the temperature dependence:** without its events the LTR interaction is as strong (−0.50% per °C,
LRT p = 0.0014), though the LTR main effect weakens (−1.76%, p = 0.17).

**Frequency (§9b).** Rare and common TE coding SVs have similar costs and temperature slopes (rare −3.26%, p = 0.14,
× temperature −0.34% per °C, LRT p = 0.10; common −2.45%, p = 0.068, × temperature −0.45% per °C, LRT p = 0.0076;
within-TE difference p = 0.77 for the main effect, 0.69 for the interaction). Among common coding SVs, TE content differs
from non-TE content in temperature dependence (p = 0.020); among rare ones the difference is not significant (p = 0.14).
The frequency split fits slightly better than model 2 (ΔAIC −7.8, 6 more parameters). Size is treated separately in
`sv_burden_size_vs_te_count.ipynb`; gene content in `sv_burden_te_gene_count.ipynb` (burden model 3).

**What would firm this up.**
- Splitting the coding burden by expression class (broadly expressed vs silent genes), to see whether the cost runs
  through the few SVs in broadly expressed genes or through the majority in silent ones.
- A permutation null for the §9 / §9b refits, whose interactions rest on LRT p-values only."""

md_methods_count = """## As run

1. Burden tables: `_sv_burden_class_build.py --loc6` from the master inputs (`sv_event_carriers.npz`, `sv_event_classes.csv`,
   the catalogue's `context`; `_submit_loc6_variants.sh`, 2026-10-14) → `founder_burden_event_cargo12t_minor.csv` (model 2)
   and `founder_burden_event_{cargo11,cargo11n,cargo12f}_loc6_minor.csv`. The builder checks every variant adds up to model
   2's burdens per founder, and that on the retired five locations it reproduces the tables of the retired cargo pipeline
   column for column (`--validate`).
2. Fits: `_sv_burden_pooled_models.R` with BURDEN_MODE=count, `CRTAG=_minor INTER_SET=all FINAL_OUT=final_models_cargo`
   and the settings of burden model 1 (`BURDEN_ORIGIN=all ONESTAGE_DIR=onestage_all EXTRA_FIXED="obio1c + obio1c:bio1c"
   EXTRA_RE="(0 + obio1c | garden)" RE_DROP=fid`): `POOL_SET=cargo12t` (`_submit_cargo12t.sh`), and `cargo11`, `cargo11n`,
   `cargo12f` with `LOC6=1` (`_submit_loc6_variants.sh`, outputs tagged `_loc6`).
3. Permutation nulls: interactions, `_submit_perm_count.sh` tasks 200–299 (1,000 garden-temperature permutations of
   cargo12t → `final_models_cargo/perm/`); main effects, `_sv_burden_main_perm_count.py cargo12t 20000`. None for the
   §9 / §9b refits.
4. This notebook: `BURDEN_MODE=count python _build_sv_burden_cargo_nb.py` (`_count_mode.py`)."""

if __name__ == "__main__":
    import _count_mode as CM
    nm, cells = CM.apply("sv_burden_cargo.ipynb", [
        new_markdown_cell(md_title), new_markdown_cell(definitions("frame", "unit", "pa", "region", "content", "sizeframe", "filter", "burden")), new_code_cell(code_setup), new_code_cell(code_load),
        new_markdown_cell(md_counts), new_code_cell(code_counts),
        new_markdown_cell(md_cor), new_code_cell(code_cor),
        new_markdown_cell(md_main), new_code_cell(code_main),
        new_markdown_cell(md_inter), new_code_cell(code_inter),
        new_markdown_cell(md_contrast), new_code_cell(code_contrast),
        new_markdown_cell(md_fit), new_code_cell(code_fit),
        new_markdown_cell(md_vc), new_code_cell(code_vc),
        new_markdown_cell(md_comp), new_code_cell(code_comp),
        new_markdown_cell(md_ltr), new_code_cell(code_ltr),
        new_markdown_cell(md_size), new_markdown_cell(md_size_dist), new_code_cell(code_size_dist), new_code_cell(code_size),
        new_markdown_cell(md_sizete), new_code_cell(code_sizete),
        new_markdown_cell(md_genes), new_code_cell(CG.code_load),
        new_markdown_cell(md_g_counts), new_code_cell(CG.code_counts),
        new_markdown_cell(md_g_expr), new_code_cell(CG.code_expr),
        new_markdown_cell(md_g_fam), new_code_cell(CG.code_fam),
        new_markdown_cell(md_g_go), new_code_cell(CG.code_go),
        new_markdown_cell(md_g_te), new_code_cell(CG.code_te),
        new_markdown_cell(md_read), new_markdown_cell(md_methods),
    ], "sv_burden_cargo.ipynb",
       drop=(md_comp, code_comp, md_size_dist, code_size_dist, md_sizete, code_sizete, md_genes, CG.code_load, md_g_counts,
             CG.code_counts, md_g_expr, CG.code_expr, md_g_fam, CG.code_fam, md_g_go, CG.code_go, md_g_te, CG.code_te,
             ),
       dropped="\n\nLeft out because they do not involve the burden: §8 (TE sequence in coding exons), the size / frequency "
               "distributions and size-vs-TE plots of §9b, and §10 (which genes); see the rate notebook (built on the earlier "
               "18,418-event set) and `sv_cds_genes.ipynb`.",
       text={md_title: md_title_count, md_inter: md_inter_count, md_ltr: md_ltr_count, md_size: md_size_count,
             md_read: md_read_count, md_methods: md_methods_count})
    build(nm, cells)
