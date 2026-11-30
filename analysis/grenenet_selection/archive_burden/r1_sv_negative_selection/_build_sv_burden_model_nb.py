#!/usr/bin/env python
"""Build+execute `sv_burden_model.ipynb` -- THE founder-burden notebook.

ONE model, reported on its own. No specification comparisons: every alternative arm ever fitted is in
`results/sv_adaptive/model_specs.csv` / `model_registry.csv`, which is where they belong. Earlier notebooks
are in `archive/burden_superseded_2026-09-29/`.

  y ~ snp_CDS + sv_CDS + sv_UTR + sv_intron + sv_TE + sv_promoter + sv_intergenic + cactus
      + sv_ctx:bio1c   for each of the six contexts
      + obio1c + obio1c:bio1c
      + (1 | garden) + (1 | kin) + (0 + obio1c | garden)
      + (0 + sv_ctx | garden)   for each of the six contexts

SVs pooled over insertions and deletions (that split is defined against Col-0, not biology), no origin
filter, reference TE kept as its own context, founder origin climate and its garden-climate interaction
always in. The independent founder intercept `fid` is pruned (RE_DROP=fid): it estimated 4.9e-07, so
removing it costs one parameter and changes the
log-likelihood and every coefficient and standard error by nothing to five decimals.

Diagnostic sections reuse the tested code from `_build_sv_burden_influence_nb.py`, extracted by
`_extract_sections.py` into `_sv_burden_kept_sections.json` so this builder stays self-contained.
`basic` env.
"""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _main_fig_common import build, new_markdown_cell, new_code_cell, code_setup_burden as code_setup
from _nb_definitions import definitions

_H = os.path.dirname(os.path.abspath(__file__))
# BURDEN_MODE=count builds the same notebook on COUNT burdens (z( carried ) instead of z( carried / called );
# `_sv_burden_pooled_models.R` BURDEN_MODE=count, fits tagged _count) -> sv_burden_model_count.ipynb, the reported
# measure since 2026-10-09. Its interactions carry the count permutation null (`_submit_perm_count.sh`); its markdown is
# swapped for the count texts in COUNT_MD (numbers from the executed count notebook).
MODE = os.environ.get("BURDEN_MODE", "rate"); assert MODE in ("rate", "count")
_K = json.load(open(os.path.join(_H, "_sv_burden_kept_sections.json")))
_K["code_load"] = (_K["code_load"].replace("founder_table(G,MT)", "founder_table(G,MT,MODE)")
                   .replace("founder_V(G,D,K,n_g,MT)", "founder_V(G,D,K,n_g,MT,MODE)").replace("_check(G,D,b0,MT)", "_check(G,D,b0,MT,mode=MODE)"))
assert _K["code_load"].count("MODE") == 3, "the extracted load cell changed: update the count-mode substitutions"
_ns = {}
exec(open(os.path.join(_H, "_sv_burden_strata_sections.py")).read(), _ns)

md_title = """# The founder SV-burden model

**One model, reported on its own.** Alternative specifications — the `shared` origin filter, dropping the
reference-TE term, omitting the local-adaptation control, the split insertion/deletion parameterisation,
single-technology panels — were all fitted, and are indexed in `results/sv_adaptive/model_specs.csv` and
`model_registry.csv`. None is shown here: carrying retired arms through the figures made the result harder
to read, not easier.

## The model, exactly as run

```r
y ~ snp_CDS + sv_CDS + sv_UTR + sv_intron + sv_TE + sv_promoter + sv_intergenic + cactus
    + sv_ctx:bio1c   for each of the six contexts
    + obio1c + obio1c:bio1c
    + (1 | garden) + (1 | kin) + (0 + obio1c | garden)
    + (0 + sv_ctx | garden)   for each of the six contexts
```

Fitted with `lme4qtl::relmatLmer`, kinship passed as `relmat`, on **all 231 founders × 31 gardens =
7,161 rows** — 153 short-read plus 78 cactus-assembly founders, with assembly route entering as the
covariate `cactus` rather than as a subset.

**Burdens.** Truvari-collapsed SV **events**, insertions and deletions pooled, one genomic context each,
located by the event's two flanking bases, by first match (CDS > UTR > intron > reference TE > promoter ≤ 1 kb >
intergenic; gene models without the TE-derived "protein-coding" genes; Definitions). No origin filter — every
variant passing call rate ≥ 90 % and ≥ 2 non-Col-0 carriers enters. A founder "carries" an event when it has the
event's **minor allele** (the allele at frequency ≤ 0.5 among called founders, whichever of presence or absence that
is), so the burden does not depend on which allele Col-0 carries; the SNP coding burden counts minor alleles too:

```
sv_<ctx>  =  z( (minor alleles carried, ins + del) / (events called, ins + del) )
```

| symbol | meaning |
|---|---|
| `bio1c` | the **garden's** mean annual temperature, centred on the mean of the 31 gardens |
| `obio1c` | the **founder's origin** bio1, centred over the 231 founders |
| `obio1c:bio1c` | **local adaptation**: origin climate × garden climate, containing no SV information |
| `snp_CDS` | matching SNP coding burden · `cactus` = assembly route (0/1) |
| `kin` | founder random effect with covariance σ²K, K = SNP kinship |
| `(0 + sv_ctx \\| garden)` | independent random garden slope per modelled burden |
| `(0 + obio1c \\| garden)` | local adaptation gets its own strength in each garden |

Insertions and deletions are **pooled** because which label a variant receives depends on the Col-0
reference and is not a biological distinction — the same reason the site-frequency spectra in Figure 1 are
folded.

The independent founder intercept `fid` is **pruned**. In the unpruned fit its variance was 4.9 × 10⁻⁷ —
it carried nothing, all founder-level variation being absorbed by kinship — so removing it costs one
parameter for no change in fit. (That comparison was made on the earlier four-burden parameterisation; it
has not been repeated here, because an unpruned all6 counterpart was never fitted.)

The minor-allele fit is **not** singular: every burden's random garden slope is estimated away from zero. The
interactions still rest on only 31 gardens, so §4 judges them on a permutation null rather than on the model's own
p-values.

## Reading the coefficients

`bio1c` is centred, so each burden splits into two numbers that are read together:

- **`sv_ctx`** — the burden's effect **at a garden of average temperature** (13.5 °C): *are SVs in this
  context deleterious?*
- **`sv_ctx:bio1c`** — how that effect **changes per °C** of garden temperature.

Both come out of this one fit; no separate main-effects model is needed or used.

⚠ `obio1c:bio1c` is itself an interaction, so it is near-orthogonal to the burden main effects: it tests
the `sv_ctx:bio1c` terms hard and the `sv_ctx` terms only mildly. §15 returns to this."""

code_load = r"""
PA=f"{G}/final_models_pooled_all"
MT="_minor"                                                # burdens count each variant's MINOR allele (CRTAG=_minor)
MODE="rate"                                                # rate: carried / called (the reported model); count: raw carried count
MS="_count" if MODE=="count" else ""                       # the fits' file tag for count burdens
SUF0="_x_obio1cobio1cbio1c_re0obio1cgarden_all6_refid"+MS+"_intall"  # THE model: all six contexts, each
SUF=SUF0+MT                                                # with its own temperature interaction
SCS0="_x_obio1cobio1cbio1c_all6"+MS                        # RE_DROP and INTER_SET do not change the
SCS=SCS0+MT                                                # burdens, so the scale file carries neither
SVT=["sv_CDS","sv_UTR","sv_intron","sv_TE","sv_promoter","sv_intergenic"]   # every context now carries
                                                           # its own temperature interaction
BURD=["snp_CDS","sv_CDS","sv_UTR","sv_intron","sv_TE","sv_promoter","sv_intergenic"]
PAL2={"snp_CDS":"0.25","sv_CDS":"#4A3B6B","sv_UTR":"#5A4A7E","sv_intron":"#6B5A8E",
      "sv_TE":"#B04A00","sv_promoter":"#9084AE","sv_intergenic":"#C6BCD8",
      "cactus":"0.6","obio1c":"#8C6D1F"}
PC2=lambda t: PAL2[("obio1c" if "obio1c" in t else t.split(":")[0])]
LAB2=lambda t: {"snp_CDS":"SNPs, coding","sv_CDS":"SVs, coding","sv_UTR":"SVs, UTR",
                "sv_intron":"SVs, intron","sv_TE":"SVs, reference TE","sv_promoter":"SVs, promoter",
                "sv_intergenic":"SVs, intergenic","cactus":"assembly route",
                "obio1c":"founder origin climate"}[("obio1c" if "obio1c" in t else t.split(":")[0])]
CO=pd.read_csv(f"{PA}/coef_M2p_reml{SUF}.csv").set_index("term")
VC=pd.read_csv(f"{PA}/varcomp_M2p_reml{SUF}.csv")
GD=pd.read_csv(f"{PA}/garden_M2p_reml{SUF}.csv")
VV=pd.read_csv(f"{PA}/vcov_M2p_reml{SUF}.csv",index_col=0)
LLR=pd.read_csv(f"{PA}/loglik_M2p_reml{SUF}.csv").iloc[0]
# LRTs from the NAMED loglik files -- this directory also holds SUBSET=, RE_DROP= and other EXTRA_FIXED
# runs, and a glob would silently mix likelihoods from models fitted on different data
ll=lambda n: pd.read_csv(f"{PA}/loglik_{n}{SUF}.csv").logLik[0]
LRT={t: stats.chi2.sf(2*(ll("M2p_ml")-ll(f"M2p_ml_drop_{t}")),1) for t in SVT}
OBX=next(t for t in CO.index if set(t.split(":"))=={"obio1c","bio1c"})   # lme4 spells it bio1c:obio1c

# PERMUTATION NULL for the interactions. Each replicate shuffles which temperature belongs to which
# garden and refits the whole model: founders keep their burdens and their kinship, gardens keep their own
# mean fitness, and only the garden-identity/temperature pairing is destroyed. obio1c:bio1c is nulled by
# the same shuffle, so no term may track real garden temperature.
# Why the interactions need it and the main effects do not: these terms carry only 31 gardens of
# information and their garden random slopes sit at the variance boundary, so the asymptotic SE is too
# small -- the null SD of z runs 0.99-1.26 instead of 1. For the MAIN effects a Freedman-Lane permutation
# and a residual bootstrap (20k each, perm_main_effects.csv / boot_main_effects.csv) agree with the Wald
# values to three decimals, so those are reported as fitted.
import glob as _glob
_PF=_glob.glob(f"{PA}/perm/perm_M2p_reml{SUF}_*.csv")
if _PF:
    PERM=pd.concat([pd.read_csv(f) for f in _PF],ignore_index=True)
    NPERM=int(PERM.seed.nunique())
    def _pp(term):
        nz=PERM[PERM.term==term].z.to_numpy()
        return (np.sum(np.abs(nz)>=abs(CO.loc[term,"z"]))+1)/(len(nz)+1)
    PP={t: _pp(f"{t}:bio1c") for t in SVT}                   # permutation p per interaction
    PSD={t: PERM[PERM.term==f"{t}:bio1c"].z.std(ddof=1) for t in SVT}
    PP_LA=_pp(OBX); PSD_LA=PERM[PERM.term==OBX].z.std(ddof=1)
    PLAB,PLABU,PLABT="perm p","PERMUTATION p","PERM p"
    print(f"permutation null loaded: {NPERM} replicates")
else:                                                      # no permutation null for this burden mode
    NPERM=0; PP=dict(LRT); PSD={t:np.nan for t in SVT}; PP_LA=CO.loc[OBX,"p"]; PSD_LA=np.nan
    PLAB,PLABU,PLABT="LRT p","LRT p","LRT p"
    print("no permutation null for these fits: interaction p-values are likelihood-ratio tests (local adaptation: Wald)")

SCL=pd.read_csv(f"{PA}/pooled_rate_scale{SCS}.csv").set_index("context")
VPS={f"sv_{c}": SCL.loc[c,"sd_rate"]*SCL.loc[c,"med_called"] for c in SCL.index}
_SB=pd.read_csv(f"{G}/founder_burden_event_minor.csv")   # the fitted SNP term: z(minor coding SNPs carried) in count mode (2026-10-16), z(rate) in rate mode
VPS["snp_CDS"]=(_SB.snp_all_CDS_all.std(ddof=1) if MODE=="count" else (_SB.snp_all_CDS_all/_SB.called_snp_all_CDS_all).std(ddof=1)*_SB.called_snp_all_CDS_all.median())   # minor alleles per SD
PV=lambda t: 100/VPS[t.split(":")[0]]                      # per SD -> % per carried variant (display only)
import os,glob,re
def _mdraws():
    # the equalised-count refits: every context thinned to exactly 1,243 events (the size of UTR, the smallest), drawn
    # without replacement through `_sv_burden_cargo_thin.py all6` (2026-10-16; was ~1,200 by keep-probability, `_sub1200`).
    # Each replicate carries its OWN per-variant scale, because thinning changes sd_rate and med_called.
    out={}
    for f in sorted(glob.glob(f"{PA}/coef_M2p_reml{SUF0}_thin1243s*{MT}.csv")):
        s=re.search(r"_thin1243s(\d+)"+MT+r"\.csv",f).group(1)
        sf=f"{PA}/pooled_rate_scale{SCS0}_thin1243s{s}{MT}.csv"
        if not os.path.exists(sf): continue
        sc=pd.read_csv(sf).set_index("context")
        vp={f"sv_{c}":sc.loc[c,"sd_rate"]*sc.loc[c,"med_called"] for c in sc.index}
        vp["snp_CDS"]=VPS["snp_CDS"]                       # SNPs are untouched by the SV thinning
        out[int(s)]=(pd.read_csv(f).set_index("term"),vp)
    return out
MDR=_mdraws()
def forest2(terms,suffix,pfun,plab,xa,xb,fname,figsize=(12.8,3.8)):
    # two panels of the same fit: per carried variant, and per SD of the burden (the fitted beta).
    # Both carry the equalised-count replicates behind the fitted estimate.
    fig,axs=plt.subplots(1,2,figsize=figsize,gridspec_kw=dict(wspace=0.50))
    yy=np.arange(len(terms))[::-1]*1.0
    for ax,mode,xl in ((axs[0],"pv",xa),(axs[1],"sd",xb)):
        style(ax); ax.axvline(0,color="0.5",lw=1.0,ls=(0,(4,2)),zorder=0)
        for k,t in enumerate(terms):
            n=t+suffix; col=PC2(t); kf=PV(t) if mode=="pv" else 1.0
            v=np.array([co.loc[n,"estimate"]*((100/vp[t]) if mode=="pv" else 1.0)
                        for co,vp in MDR.values() if n in co.index])
            if len(v):
                ax.plot([np.percentile(v,2.5),np.percentile(v,97.5)],[yy[k]-0.26]*2,color=col,lw=3.2,
                        alpha=0.28,solid_capstyle="butt",zorder=1)
                ax.scatter(v,np.full(len(v),yy[k]-0.26),s=5.5,color=col,alpha=0.6,linewidth=0,zorder=2)
            e,se=CO.loc[n,"estimate"]*kf,CO.loc[n,"se"]*kf; p=pfun(t)
            ax.errorbar(e,yy[k],xerr=1.96*se,fmt="o",ms=6.4,lw=1.5,capsize=2.5,color=col,
                        markerfacecolor=col if p<0.05 else "white",zorder=4)
        ax.set_yticks(yy); ax.set_yticklabels([LAB2(t) for t in terms],fontsize=8.5)
        ax.set_ylim(yy.min()-1.15,yy.max()+0.5); ax.set_xlabel(xl,fontsize=8.5)
    for k,t in enumerate(terms):
        axs[1].annotate(f"{plab} = {pfun(t):.3g}",xy=(1.03,yy[k]),xycoords=("axes fraction","data"),
                        ha="left",va="center",fontsize=7,color="0.35")
    axs[0].annotate("a   per carried variant",xy=(0,1.06),xycoords="axes fraction",fontsize=8.8,
                    fontweight="bold",color="0.3")
    axs[1].annotate("b   per SD of the burden  (the fitted coefficient)",xy=(0,1.06),
                    xycoords="axes fraction",fontsize=8.8,fontweight="bold",color="0.3")
    axs[0].annotate(f"large marker: the fitted model, 95% CI     small dots: {len(MDR)} refits with "
                    "every context thinned to 1,243 events",xy=(0,yy.min()-0.95),
                    xycoords=("axes fraction","data"),fontsize=6.8,color="0.45",va="center")
    save(fig,fname,nb=True); plt.show()

FB=pd.read_csv(f"{G}/founder_burden_event.csv"); sd_ob=FB.bio1.std(ddof=1)
gbn=pd.read_csv(f"{G}/onestage_all/long.csv").drop_duplicates("garden").bio1
cac=(FB.is_cactus.astype(str)=="True")
print(f"founders {len(FB)} = {int((~cac).sum())} short-read + {int(cac.sum())} cactus   "
      f"gardens {len(gbn)}   rows {len(FB)*len(gbn):,}")
print(f"origin bio1 {FB.bio1.min():.1f} to {FB.bio1.max():.1f} degC (SD {sd_ob:.2f});  "
      f"garden bio1 {gbn.min():.1f} to {gbn.max():.1f} degC (mean {gbn.mean():.2f} = where bio1c is zero)")
print(f"\nlogLik {LLR.logLik:.4f}   df {int(LLR.df)}   singular {LLR.singular}")
print("\nvariance components:"); print(VC.to_string(index=False))
print(f"  singular: {LLR.singular}   (burden garden-slopes at the boundary are expected with six)")
print("\nvariants per SD of each burden (the per-carried-variant divisor):")
for c in SCL.index: print(f"  sv_{c:<11} {VPS['sv_'+c]:8.1f} variants")
"""

md_counts = """## 1 · What enters the model

Every truvari-collapsed SV event passing call rate ≥ 90 % and ≥ 2 carriers, split by class so the quantity
the pooling merges is visible: the burden for a context is the green plus the orange segment.

All six contexts carry their own burden term and their own garden-temperature interaction, so every
passing event is in exactly one burden."""

code_counts = r"""
CAT=pd.read_csv(f"{G}/sv_event_catalog.csv"); AP=CAT[CAT.passes]
CTX6=["CDS","UTR","intron","TE","promoter","intergenic"]; MODC=set(CTX6)
CI,CD="#2F4A1F","#B04A00"
fig,a=plt.subplots(figsize=(7.6,3.4)); style(a)
for i,c in enumerate(CTX6):
    ni=int(((AP.context==c)&(AP.kind=="ins")).sum()); nd=int(((AP.context==c)&(AP.kind=="del")).sum())
    a.barh(i,ni,height=0.55,color=CI,lw=0); a.barh(i,nd,height=0.55,left=ni,color=CD,lw=0)
    a.annotate(f"{ni+nd:,}",xy=(ni+nd,i),xytext=(5,0),textcoords="offset points",va="center",fontsize=7.5)
    if i<len(CTX6)-1: a.axhline(i+0.5,color="0.93",lw=0.8)
a.set_yticks(range(len(CTX6)))
a.set_yticklabels([c+("" if c in MODC else "  (not a model term)") for c in CTX6],fontsize=8.5)
a.invert_yaxis(); a.set_xlabel("SV events",fontsize=8.5); a.set_xlim(0,8200)
a.legend([plt.Rectangle((0,0),1,1,color=CI),plt.Rectangle((0,0),1,1,color=CD)],
         ["insertions","deletions"],fontsize=8,loc="lower right",handlelength=1.2)
save(fig,"model_inputs",nb=True); plt.show()
T=pd.DataFrame({"insertions":[int(((AP.context==c)&(AP.kind=="ins")).sum()) for c in CTX6],
                "deletions":[int(((AP.context==c)&(AP.kind=="del")).sum()) for c in CTX6]},index=CTX6)
T["pooled total"]=T.insertions+T.deletions; T["in the model"]=[c in MODC for c in CTX6]
print("SV events entering the pooled burdens, by context:"); print(T.to_string())
print(f"\nTOTAL {int(T['pooled total'].sum()):,} events")
"""

md_model = """## 2 · The burden effects

The effect of each burden **at a garden of average temperature**, in % fitness per carried variant
(± 95 % CI). `bio1c` is centred, so this is what the `sv_ctx` coefficients mean; how each effect changes
with temperature is §3.

Filled markers are p < 0.05."""

code_model = r'''forest2(BURD,"",lambda t: CO.loc[t,"p"],"p",
        "% fitness per carried variant  (95% CI)",
        "coefficient per SD of the burden  (95% CI)",
        "model_burden_effects")
print("BURDEN EFFECTS at an average-temperature garden\n")
rows=[]
for t in BURD:
    v=np.array([co.loc[t,"estimate"]*100/vp[t] for co,vp in MDR.values() if t in co.index])
    rows.append({"term":LAB2(t),"%/variant":f"{CO.loc[t,'estimate']*PV(t):+.4f}",
        "95% CI":f"[{(CO.loc[t,'estimate']-1.96*CO.loc[t,'se'])*PV(t):+.3f}, "
                 f"{(CO.loc[t,'estimate']+1.96*CO.loc[t,'se'])*PV(t):+.3f}]",
        "per SD":f"{CO.loc[t,'estimate']:+.4f} ± {CO.loc[t,'se']:.4f}",
        "Wald p":f"{CO.loc[t,'p']:.4g}",
        "thinned %/variant":f"{v.mean():+.4f}" if len(v) else "--",
        "same sign":f"{100*np.mean(np.sign(v)==np.sign(CO.loc[t,'estimate'])):.0f}%" if len(v) else "--"})
print(pd.DataFrame(rows).to_string(index=False))
print(f"\nnuisance terms: intercept {CO.loc['(Intercept)','estimate']:+.4f}, "
      f"cactus {CO.loc['cactus','estimate']:+.4f} (p = {CO.loc['cactus','p']:.3g})")
print(f"\nthe dots are {len(MDR)} refits with every context thinned to 1,243 events, so no context is")
print("measured on more events than another. Each replicate uses its OWN per-variant scale in panel (a),")
print("since thinning changes how many events one SD of the rate corresponds to. The dots are not a")
print("confidence interval: they share the same 231 founders and resample only which SVs were scored.")
# main effects without asymptotics (count fits; `_sv_burden_main_perm_count.py`, 2026-10-14): Freedman-Lane permutation
# and residual bootstrap on the founder-mean GLS reduction, both conditioning on the fitted variance components
_pf,_bf=f"{PA}/perm_main_effects_all6{MS}{MT}.csv",f"{PA}/boot_main_effects_all6{MS}{MT}.csv"
if MODE=="count" and os.path.exists(_pf) and os.path.exists(_bf):
    PMF=pd.read_csv(_pf).set_index("term"); BMF=pd.read_csv(_bf).set_index("term")
    print(f"\nMAIN EFFECTS WITHOUT ASYMPTOTICS ({int(PMF.n_perm.iloc[0]):,} permutations, {int(BMF.n_boot.iloc[0]):,} bootstrap draws)\n")
    print(pd.DataFrame([{"term":LAB2(t),"Wald p (LMM)":f"{CO.loc[t,'p']:.4g}",
        "PERMUTATION p":f"{PMF.loc[t,'PERMUTATION p']:.4g}",
        "Wald 95% CI, %/variant":f"[{BMF.loc[t,'wald_lo']*PV(t):+.3f}, {BMF.loc[t,'wald_hi']*PV(t):+.3f}]",
        "BOOTSTRAP 95% CI, %/variant":f"[{BMF.loc[t,'boot_lo']*PV(t):+.3f}, {BMF.loc[t,'boot_hi']*PV(t):+.3f}]",
        "boot SE / Wald SE":f"{BMF.loc[t,'boot SE / Wald SE']:.3f}"} for t in BURD]).to_string(index=False))
    print("\n  Both resample on the founder-mean GLS (exact for the main effects, §10) with the fitted variance components")
    print("  held fixed: they check the small-sample distribution of the estimate, not the kinship model itself.")
'''

md_cascade = """## 3 · How the context label is actually assigned

The six contexts are not six annotations — they are one annotation plus five residuals, produced by a
**first-match cascade**: `CDS > UTR > intron > TE > promoter ≤ 1 kb > intergenic`. A variant that hits
several layers gets the highest-ranked one, and the rest of its membership is discarded.

Everything below is the **18,418 events that enter the model** (call rate ≥ 90 %, ≥ 2 carriers), not the
whole panel. **13.6 % of them hit more than one layer**, so for one in seven the label is the rule's
choice rather than the annotation's. The left column is what each event *actually overlaps*; the right
column is what it gets *called*. Ribbon width is events.

Two things to look for:

**`promoter` and `intergenic` are 100 % single-layer by construction.** Anything also in a gene or a TE
was claimed upstream, so "promoter" means *promoter and nothing else* — a residual, not a category.

**`CDS` is among the least clean classes, not the non-coding ones** — see the table printed below for the
exact shares on this event set. That is not a TAIR error: the promoter window is synthetic (1 kb upstream,
strand-aware) and **43 % of TAIR10 gene bodies overlap some other gene's 1 kb window** (TE-derived genes excluded), so a point variant
in a real CDS is routinely "also promoter". Event span adds to it, and the printed size breakdown
separates the two — a pure span effect would vanish for 1 bp insertions, a pure window effect would be
flat across sizes. Neither is."""

code_cascade = r'''
# THE MODEL INPUT, not the whole panel: the catalogue carries the layer columns aligned with
# `passes` by construction, so this is exactly the 18,418 events the burdens are built from.
LM=pd.read_csv(f"{G}/sv_event_catalog.csv")
LM=LM[LM.passes.astype(bool)].rename(columns={"context":"assigned"}).reset_index(drop=True)
LM["refspan"]=np.where(LM.kind.eq("del"),LM.size_bp+1,1)
LAY=["CDS","UTR","intron","TE","promoter"]
CTX6=["CDS","UTR","intron","TE","promoter","intergenic"]
CCX={"CDS":"#2F4A1F","UTR":"#4E6B3A","intron":"#7E9B6B","TE":"#C46A10",
     "promoter":"#5B7A99","intergenic":"#B9B9B9"}
def combo(r):
    k=[l for l in LAY if r[f"L_{l}"]]
    return " + ".join(k) if k else "(no layer)"
LM["combo"]=LM.apply(combo,axis=1)
CT=pd.crosstab(LM.combo,LM.assigned).reindex(columns=CTX6).fillna(0).astype(int)
CT=CT.loc[CT.sum(axis=1).sort_values(ascending=False).index]
TOP=CT.head(10)                                    # the rest are long-tail combinations
oth=CT.iloc[10:].sum()
if oth.sum()>0: TOP=pd.concat([TOP,pd.DataFrame([oth],index=["other combinations"])])
N=TOP.values.sum()
fig,a=plt.subplots(figsize=(11.6,6.4)); a.set_axis_off()
GAP=0.012*N; XL,XR,W=0.0,1.0,0.055
ly=list(TOP.index); ry=[c for c in CTX6 if TOP[c].sum()>0]
lh={k:TOP.loc[k].sum() for k in ly}; rh={c:TOP[c].sum() for c in ry}
def stack(h,keys):
    tot=sum(h[k] for k in keys)+GAP*(len(keys)-1); y=tot; out={}
    for k in keys: out[k]=(y-h[k],y); y-=h[k]+GAP
    return out,tot
LP,tl=stack(lh,ly); RP,tr=stack(rh,ry)
off=(tl-tr)/2
RP={k:(v[0]+off,v[1]+off) for k,v in RP.items()}
for k in ly:
    a.add_patch(mpl.patches.Rectangle((XL,LP[k][0]),W,lh[k],color="0.55",lw=0))
    a.annotate(f"{k}  ({lh[k]:,})",xy=(XL-0.012,(LP[k][0]+LP[k][1])/2),ha="right",va="center",fontsize=7.5)
for c in ry:
    a.add_patch(mpl.patches.Rectangle((XR-W,RP[c][0]),W,rh[c],color=CCX[c],lw=0))
    a.annotate(f"{c}  ({rh[c]:,})",xy=(XR+0.012,(RP[c][0]+RP[c][1])/2),ha="left",va="center",
               fontsize=8.5,color=CCX[c],fontweight="bold")
lcur={k:LP[k][1] for k in ly}; rcur={c:RP[c][1] for c in ry}
for k in ly:
    for c in ry:
        v=TOP.loc[k,c]
        if v<=0: continue
        y0a,y0b=lcur[k]-v,lcur[k]; y1a,y1b=rcur[c]-v,rcur[c]
        lcur[k]-=v; rcur[c]-=v
        t=np.linspace(0,1,80); sm=t*t*(3-2*t)
        xs=XL+W+(XR-W-XL-W)*t
        a.fill_between(xs,y0b+(y1b-y0b)*sm,y0a+(y1a-y0a)*sm,color=CCX[c],alpha=0.42,lw=0)
a.set_xlim(-0.30,1.26); a.set_ylim(-GAP,max(tl,tr)+GAP)
a.annotate("what the event OVERLAPS",xy=(XL+W/2,max(tl,tr)+GAP*2.2),ha="center",fontsize=9,
           color="0.3",fontweight="bold")
a.annotate("what it is CALLED",xy=(XR-W/2,max(tl,tr)+GAP*2.2),ha="center",fontsize=9,
           color="0.3",fontweight="bold")
save(fig,"context_assignment_cascade",nb=True); plt.show()
print(f"ASSIGNMENT CASCADE -- the {len(LM):,} events ENTERING THE MODEL "
      f"(call rate >= 90%, >= 2 carriers)\n")
print(f"  events hitting >1 annotation layer: {100*(LM[[f'L_{l}' for l in LAY]].sum(axis=1)>1).mean():.1f}%\n")
print(CT.to_string())
print("\n\nPER ASSIGNED CLASS: what else it overlaps\n")
LM["nlayer"]=LM[[f"L_{l}" for l in LAY]].sum(axis=1)
rows=[]
for c in CTX6:
    g=LM[LM.assigned==c]
    r={"assigned":c,"n":f"{len(g):,}","one layer only":f"{100*(g.nlayer<=1).mean():.0f}%"}
    for l in LAY: r[f"also {l}"]="--" if l==c else f"{100*g[f'L_{l}'].mean():.0f}%"
    rows.append(r)
print(pd.DataFrame(rows).to_string(index=False))
print("\n\nIS THE CDS/promoter OVERLAP EVENT SPAN, OR THE WINDOW ITSELF?")
print("  (reference span reconstructed from kind + size_bp: 1 bp for insertions, size+1 for deletions)\n")
C=LM[LM.assigned=="CDS"]
for lo_,hi_,lab in ((1,1,"1 bp (pure insertion)"),(2,10,"2-10 bp"),(11,100,"11-100 bp"),
                    (101,1000,"101-1000 bp"),(1001,10**9,"> 1 kb")):
    g=C[(C.refspan>=lo_)&(C.refspan<=hi_)]
    if len(g): print(f"  ref span {lab:22s} n {len(g):6,}   also promoter {100*g.L_promoter.mean():5.0f}%")
print("\n  A pure span effect would give ~0% in the 1 bp row; a pure window effect would be flat.")
print("  Both are operating: the window puts a floor under it, span drives the rise.")
'''
md_inter = """## 4 · The garden-temperature interactions

How each burden's effect **changes per °C** of garden temperature, in % per carried variant per °C
(± 95 % CI).

**Significance here is a permutation p-value, not the model's own.** Each of 1,000 replicates shuffles
which temperature belongs to which garden and refits the whole model, so founders keep their burdens and
kinship, gardens keep their own mean fitness, and only the garden-identity ↔ temperature pairing is
destroyed. This is necessary because these terms carry just **31 gardens** of information and their garden
random slopes are poorly estimated: under the null the SD of the z statistic runs **1.03–1.26** instead of 1, so
the Wald and LRT p-values are anti-conservative. Both are printed alongside so the size of the correction is
visible. The null is this model's own: 1,000 replicates on the same minor-allele burden tables
(`_submit_perm_minor.sh`).

The **main effects are not treated this way** — there a Freedman-Lane permutation and a residual bootstrap
(20,000 replicates each) reproduce the Wald p-values to three decimals, so §2 reports them as fitted.

Filled markers are permutation p < 0.05; p-values are uncorrected."""

code_inter = r'''forest2(SVT,":bio1c",lambda t: PP[t],PLAB,
        "change in % fitness per carried variant, per degree C  (95% CI)",
        "change in coefficient per degree C  (95% CI)",
        "model_interactions")
print("BURDEN x GARDEN TEMPERATURE\n")
rows=[]
for t in SVT:
    n=f"{t}:bio1c"
    v=np.array([co.loc[n,"estimate"]*100/vp[t] for co,vp in MDR.values() if n in co.index])
    rows.append({"term":LAB2(t),"%/variant/degC":f"{CO.loc[n,'estimate']*PV(t):+.5f}",
        "95% CI":f"[{(CO.loc[n,'estimate']-1.96*CO.loc[n,'se'])*PV(t):+.4f}, "
                 f"{(CO.loc[n,'estimate']+1.96*CO.loc[n,'se'])*PV(t):+.4f}]",
        "per SD":f"{CO.loc[n,'estimate']:+.5f}",
        "Wald p":f"{CO.loc[n,'p']:.3g}","LRT p":f"{LRT[t]:.3g}",
        PLABT:f"{PP[t]:.3g}","null SD of z":f"{PSD[t]:.2f}",
        "thinned same sign":f"{100*np.mean(np.sign(v)==np.sign(CO.loc[n,'estimate'])):.0f}%" if len(v) else "--"})
print(pd.DataFrame(rows).to_string(index=False))
print(f"\n  {sum(PP[t]<0.05 for t in SVT)} of {len(SVT)} interactions reach permutation p < 0.05 "
      f"({NPERM} replicates).")
print("  The SNP coding burden has no interaction term in this model, so it appears in the main-effect")
print("  figure only; the formula crosses only the SV burdens with garden temperature.")
'''

md_scale = (_K["md_scale"].replace("## 4 ·", "## 5 ·")
            .replace("All values are from the FULL fit.", "All values are from the fitted model."))

code_scale = r"""
TT=[(OBX,sd_ob)]+[(f"{t}:bio1c",1.0) for t in SVT]
fig,a=plt.subplots(figsize=(6.8,2.7)); style(a); a.axvline(0,color="0.35",lw=1,ls="--")
for i,(n,k) in enumerate(TT):
    e,se=CO.loc[n,"estimate"]*k, CO.loc[n,"se"]*k
    a.errorbar(e,i,xerr=1.96*se,fmt="o",color=PC2(n),ms=6.5,mew=1.2,capsize=2,zorder=3)
    # annotate the same statistic section 3 reports -- the likelihood-ratio p -- so the same term cannot
    # appear to differ between sections. The local-adaptation term has no LRT refit, so it carries its Wald p.
    lab=(f"{PLAB} = {PP[n.split(':')[0]]:.2g}" if n.split(":")[0] in PP
         else f"Wald p = {CO.loc[n,'p']:.2g}")
    a.annotate(f"{e:+.4f}   {lab}",xy=(1.03,i),xycoords=("axes fraction","data"),
               va="center",fontsize=7.2,color="0.25",annotation_clip=False)
    if i<len(TT)-1: a.axhline(i+0.5,color="0.93",lw=0.8)
a.set_yticks(range(len(TT))); a.set_yticklabels([LAB2(n)+" × garden temp." for n,_ in TT],fontsize=8)
a.invert_yaxis()
a.set_xlabel("change in log-fitness per SD of the predictor,\nper °C of garden temperature  (± 95% CI)",fontsize=7.5)
save(fig,"model_local_adaptation_scale",nb=True); plt.show()
ob=CO.loc[OBX,"estimate"]*sd_ob
print("all x temperature terms on one scale (per SD of predictor, per degC of garden):")
for n,k in TT:
    e=CO.loc[n,"estimate"]*k
    print(f"  {LAB2(n)+' x garden temp.':<42} {e:+.5f}   ({abs(e/ob):.2f}x the local-adaptation term)")
"""

md_garden = """## 6 · The fitted effect in each garden

Each garden's own total effect of the coding-SV burden, **from the fitted model** — the fixed part, plus
the temperature term, plus that garden's random slope — in % per carried variant. Every covariate is in:
kinship, the SNP coding burden, assembly route, origin climate and the other burdens. These are not
separate per-garden regressions. **Left:** gardens sorted by effect, coloured by
garden temperature; bars are ± 1.96 conditional SD of the slope, and the line and band are the effect at
the average garden ± 95 % CI. **Right:** the same against garden temperature, with the model's fitted line.

⚠ The points are **conditional modes from the same model that fitted the line**, so noisy gardens are
shrunk towards it. Their agreement with the line is partly by construction; the test is the fixed-effect
slope and its LRT, not the scatter."""

code_garden = r"""
T="sv_CDS"; sc=PV(T)
g=GD[GD.term==T]; b=sc*g.total.to_numpy(); e=1.96*sc*g.cond_sd.to_numpy(); xg=g.bio1.to_numpy()
NORM=mpl.colors.Normalize(xg.min(),xg.max()); CM=plt.get_cmap("coolwarm"); bc=xg.mean()
fig=plt.figure(figsize=(11.8,3.9)); gs=fig.add_gridspec(1,2,width_ratios=[1.3,1],wspace=0.26)
a=fig.add_subplot(gs[0,0]); style(a); panel(a,"a",x=-0.07); a.axvline(0,color="0.4",lw=0.9,ls="--")
o=np.argsort(b); b0_=sc*CO.loc[T,"estimate"]; s0_=sc*CO.loc[T,"se"]
a.axvspan(b0_-1.96*s0_,b0_+1.96*s0_,color=PC2(T),alpha=0.14,lw=0); a.axvline(b0_,color=PC2(T),lw=1.4)
for yi,j in enumerate(o):
    a.errorbar(b[j],yi,xerr=e[j],fmt="o",ms=4.2,color=CM(NORM(xg[j])),mec="0.25",mew=0.5,
               ecolor=CM(NORM(xg[j])),elinewidth=1.0,capsize=1.6)
a.set_yticks(range(len(g))); a.set_yticklabels(g.garden.to_numpy()[o].astype(int),fontsize=5.5)
a.set_ylim(-1,len(g)); a.set_ylabel("site",fontsize=7.5)
a.annotate(f"{pct(b0_)} ± {1.96*s0_:.2g} (95% CI), p = {CO.loc[T,'p']:.2g};  "
           f"negative in {(b<0).sum()}/{len(g)} gardens",xy=(0,1.02),xycoords="axes fraction",
           fontsize=7,color="0.3",va="bottom")
a.set_xlabel("% fitness per carried coding SV, per garden",fontsize=8)
a=fig.add_subplot(gs[0,1]); style(a,axis="both"); panel(a,"b",x=-0.10); a.axhline(0,color="0.4",lw=0.9,ls="--")
a.errorbar(xg,b,yerr=e,fmt="none",ecolor="0.85",elinewidth=0.8,zorder=1)
a.scatter(xg,b,s=34,c=xg,cmap=CM,norm=NORM,linewidth=0.4,edgecolor="0.3",zorder=3)
xx=np.linspace(xg.min(),xg.max(),60); xc=xx-bc; i0,i1=T,f"{T}:bio1c"
fit=CO.loc[i0,"estimate"]+CO.loc[i1,"estimate"]*xc
v=VV.loc[i0,i0]+xc**2*VV.loc[i1,i1]+2*xc*VV.loc[i0,i1]
a.fill_between(xx,sc*(fit-1.96*np.sqrt(v)),sc*(fit+1.96*np.sqrt(v)),color=PC2(T),alpha=0.15,lw=0)
a.plot(xx,sc*fit,color=PC2(T),lw=1.8)
a.annotate(f"slope {pct(sc*CO.loc[i1,'estimate'])}/°C,  {PLAB} = {PP[T]:.2g}",
           xy=(0.02,0.04),xycoords="axes fraction",fontsize=7.2,color="0.25")
a.set_xlabel("garden temperature  bio1 (°C)",fontsize=8)
a.set_ylabel("% per carried variant, per garden",fontsize=7.5)
cb=fig.colorbar(mpl.cm.ScalarMappable(norm=NORM,cmap=CM),ax=a,pad=0.02,fraction=0.03,aspect=26)
cb.set_label("garden bio1 (°C)",fontsize=7.5)
save(fig,"model_by_garden",nb=True); plt.show()
print(f"coding-SV effect per garden: {b.min():+.2f}% .. {b.max():+.2f}%, "
      f"negative in {(b<0).sum()}/{len(g)} gardens")
"""

md_garden2 = """### Every burden, garden by garden

The same quantity for each burden that carries a temperature interaction, so the coding result can be read
against the others. Each point is one garden's **total** effect from the full model — fixed part + its
temperature term + that garden's random slope — with every covariate held in: kinship, the SNP coding
burden, assembly route, origin climate, local adaptation fitted per garden, and the other burdens
simultaneously. **Red** marks gardens where the effect is positive. The line is the model's fitted
temperature trend with its 95 % CI."""

code_garden2 = r'''
fig,axs=plt.subplots(1,len(SVT),figsize=(4.2*len(SVT),3.5))
for a,T in zip(np.atleast_1d(axs),SVT):
    style(a,axis="both"); a.axhline(0,color="0.4",lw=0.9,ls="--")
    sc=PV(T); g=GD[GD.term==T]; b=sc*g.total.to_numpy(); xg=g.bio1.to_numpy()
    er=1.96*sc*g.cond_sd.to_numpy(); pos=b>0
    a.errorbar(xg,b,yerr=er,fmt="none",ecolor="0.85",elinewidth=0.8,zorder=1)
    a.scatter(xg[~pos],b[~pos],s=34,color=PC2(T),edgecolor="0.25",linewidth=0.4,zorder=3)
    a.scatter(xg[pos],b[pos],s=34,color="#C0392B",edgecolor="0.25",linewidth=0.4,zorder=3)
    xx=np.linspace(xg.min(),xg.max(),60); xc=xx-xg.mean(); i1=f"{T}:bio1c"
    fit=CO.loc[T,"estimate"]+CO.loc[i1,"estimate"]*xc
    v=VV.loc[T,T]+xc**2*VV.loc[i1,i1]+2*xc*VV.loc[T,i1]
    a.fill_between(xx,sc*(fit-1.96*np.sqrt(v)),sc*(fit+1.96*np.sqrt(v)),color=PC2(T),alpha=0.15,lw=0)
    a.plot(xx,sc*fit,color=PC2(T),lw=1.8,zorder=2)
    a.annotate(f"{LAB2(T)}\n{(b>0).sum()}/{len(g)} gardens positive\n"
               f"slope {pct(sc*CO.loc[i1,'estimate'])}/degC, {PLAB} = {PP[T]:.2g}",
               xy=(0.03,0.97),xycoords="axes fraction",va="top",ha="left",fontsize=7.2,color="0.25")
    y0,y1=a.get_ylim(); a.set_ylim(y0,y1+0.30*(y1-y0))
    a.set_xlabel("garden temperature  bio1 (degC)",fontsize=8)
    a.set_ylabel("% per carried variant, per garden",fontsize=7.5)
fig.subplots_adjust(wspace=0.32)
save(fig,"model_by_garden_all",nb=True); plt.show()
for T in SVT:
    g=GD[GD.term==T]; b=PV(T)*g.total.to_numpy()
    print(f"{LAB2(T):20s} per garden {b.min():+.3f}% .. {b.max():+.3f}%   "
          f"positive in {(b>0).sum():2d}/{len(g)} gardens")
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
RS=pd.read_csv(f"{PA}/resid_M2p_reml{SUF}.csv",dtype={"founder":str,"garden":str})
GDX=GD; TT=SVT; LBP={t:LAB2(t) for t in SVT}
gb=GDX.drop_duplicates("garden")[["garden","bio1"]].copy(); gb["garden"]=gb.garden.astype(str)
order=gb.sort_values("bio1").garden.to_list(); bio=dict(zip(gb.garden,gb.bio1))
NORM=mpl.colors.Normalize(min(bio.values()),max(bio.values())); CM=plt.get_cmap("coolwarm")
NEGC,POSC="#1F4E79","#C0392B"                      # negative slope / positive slope
fig,axs=plt.subplots(len(TT),len(order),figsize=(0.80*len(order),2.0*len(TT)),
                     sharex=True,sharey="row",gridspec_kw=dict(hspace=0.34,wspace=0.05))
axs=np.atleast_2d(axs)
for ri,T in enumerate(TT):
    sc=PV(T); tot={str(r.garden):r.total for r in GDX[GDX.term==T].itertuples()}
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
fig.supxlabel("burden (z-scored rate) -- one panel per garden, ordered by garden temperature",
              fontsize=8.5,y=0.02)
cb=fig.colorbar(mpl.cm.ScalarMappable(norm=NORM,cmap=CM),ax=axs,pad=0.006,fraction=0.012,aspect=34)
cb.set_label("garden bio1 (degC) -- colour of the garden number",fontsize=7.5)
cb.ax.tick_params(labelsize=6)
save(fig,"model_per_garden_panels",nb=True); plt.show()
print("per-garden CONDITIONAL slope (full model) vs RAW within-garden slope, % per carried variant\n")
for T in TT:
    sc=PV(T); tot={str(r.garden):r.total for r in GDX[GDX.term==T].itertuples()}
    rw=np.array([sc*np.polyfit(RS[T].to_numpy()[(RS.garden==g).to_numpy()],
                               RS.y.to_numpy()[(RS.garden==g).to_numpy()],1)[0] for g in order])
    cd=np.array([sc*tot[g] for g in order])
    print(f"{LBP[T]:18s} conditional {cd.min():+.2f}..{cd.max():+.2f}, positive in {(cd>0).sum():2d}/{len(order)}"
          f"   |   raw {rw.min():+.2f}..{rw.max():+.2f}, positive in {(rw>0).sum():2d}/{len(order)}"
          f"   |   r(raw, conditional) = {np.corrcoef(rw,cd)[0,1]:+.2f}")
'''
md_freq = _ns["md_freq"].replace("## 7 ·", "## 7 ·")
md_size = _ns["md_size"].replace("## 8 ·", "## 8 ·")
code_freq, code_size = _ns["code_freq"], _ns["code_size"]

md_tech = """## 9 · Sequencing technology — does either panel carry the result on its own?

The 231 founders come from two sources: **78** with their own long-read cactus assembly and **153**
genotyped from short reads with PanGenie. SV detection differs sharply between them — a founder with its
own assembly is called a carrier of ~28 % more events while being genotyped at only ~5 % more — so the
coding result should not rest on one panel.

The model is refitted on each panel alone and compared against all 231 together. `cactus` drops out of
the fixed effects inside a panel, where it is constant; everything else is unchanged.

The orange band is the 95 % CI of the whole-panel estimate, carried across so each arm can be read
against it rather than only against zero."""

code_tech = r'''
TPAN=[("_cactus","cactus assemblies\n(78 founders)","#4A3B6B"),
      ("_shortread","short-read / PanGenie\n(153 founders)","#6B5A8E")]
def tload(tag):
    S=f"_x_obio1cobio1cbio1c_re0obio1cgarden_all6{tag}_refid{MS}_intall{MT}"
    co=pd.read_csv(f"{PA}/coef_M2p_reml{S}.csv").set_index("term")
    sc=pd.read_csv(f"{PA}/pooled_rate_scale_x_obio1cobio1cbio1c_all6{tag}{MS}{MT}.csv").set_index("context")
    sp=pd.read_csv(f"{PA}/spec_M2p_reml{S}.csv").iloc[0]
    k=100/(sc.loc["CDS","sd_rate"]*sc.loc["CDS","med_called"])
    return co,k,int(sp.n_founders)
UN=CO.loc["sv_CDS","estimate"]*PV("sv_CDS"); UNS_=CO.loc["sv_CDS","se"]*PV("sv_CDS")
LO,HI=UN-1.96*UNS_,UN+1.96*UNS_
fig,a=plt.subplots(figsize=(7.8,3.3)); style(a); a.axvline(0,color="0.35",lw=1,ls="--")
a.axvspan(LO,HI,color="#B04A00",alpha=0.10,lw=0,zorder=1)
a.axvline(UN,color="#B04A00",lw=1.3,ls=":",zorder=2)
labs=[]
for i,(tag,lab,col) in enumerate(TPAN):
    co,k,n=tload(tag); e,s_=co.loc["sv_CDS","estimate"]*k,co.loc["sv_CDS","se"]*k
    a.errorbar(e,i,xerr=1.96*s_,fmt="o",color=col,mfc=col if co.loc["sv_CDS","p"]<0.05 else "white",
               mew=1.2,ms=7,capsize=2.5,zorder=3)
    a.annotate(f"p = {co.loc['sv_CDS','p']:.3g}",xy=(0.985,i),xycoords=("axes fraction","data"),
               ha="right",va="center",fontsize=7,color="0.35")
    if i<len(TPAN)-1: a.axhline(i+0.5,color="0.93",lw=0.8)
    labs.append(lab)
a.axhline(len(TPAN)-0.5,color="0.75",lw=0.9,ls="--")
a.errorbar(UN,len(TPAN),xerr=1.96*UNS_,fmt="o",color="#B04A00",mew=1.2,ms=7,capsize=2.5,zorder=3)
a.annotate(f"p = {CO.loc['sv_CDS','p']:.3g}",xy=(0.985,len(TPAN)),xycoords=("axes fraction","data"),
           ha="right",va="center",fontsize=7,color="#B04A00")
labs.append("both together\n(231 founders)")
a.set_yticks(range(len(TPAN)+1)); a.set_yticklabels(labs,fontsize=8)
a.get_yticklabels()[-1].set_color("#B04A00")
a.set_ylim(len(TPAN)+0.5,-0.5)
x0,x1=a.get_xlim(); a.set_xlim(x0,x1+0.30*(x1-x0))
a.set_xlabel("% fitness per carried coding SV  (± 95% CI)",fontsize=8.5)
save(fig,"model_tech_panels",nb=True); plt.show()
print("CODING-SV BURDEN BY SEQUENCING TECHNOLOGY\n")
rows=[]
for tag,lab,_ in TPAN+[("","both together",None)]:
    co,k,n=tload(tag) if tag else (CO,PV("sv_CDS"),231)
    e,s_=co.loc["sv_CDS","estimate"]*k,co.loc["sv_CDS","se"]*k
    rows.append({"panel":lab.replace(chr(10)," "),"founders":n,
                 "%/carried variant":f"{e:+.4f}","95% CI":f"[{e-1.96*s_:+.3f}, {e+1.96*s_:+.3f}]",
                 "per SD":f"{co.loc['sv_CDS','estimate']:+.4f} +- {co.loc['sv_CDS','se']:.4f}",
                 "p":f"{co.loc['sv_CDS','p']:.4g}"})
print(pd.DataFrame(rows).to_string(index=False))
c0,k0,_=tload("_cactus"); c1,k1,_=tload("_shortread")
d=c0.loc["sv_CDS","estimate"]-c1.loc["sv_CDS","estimate"]
sd=np.sqrt(c0.loc["sv_CDS","se"]**2+c1.loc["sv_CDS","se"]**2)
print(f"\n  cactus vs short-read, per SD: {d:+.4f} +- {sd:.4f}   z = {d/sd:+.2f}   "
      f"p = {2*stats.norm.sf(abs(d/sd)):.3g}")
print("  (independent panels, so the difference SE is the root-sum-square of the two)")
'''
md_avp  = _K["md_avp"].replace("## 1 ·", "## 10 ·")
md_infl = _K["md_infl"].replace("## 2 ·", "## 11 ·")
md_deld = _K["md_deld"].replace("## 3 ·", "## 12 ·")
code_load_diag, code_avp, code_infl, code_deld = (_K["code_load"], _K["code_avp"],
                                                  _K["code_infl"], _K["code_deld"])

md_lare = """## 14 · Every term of the model, in one figure

The whole fit in one place: every fixed effect with its 95 % confidence interval. Filled markers are
p < 0.05. Three panels because the scales differ by more than an order of magnitude — on a shared axis the
interaction intervals collapse onto the zero line and you cannot see whether they cross it.

**(a)** burden effects at an average-temperature garden. **(b)** how each changes per °C of garden
temperature, tested by likelihood ratio. **(c)** the two local-adaptation terms, on the model's own scale —
these have no per-carried-variant conversion.

Local adaptation is fitted **per garden** here, `(0 + obio1c | garden)`: the single `obio1c:bio1c`
coefficient forces it to scale linearly with garden temperature, and the per-garden slopes run from −0.15
to +0.18, so it does not. Everything above is fitted this way too."""

code_lare = r'''
LRS=SUF
CO2=pd.read_csv(f"{PA}/coef_M2p_reml{LRS}.csv").set_index("term")
VC2=pd.read_csv(f"{PA}/varcomp_M2p_reml{LRS}.csv")
LL2=pd.read_csv(f"{PA}/loglik_M2p_reml{LRS}.csv").iloc[0]
ll2=lambda n: pd.read_csv(f"{PA}/loglik_{n}{LRS}.csv").logLik[0]
LRT2={t: stats.chi2.sf(2*(ll2("M2p_ml")-ll2(f"M2p_ml_drop_{t}")),1) for t in SVT}
OB2=next(t for t in CO2.index if set(t.split(":"))=={"obio1c","bio1c"})
PVX={t:PV(t) for t in VPS}; CLX=PAL2
LBL={**{t:LAB2(t) for t in VPS},"obio1c":"origin climate","bio1c:obio1c":"origin x garden climate"}
BT=BURD; IT=SVT
BLK=[[(t,t,CO2.loc[t,"p"],PVX[t],CLX[t],LBL[t]) for t in BT],
     [(f"{t}:bio1c",t,PP[t],PVX[t],CLX[t],LBL[t]+" x temp.") for t in IT],
     [("obio1c","obio1c",CO2.loc["obio1c","p"],1.0,"#8C6D1F",LBL["obio1c"]),
      (OB2,OB2,PP_LA,1.0,"#8C6D1F",LBL["bio1c:obio1c"])]]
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
        tag=(f"{PLAB} = " if term.endswith(":bio1c") else "p = ")+f"{pv:.3g}"
        a.annotate(tag,xy=(1.03,i),xycoords=("axes fraction","data"),ha="left",va="center",
                   fontsize=7.0,color="0.35",annotation_clip=False)
    a.set_xlabel(xl,fontsize=8)
save(fig,"model_fullmodel_allterms",nb=True); plt.show()
print("THE FULL MODEL, local adaptation fitted per garden -- all fixed effects\n")
out=[]
for t in CO2.index:
    base=t.split(":")[0]; k=PVX.get(base)
    out.append({"term":t,"estimate":f"{CO2.loc[t,'estimate']:+.6f}","se":f"{CO2.loc[t,'se']:.6f}",
                "95% CI":f"[{CO2.loc[t,'estimate']-1.96*CO2.loc[t,'se']:+.4f}, "
                         f"{CO2.loc[t,'estimate']+1.96*CO2.loc[t,'se']:+.4f}]",
                "Wald p":f"{CO2.loc[t,'p']:.4g}",
                "LRT p":(f"{LRT2[base]:.4g}" if t.endswith(":bio1c") and base in LRT2 else ""),
                PLABT:(f"{PP[base]:.4g}" if t.endswith(":bio1c") and base in PP
                          else (f"{PP_LA:.4g}" if t==OB2 else "")),
                "%/carried variant":(f"{CO2.loc[t,'estimate']*k:+.4f}" if k else "")})
print(pd.DataFrame(out).to_string(index=False))
print("\nINTERACTIONS -- are they significant?")
print(pd.DataFrame([{"interaction":f"{t}:bio1c","%/variant/degC":f"{CO2.loc[t+':bio1c','estimate']*PVX[t]:+.5f}",
                     "LRT p":f"{LRT2[t]:.4g}",PLABU:f"{PP[t]:.4g}",
                     "p < 0.05":PP[t]<0.05} for t in IT]).to_string(index=False))
if NPERM:
    print(f"\n  Interactions are judged on the PERMUTATION null ({NPERM} replicates): their Wald/LRT")
    print( "  p-values are anti-conservative. Main effects are reported as fitted -- there a Freedman-Lane")
    print( "  permutation and a residual bootstrap (20k each) agree with Wald to three decimals.")
else:
    print( "\n  No permutation null was run for these fits: interactions are judged on their likelihood-ratio")
    print( "  test, which the rate model's permutation null showed to be mildly anti-conservative (null SD of z 1.0-1.3).")
print("\nRANDOM EFFECTS"); print(VC2.to_string(index=False))
print(f"\nlogLik {LL2.logLik:.4f}   df {int(LL2.df)}   singular {LL2.singular}")
'''

md_tab = """## 15 · The complete coefficient table

Every fixed effect on the model's own scale — per SD of the standardised rate, which is what R reports —
rather than the per-variant display scale used in the figures. Nothing is omitted."""

code_tab = r"""
print("="*84); print("FIXED EFFECTS")
print(pd.DataFrame([{"term":t,"estimate":f"{CO.loc[t,'estimate']:+.5f}","se":f"{CO.loc[t,'se']:.5f}",
                     "z":f"{CO.loc[t,'z']:+.3f}","Wald p":f"{CO.loc[t,'p']:.3g}"} for t in CO.index]
                  ).to_string(index=False))
print(f"\nLIKELIHOOD-RATIO TESTS for the burden x temperature terms (1 df each, {len(SVT)} fitted):")
print(pd.DataFrame([{"term":t,"LRT p":f"{LRT[t]:.5g}",PLABU:f"{PP[t]:.5g}",
                     "p < 0.05":PP[t]<0.05} for t in SVT]).to_string(index=False))
print("\nRANDOM EFFECTS"); print(VC.to_string(index=False))
print("\nPER-VARIANT SCALING (display only; enters no fit, changes no p-value):")
print(pd.DataFrame([{"context":c,"sd_rate":f"{SCL.loc[c,'sd_rate']:.6f}",
                     "median called":f"{SCL.loc[c,'med_called']:,.0f}",
                     "variants per SD":f"{VPS['sv_'+c]:.1f}"} for c in SCL.index]).to_string(index=False))
"""

md_read = """## 16 · Reading it

All burdens count each variant's **minor allele** (Definitions), so nothing here depends on which allele Col-0 carries.

### The result

**Coding SVs: a consistent negative direction, borderline at the average garden, clearer in warmer ones.** At a garden
of average temperature the coding burden costs −0.85 % of founder fitness per carried event, 95 % CI [−1.76, +0.06],
p = 0.066 (permutation p = 0.061; the bootstrap CI matches the Wald one). Its interaction with garden temperature is
−0.12 % per carried event per °C (LRT p = 0.013, **permutation p = 0.046**): the fitted cost is about zero in the
coldest gardens and −1.4 to −1.7 % in the warmest; it is negative in 27 of 31 gardens.

| check | coding SVs |
|---|---|
| frequency (§7) | rare (minor-allele count 2–12) −1.71 % (p = 0.044), common −0.38 % (p = 0.48); contrast p = 0.17 |
| size (§8) | 50–99 bp −1.36 %, 100–499 bp +0.11 %, ≥ 500 bp −1.79 % (p = 0.028); omnibus p = 0.16 |
| technology (§9) | cactus −2.03 % (p = 0.003), short-read −0.92 % (p = 0.14); difference p = 0.067 |
| ecotypes (§11) | 231 leave-one-out refits, all negative; the most influential founder moves it by 20 % |
| dropping 10–20 % at random (§12) | 100 % of refits negative; 40–45 % reach p < 0.05 |
| tails (§13) | 65–120 % of the coding effect retained under every trim |
| equal event counts (§2) | every context thinned to ~1,200 events: median −0.74 %, negative in 24 of 24 |

The direction is robust to every partition; the significance at the average garden is not. Once the five other SV
burdens and the SNP coding burden are in the model (they correlate 0.8–0.9 with it, all tracking how many rare alleles
a founder carries), the coding term is estimated from a small independent slice of its variance. The load + placement
reparameterisation (`sv_burden_enrichment.ipynb`), which removes that collinearity, gives the same picture: placement
in CDS costs fitness in warm gardens (interaction p = 0.005), not at the average one. The clearest coding signal is
in what the SV carries: TE insertions into exons (`sv_burden_cargo.ipynb`, TE · CDS −2.5 %, p = 0.018).

### The other terms

**Reference-TE SVs are positive** (+0.54 % per carried event, p = 0.010, permutation p = 0.011), as are intergenic SVs
in direction (+0.25 %, p = 0.12); both shrink when the tails of the burden distribution are trimmed (§13). Do not read
them as beneficial SVs: they are positive only conditional on the coding and other burdens, in a model whose burdens
all rise together. **Promoter × temperature** is the other interaction that survives the permutation null
(+0.04 % per °C, permutation p = 0.007), on a null main effect (p = 0.81).

### What this does not establish

⚠ **Robustness is not identification.** §§11–12 show the estimate does not depend on particular ecotypes. Whether
something correlated with SV burden, rather than the SVs, causes the fitness difference is a separate question; the
local-adaptation control (`obio1c`, `obio1c:bio1c`) is the relevant test, and `obio1c` is a single summary of
provenance, so the control is incomplete.

⚠ **The 0.90 call-rate filter matters.** It keeps ~27 % of coding events, and the pooled estimate does not survive
relaxing it without splitting by call-rate tier (`sv_burden_callrate.ipynb`). The claim is about coding SVs that can be
genotyped reliably across the panel.

⚠ The per-garden panels (§6) come from the fitted model, so they carry every covariate and are shrunk toward the
fitted line. The 27-of-31 count describes the fit, not independent evidence; the test is the fixed effect.

### Suggested reporting

> Coding SVs carry a consistently negative association with founder fitness (−0.85 % per carried minor allele at a
> garden of average temperature, 95 % CI −1.76 to +0.06, p = 0.066) that strengthens in warmer gardens
> (−0.12 % per °C, permutation p = 0.046), controlling for founder origin climate and its interaction with garden
> climate, a matched SNP coding burden, the other SV burdens, assembly route and SNP kinship. The direction holds in
> every leave-one-out and subsampled refit; its significance at the average garden is borderline because the coding
> burden is collinear with the other burdens. TE insertions into coding sequence carry the clearest cost.
"""

md_methods = """## As run

**The fit.** `_sv_burden_pooled_models.R` with
`POOL_SET=all6 INTER_SET=all BURDEN_ORIGIN=all ONESTAGE_DIR=onestage_all FINAL_OUT=final_models_pooled_all`,
`EXTRA_FIXED="obio1c + obio1c:bio1c"`, `EXTRA_RE="(0 + obio1c | garden)"`, `RE_DROP=fid`, tasks 0–8
(`_submit_refit_ctx.sh`). Outputs carry the suffix
`_x_obio1cobio1cbio1c_re0obio1cgarden_all6_refid_intall`. Nothing is refitted in this notebook; every number is read from
the R output.

- **Burdens.** `founder_burden_event.csv` — truvari-collapsed SV **events**, insertions and deletions summed
  within a context, origin class `all`, z-scored across the 231 founders. The stratified sections read
  `founder_burden_event_{freq,size}.csv` from `_sv_burden_strata.py`, which lowers the carrier floor to 1
  for the frequency bins and holds it at 2 for the size bins so the singleton class cannot leak in.
- **`RE_DROP=fid`.** The independent founder intercept estimated 4.9 × 10⁻⁷ in the unpruned fit (measured
  on the earlier four-burden arm). Removing it costs one parameter for no change in fit. It does **not**
  make the fit non-singular: two burden garden-slopes sit at the boundary under all6.
- **`obio1c` vs `bio1c`.** `obio1c` is the **founder's origin** bio1, centred over the founders and *not*
  standardised (hence the rescaling in §3); `bio1c` is the **garden's** bio1, centred over the 31 gardens.
  lme4 names the interaction `bio1c:obio1c` by model-frame order; the load cell resolves the spelling.
- **Per-variant scaling.** `sd_rate × med_called` from the arm's `pooled_rate_scale*.csv`. A display scaling
  only. `RE_DROP` does not change the burdens, so the reported fit shares the scale file of its unpruned
  twin. Each *stratified* arm has its own file: before 2026-09-29 the name was tagged only with `SUBSET`
  and stratified arms overwrote one another; `_regen_rate_scales.py` rebuilt the lost ones, validated by
  reproducing the survivors to machine precision.
- **LRTs.** Read from the named `loglik_*.csv` files, never by globbing: this directory also holds
  `SUBSET=`, `RE_DROP=` and other `EXTRA_FIXED` runs.
- **Diagnostics (§§7–10).** Computed here, not in R. The response is averaged over the 31 gardens, reducing
  the mixed model to a 231-observation GLS whose main effects reproduce the LMM's to machine precision (§7
  verifies it) because `bio1c` is centred and the design is balanced. Leave-one-out and delete-d refits
  *condition* on the retained founders — the covariance is re-inverted on the retained submatrix of `V`,
  not row-deleted from `V⁻¹`, which would be a different model.
- **Burdens and every fit shown** (reported model, frequency / size strata, technology panels, trims,
  equalised-count refits, the interaction permutation null and the main-effect permutation and bootstrap) count each
  variant's MINOR allele (`COUNT=minor` builds, `CRTAG=_minor` fits; `_submit_minor_build.sh`, `_submit_minor_refit.sh`,
  `_submit_perm_minor.sh`, `_sv_burden_main_perm.py` → `perm_main_effects_minor.csv`, `boot_main_effects_minor.csv`),
  on the 2026-10-07 classification: RepBase-only TE classification, SVs located by their flanking bases, TE-derived
  genes removed from the gene models. The founder-mean reduction (§§10–12) reads its inputs from
  `_burden_founder_table.py`, which checks that it reproduces the fit.
- **Every other specification** ever fitted — `shared` origin filter, TE dropped, no local-adaptation
  control, split insertions/deletions, single-technology panels — is indexed in
  `results/sv_adaptive/model_specs.csv` and `model_registry.csv`, each fit carrying a `spec_*.csv` with its
  literal formula, founder counts, singularity flag and git commit."""

md_trim = """## 13 · Is the result carried by the tails?

The leave-one-ecotype-out and delete-d jackknives ask whether *any* subset of founders carries an effect.
They are the wrong instrument for a different worry: the burdens are **right-skewed** (skew +1.19 for UTR,
+1.24 promoter, +1.30 intergenic; excess kurtosis up to **+4.3**, for TE; burden rates of `founder_burden_event.csv`), so a
handful of founders sit far out on the load axis and carry large leverage in a linear term. A random 10%
deletion usually leaves most of that tail in place.

So this section deletes the tail on purpose and refits. Two kinds:

**Trim on total SV load** — drop the top 10%, the bottom 10%, both, and the same at 5%. This asks whether
the result depends on the founders at the extremes of how much they carry.

**Trim on a context's own burden, top 10%** — separately for CDS, TE, intergenic and UTR. This is the
sharper test: it removes the right tail of the *predictor whose coefficient is being judged*, which is
exactly where leverage on that term lives.

Burdens are re-z-scored inside the retained founders, so each arm is a self-contained fit.

⚠ One reading rule. Dropping both tails removes ~20% of founders **and** compresses the range of every
burden, so some attenuation is expected for every term under those arms. The informative quantity is
therefore not how much a term shrinks, but how much it shrinks **relative to the others under the same
trim**. The table prints the retained fraction so that comparison is direct."""

code_trim = r'''import os
TRIMS=[("trimloadhi10","drop top 10% of total load"),("trimloadlo10","drop bottom 10% of total load"),
       ("trimloadboth10","drop both tails, 10%"),("trimloadhi5","drop top 5% of total load"),
       ("trimloadboth5","drop both tails, 5%"),("trimCDShi10","drop top 10% of CDS burden"),
       ("trimTEhi10","drop top 10% of TE burden"),("trimintergenichi10","drop top 10% of intergenic burden"),
       ("trimUTRhi10","drop top 10% of UTR burden"),("trimintronhi10","drop top 10% of intron burden"),
       ("trimpromoterhi10","drop top 10% of promoter burden")]
SHOW=SVT
# Each arm re-z-scores its burdens inside the retained founders, so its coefficient is per SD of the TRIMMED burden.
# It must be converted to % per carried variant with that arm's own SD (its own pooled_rate_scale file), not the
# all-founder one: trimming a tail shrinks the SD, and the full-sample divisor would make every trimmed estimate look
# attenuated by the ratio of the two SDs (2026-10-14 fix; until then up to ~30% understated for CDS).
TR={}; TPV={}
for tag,lab in TRIMS:
    f=f"{PA}/coef_M2p_reml{SUF0.replace(MS+'_intall','')}_{tag}{MS}_intall{MT}.csv"
    sf=f"{PA}/pooled_rate_scale{SCS0.replace(MS,'')}_{tag}{MS}{MT}.csv"
    if os.path.exists(f) and os.path.exists(sf):
        TR[tag]=pd.read_csv(f).set_index("term"); sc_=pd.read_csv(sf).set_index("context")
        TPV[tag]={f"sv_{c}":100/(sc_.loc[c,"sd_rate"]*sc_.loc[c,"med_called"]) for c in sc_.index}
print(f"{len(TR)} of {len(TRIMS)} trim arms available (each converted with its own per-variant scale)")
fig,axs=plt.subplots(1,2,figsize=(12.8,4.2),gridspec_kw=dict(wspace=0.50))
for ax,suf,what in ((axs[0],"","main effect"),(axs[1],":bio1c","interaction with temperature")):
    style(ax,axis="x"); ax.axvline(0,color="0.5",lw=1.0,ls=(0,(4,2)),zorder=0)
    yy=np.arange(len(SHOW))[::-1]*1.0
    for k,t in enumerate(SHOW):
        n=t+suf; col=PC2(t); kf=PV(t)
        e0=CO.loc[n,"estimate"]*kf
        vals=[TR[tag].loc[n,"estimate"]*TPV[tag][t] for tag,_ in TRIMS if tag in TR and n in TR[tag].index]
        if vals:
            ax.plot([min(vals),max(vals)],[yy[k]-0.26]*2,color=col,lw=3.2,alpha=0.26,
                    solid_capstyle="butt",zorder=1)
            ax.scatter(vals,np.full(len(vals),yy[k]-0.26),s=24,color=col,alpha=0.75,
                       linewidth=0.3,edgecolor="0.3",zorder=2)
        ax.errorbar(e0,yy[k],xerr=1.96*CO.loc[n,"se"]*kf,fmt="D",ms=6.5,lw=1.5,capsize=2.5,
                    color=col,markerfacecolor=col,zorder=4)
    ax.set_yticks(yy); ax.set_yticklabels([LAB2(t) for t in SHOW],fontsize=8.5)
    ax.set_ylim(yy.min()-1.0,yy.max()+0.5)
    ax.set_xlabel(f"{what}, % per carried variant",fontsize=8.5)
    ax.annotate(("a   " if not suf else "b   ")+what+f"\n     diamond = all 231 founders, dots = the {len(TR)} trims",
                xy=(0,1.06),xycoords="axes fraction",fontsize=8.4,fontweight="bold",color="0.3")
save(fig,"model_tail_trim",nb=True); plt.show()
for suf,what in (("","MAIN EFFECTS"),(":bio1c","INTERACTIONS WITH TEMPERATURE")):
    print(f"\n{what} -- value, and in brackets the fraction of the full-data effect retained\n")
    print("  "+f"{'arm':32s}"+"".join(f"{LAB2(t).replace('SVs, ',''):>20s}" for t in SHOW))
    base={t:CO.loc[t+suf,"estimate"]*PV(t) for t in SHOW}
    print("  "+f"{'all 231 founders':32s}"+"".join(f"{base[t]:>20.4f}" for t in SHOW))
    for tag,lab in TRIMS:
        if tag not in TR: continue
        cells=[]
        for t in SHOW:
            v=TR[tag].loc[t+suf,"estimate"]*TPV[tag][t]
            cells.append(f"{v:+.4f} ({100*v/base[t]:3.0f}%)")
        print("  "+f"{lab:32s}"+"".join(f"{c:>20s}" for c in cells))
    print("  "+f"{'retained, min-max':32s}"+"".join(f"{'%3.0f-%3.0f%%'%(min(r),max(r)):>20s}" for r in
          [[100*TR[tag].loc[t+suf,'estimate']*TPV[tag][t]/base[t] for tag in TR] for t in SHOW]))
print("\n  Read each column against its own 'all 231' row. A term whose retained fraction stays high under")
print("  every trim is not a tail artefact; a term that collapses when the tails go was being carried by")
print("  them. The both-tail arms attenuate everything a little, so compare terms WITHIN a row.")
'''

# ---------------------------------------------------------------------------------------------------------------------
# COUNT MODE TEXT. Count burdens are the reported measure since 2026-10-09; the rate texts above stay as they are (they
# build notebooks/burden_rate/sv_burden_model.ipynb). Every number below is read from the executed count notebook
# (2026-10-10 overnight fits: 18,397 events, >= 2 minor-allele carriers, 1,000-replicate interaction permutation null).
# If the count fits change, re-read sv_burden_model_count.ipynb and update these.
# ---------------------------------------------------------------------------------------------------------------------
def _sub(s, old, new):
    assert s.count(old) == 1, f"count text: rate passage not found once: {old[:60]!r}"
    return s.replace(old, new)

md_count_note = """# The founder SV-burden model — count burdens

**Count burdens are the reported measure** (since 2026-10-09). A founder's SV burden in each context is the **number**
of passing events whose minor allele it carries, z-scored across the 231 founders. The earlier rate version — that
number divided by the events the founder is called at — is `archive/burden_five_location_retired_2026-10-14/notebooks/burden_rate/sv_burden_model.ipynb`, built by the same
builder without `BURDEN_MODE=count`. The SNP coding burden `snp_CDS` is the minor-allele SNP coding **count** in the count build (since 2026-10-16; it was the rate until then) and the rate in the rate build.
"% per carried variant" is the coefficient divided by the SD of the count.

**Event set.** 18,397 SV events called in ≥ 90 % of founders with ≥ 2 **minor-allele** carriers (refitted 2026-10-10;
the earlier filter, ≥ 2 non-Col-0 carriers, gave 18,418). The shared *Definitions* cell below describes the count burden
and this filter.

**p-values.** The six burden × garden-temperature interactions and the local-adaptation interaction `obio1c:bio1c`
are judged on a **permutation p** from 1,000 garden-temperature permutations of this count model
(`_submit_perm_count.sh`); their Wald and LRT p-values are printed alongside. Main effects carry **Wald p**, checked
against a Freedman-Lane permutation and a residual bootstrap of the count fit (20,000 each, §2,
`_sv_burden_main_perm_count.py`). All p-values are uncorrected.

At the 0.9 call-rate floor nearly every founder is called at nearly every event, so the count and the rate are close
(`sv_burden_callrate_count.ipynb`); the count does not divide out call rate, so a missing call counts like an absent
allele."""

md_title_count = """# The founder SV-burden model

**One model, reported on its own.** Alternative specifications — the `shared` origin filter, dropping the
reference-TE term, omitting the local-adaptation control, the split insertion/deletion parameterisation,
single-technology panels — were all fitted, and are indexed in `results/sv_adaptive/model_specs.csv` and
`model_registry.csv`. None is shown here: carrying retired arms through the figures made the result harder
to read, not easier.

## The model, exactly as run

```r
y ~ snp_CDS + sv_CDS + sv_UTR + sv_intron + sv_TE + sv_promoter + sv_intergenic + cactus
    + sv_ctx:bio1c   for each of the six contexts
    + obio1c + obio1c:bio1c
    + (1 | garden) + (1 | kin) + (0 + obio1c | garden)
    + (0 + sv_ctx | garden)   for each of the six contexts
```

Fitted with `lme4qtl::relmatLmer`, kinship passed as `relmat`, on **all 231 founders × 31 gardens =
7,161 rows** — 153 short-read plus 78 cactus-assembly founders, with assembly route entering as the
covariate `cactus` rather than as a subset.

**Burdens.** Truvari-collapsed SV **events**, insertions and deletions pooled, one genomic context each,
located by the event's two flanking bases, by first match (CDS > UTR > intron > reference TE > promoter ≤ 1 kb >
intergenic; gene models without the TE-derived "protein-coding" genes; Definitions). No origin filter — every
event called in ≥ 90 % of founders with ≥ 2 **minor-allele** carriers enters: **18,397 events** (§1). A founder
"carries" an event when it has the event's **minor allele** (the allele at frequency ≤ 0.5 among called founders,
whichever of presence or absence that is), so the burden does not depend on which allele Col-0 carries. The SV burden
is the **count** of such events; the SNP coding burden counts minor alleles too but stays a rate (minor alleles
carried / SNPs called):

```
sv_<ctx>  =  z( minor alleles carried, ins + del )
```

| symbol | meaning |
|---|---|
| `bio1c` | the **garden's** mean annual temperature, centred on the mean of the 31 gardens |
| `obio1c` | the **founder's origin** bio1, centred over the 231 founders |
| `obio1c:bio1c` | **local adaptation**: origin climate × garden climate, containing no SV information |
| `snp_CDS` | matching SNP coding burden (minor-allele rate) · `cactus` = assembly route (0/1) |
| `kin` | founder random effect with covariance σ²K, K = SNP kinship |
| `(0 + sv_ctx \\| garden)` | independent random garden slope per modelled burden |
| `(0 + obio1c \\| garden)` | local adaptation gets its own strength in each garden |

Insertions and deletions are **pooled** because which label a variant receives depends on the Col-0
reference and is not a biological distinction — the same reason the site-frequency spectra in Figure 1 are
folded.

The independent founder intercept `fid` is **pruned**. In an earlier unpruned fit (the four-burden rate
parameterisation) its variance was estimated at essentially zero — all founder-level variation being absorbed by
kinship — so removing it costs one parameter for no change in fit. No unpruned count fit exists, so that check has
not been repeated here.

The count fit is **not** singular. Five of the six burden garden slopes are estimated away from zero; the
intergenic one is 1.0 × 10⁻⁵, effectively at the boundary (§15). The interactions rest on only 31 gardens, so §4
judges them on a permutation null rather than on the model's own p-values.

## Reading the coefficients

`bio1c` is centred, so each burden splits into two numbers that are read together:

- **`sv_ctx`** — the burden's effect **at a garden of average temperature** (13.5 °C): *are SVs in this
  context deleterious?*
- **`sv_ctx:bio1c`** — how that effect **changes per °C** of garden temperature.

Both come out of this one fit; no separate main-effects model is needed or used.

⚠ `obio1c:bio1c` is itself an interaction, so it is near-orthogonal to the burden main effects: it tests
the `sv_ctx:bio1c` terms hard and the `sv_ctx` terms only mildly. §15 returns to this."""

md_counts_count = """## 1 · What enters the model

Every truvari-collapsed SV event called in ≥ 90 % of founders with ≥ 2 minor-allele carriers — **18,397 events** —
split by class so the quantity the pooling merges is visible: the events a context's burden counts are the green plus
the orange segment.

All six contexts carry their own burden term and their own garden-temperature interaction, so every
passing event is in exactly one burden."""

md_cascade_count = """## 3 · How the context label is actually assigned

The six contexts are not six annotations — they are one annotation plus five residuals, produced by a
**first-match cascade**: `CDS > UTR > intron > TE > promoter ≤ 1 kb > intergenic`. A variant that hits
several layers gets the highest-ranked one, and the rest of its membership is discarded.

Everything below is the **18,397 events that enter the model** (call rate ≥ 90 %, ≥ 2 minor-allele carriers), not
the whole panel. **13.5 % of them hit more than one layer**, so for about one in seven the label is the rule's
choice rather than the annotation's. The left column is what each event *actually overlaps*; the right
column is what it gets *called*. Ribbon width is events.

Two things to look for:

**`promoter` and `intergenic` are 100 % single-layer by construction.** Anything also in a gene or a TE
was claimed upstream, so "promoter" means *promoter and nothing else* — a residual, not a category.

**`CDS` is among the least clean classes, not the non-coding ones**: 63 % of CDS events hit one layer only, the
same as reference TE and below intron (84 %); only UTR is lower (58 %). The commonest second layer is the promoter
window (23 % of CDS events). That is not a TAIR error: the promoter window is synthetic (1 kb upstream,
strand-aware) and **43 % of TAIR10 gene bodies overlap some other gene's 1 kb window** (TE-derived genes excluded), so a point variant
in a real CDS is routinely "also promoter". Event span adds to it, and the printed size breakdown
separates the two — a pure span effect would vanish for 1 bp insertions, a pure window effect would be
flat across sizes. Neither is: 18 % of 1 bp CDS insertions are also promoter, rising to 45 % above 1 kb."""

md_inter_count = """## 4 · The garden-temperature interactions

How each burden's effect **changes per °C** of garden temperature, in % per carried variant per °C
(± 95 % CI).

**Significance here is a permutation p-value, not the model's own.** Each of 1,000 replicates shuffles
which temperature belongs to which garden and refits the whole model, so founders keep their burdens and
kinship, gardens keep their own mean fitness, and only the garden-identity ↔ temperature pairing is
destroyed. This is necessary because these terms carry just **31 gardens** of information and their garden
random slopes are poorly estimated: under the null the SD of the z statistic runs **1.05–1.36** instead of 1, so
the Wald and LRT p-values are anti-conservative. Both are printed alongside so the size of the correction is
visible. The null is this model's own: 1,000 replicates on the same count burdens (`_submit_perm_count.sh`).

The **main effects are not treated this way**: a garden-temperature shuffle does not null them. For them §2 prints a
Freedman-Lane permutation p and a residual-bootstrap CI (20,000 each, `_sv_burden_main_perm_count.py`), which agree
with the Wald values (bootstrap SE within 2 % of the Wald SE).

Filled markers are permutation p < 0.05; p-values are uncorrected."""

md_garden_count = _sub(md_garden, "the test is the fixed-effect\nslope and its LRT, not the scatter.",
                                    "the test is the fixed-effect\nslope and its permutation p (§4), not the scatter.")

md_scale_count = _sub(md_scale, "per SD of the standardised rate", "per SD of the standardised count")

md_freq_count = _sub(md_freq, 
    """cactus founders carry a median 52 private events against 3 for
short-read (17×, p = 2 × 10⁻³³), 98 of 151 short-read founders carry **zero** private coding events, and
assembly route alone explains 37 % of the variance in the private burden rate. A three-bin fit restricted
to the 80 cactus founders, where detection is homogeneous, is in the model registry; it is not shown here
because n = 80, the fit is singular, and the private bin still behaves like a detection measure.""",
    """cactus founders carry many times more private events than short-read
founders, and assembly route alone explains a large share of the variance in the private burden (the figures are in
`archive/burden_five_location_retired_2026-10-14/notebooks/burden_rate/sv_burden_model.ipynb` §7; they were not recomputed for the count build). A three-bin fit restricted to
the 80 cactus founders, where detection is homogeneous, is in the model registry; it is not shown here because
n = 80 and the private bin still behaves like a detection measure.""")
md_freq_count = md_freq_count.replace("fitted on all 231 founders.",
    "fitted on all 231 founders. The\nfrequency split is the **only** change from the reported model (the earlier arm also added founder SV call rate as a\n"
    "covariate; refitted without it 2026-10-14).",1)
assert "the **only** change" in md_freq_count

md_size_count = _sub(_sub(md_size, 
    """the most balanced three-way split available in CDS (440 / 446 / 426
events).""",
    """chosen as the most balanced three-way split available in CDS (a median
founder carries 29 / 31 / 19 of them)."""),
    """— the largest CDS bin is 78 %
insertions, the smallest 38 %, because CDS insertions are larger here —""",
    """— the bins differ in their insertion
share, because CDS insertions are larger here (the shares were not recomputed for this event set) —""")

md_tech_count = """## 9 · Sequencing technology — does either panel carry the result on its own?

The 231 founders come from two sources: **78** with their own long-read cactus assembly and **153**
genotyped from short reads with PanGenie. SV detection differs between them — a founder with its own assembly is
called a carrier of more events while being genotyped at only slightly more (`archive/burden_five_location_retired_2026-10-14/notebooks/burden_rate/sv_burden_model.ipynb` §9
gives the figures) — and a count burden, unlike the rate, does not divide by the events a founder is called at. So
the coding result should not rest on one panel.

The model is refitted on each panel alone and compared against all 231 together. `cactus` drops out of
the fixed effects inside a panel, where it is constant; everything else is unchanged.

The orange band is the 95 % CI of the whole-panel estimate, carried across so each arm can be read
against it rather than only against zero."""

md_infl_count = _sub(md_infl, 
    """If no ecotype matters much, all 231 estimates pile up in a band far narrower than the CI, and
all of them sit well away from zero — which is what happens: the 231 refits span a band **22 % as wide as
the CI**, and none comes within **2.9 standard errors** of zero.""",
    """If no ecotype matters much, all 231 estimates pile up in a band far narrower than the CI. Here
the 231 refits span a band **18 % as wide as the CI** and all 231 are negative, but the closest to zero is only
**1.7 standard errors** from it: no ecotype flips the sign, and the coefficient is not far from zero relative to its
own uncertainty.""")

md_trim_count = _sub(md_trim, 
    """the burdens are **right-skewed** (skew +1.19 for UTR,
+1.24 promoter, +1.30 intergenic; excess kurtosis up to **+4.3**, for TE; burden rates of `founder_burden_event.csv`), so a
handful of founders sit far out on the load axis and carry large leverage in a linear term.""",
    """the burdens are **right-skewed** (the skew and kurtosis of the rate
burdens are in `archive/burden_five_location_retired_2026-10-14/notebooks/burden_rate/sv_burden_model.ipynb` §13; they were not recomputed for the counts, which at the 0.9
call-rate floor are close to the rates), so a handful of founders sit far out on the load axis and carry large
leverage in a linear term.""")
md_trim_count = md_trim_count.replace("Burdens are re-z-scored inside the retained founders, so each arm is a self-contained fit.",
    "Burdens are re-z-scored inside the retained founders, so each arm is a self-contained fit, and each arm's coefficient is\n"
    "converted to % per carried event with **that arm's own** SD of the count (until 2026-10-14 the all-founder SD was used,\n"
    "which understated every trimmed effect by the ratio of the two SDs). The intron and promoter trims are included.")
assert "that arm's own" in md_trim_count

md_lare_count = """## 14 · Every term of the model, in one figure

The whole fit in one place: every fixed effect with its 95 % confidence interval. Filled markers are
p < 0.05. Three panels because the scales differ by more than an order of magnitude — on a shared axis the
interaction intervals collapse onto the zero line and you cannot see whether they cross it.

**(a)** burden effects at an average-temperature garden, Wald p. **(b)** how each changes per °C of garden
temperature, judged on the permutation null (§4). **(c)** the two local-adaptation terms, on the model's own
scale — these have no per-carried-variant conversion; `obio1c` carries its Wald p, `obio1c:bio1c` its permutation p.

Local adaptation is fitted **per garden** here, `(0 + obio1c | garden)`: the single `obio1c:bio1c`
coefficient would force it to scale linearly with garden temperature, so each garden also gets its own
origin-climate slope (variance 0.0094 across gardens in this fit; per-garden values are not printed). Everything
above is fitted this way too."""

md_tab_count = """## 15 · The complete coefficient table

Every fixed effect on the model's own scale — per SD of the standardised count (for `snp_CDS`, of the SNP rate),
which is what R reports — rather than the per-variant display scale used in the figures. Nothing is omitted."""

md_read_count = """## 16 · Reading it

All burdens count each variant's **minor allele** (Definitions), so nothing here depends on which allele Col-0
carries. The SV burdens are **counts** of carried events, z-scored; "% per carried event" divides by the SD of the
count. Main effects carry Wald p; interactions a permutation p (1,000 garden-temperature permutations). All p-values
are uncorrected, read at p < 0.05.

### The result

**Coding SVs: negative at the average garden, marginally significant there, clearer in warmer gardens.** At a garden
of average temperature the coding burden costs −0.91 % of founder fitness per carried event, 95 % CI [−1.81, −0.005],
Wald p = 0.049 — the interval only just excludes zero. Resampling puts it on the threshold from both sides: a
Freedman-Lane permutation gives p = 0.050, and the residual bootstrap 95 % CI, [−1.82, +0.01], just includes zero (§2).
Its interaction with garden temperature is −0.12 % per carried event per °C, 95 % CI [−0.21, −0.04]
(Wald p = 0.006, LRT p = 0.007, **permutation p = 0.039**; the null SD of its z is 1.32, which is why the permutation
p is the larger). The fitted per-garden coding effect runs from −1.77 % to +0.20 % and is negative in 29 of 31
gardens.

| check | coding SVs |
|---|---|
| frequency (§7) | rare (minor-allele count 2–12) −1.95 % (p = 0.022), common −0.54 % (p = 0.31); contrast p = 0.14 |
| size (§8) | 50–99 bp −1.30 % (p = 0.12), 100–499 bp −0.02 % (p = 0.97), ≥ 500 bp −1.87 % (p = 0.022); omnibus p = 0.19 |
| technology (§9) | cactus −1.96 % (p = 0.005), short-read −1.04 % (p = 0.095); difference p = 0.12 |
| ecotypes (§11) | 231 leave-one-out refits, all negative; the most influential founder moves it by 19 %; the closest refit is 1.7 SE from zero |
| dropping 10–20 % at random (§12) | 100 % of refits negative; 58.5 % (10 % dropped) and 48.3 % (20 % dropped) reach p < 0.05 |
| tails (§13) | 89–123 % of the coding main effect and 75–127 % of its temperature interaction retained under the eleven trims |
| equal event counts (§2) | every context thinned to ~1,200 events: mean −0.72 %, negative in 24 of 24 |
| raw (§10) | founder mean fitness against carried coding events, no adjustment: r = −0.30 (p = 2.5 × 10⁻⁶) |

The direction is robust to every partition; the significance at the average garden is marginal. p = 0.049 sits on
the threshold (permutation p = 0.050, bootstrap CI touching zero), only about half of the 10–20 % subsampled refits reach p < 0.05, and the stratified contrasts (rare vs
common, the three size bins, cactus vs short-read) are all non-significant — the size bins do not even order as
purifying selection predicts (the middle bin is near zero). The coding term is estimated conditional on five other SV
burdens and the SNP coding burden, all of which rise with how many minor alleles a founder carries, so it rests on the
part of the coding burden the others do not share. The content and load + placement models
(`sv_burden_cargo_count.ipynb`, `sv_burden_enrichment_count.ipynb`) take that collinearity on directly; their count
results are read there, not here.

### The other terms

**Reference-TE SVs are positive** (+0.55 % per carried event, Wald p = 0.010), positive in all 31 gardens of the
fitted model and keeping 97–108 % of the effect under the trims. **Intergenic SVs** point the same way (+0.28 %,
p = 0.075) but keep only 24–106 % under the trims, so their estimate leans on the tails of the burden distribution.
Do not read either as beneficial SVs: they are positive only conditional on the coding and other burdens, in a model
whose burdens all rise together.

**Promoter × temperature** is the other interaction that survives the permutation null (+0.045 % per °C, 95 % CI
[+0.018, +0.071], LRT p = 0.001, permutation p = 0.005), on a null main effect (−0.03 %, p = 0.83). On the common scale
of §5 it is 1.23× the local-adaptation term; coding × temperature is 0.64×. Reference-TE × temperature (−0.03 % per °C,
LRT p = 0.074, permutation p = 0.18) and the other three interactions are not significant.

Local adaptation itself, `obio1c:bio1c`, is +0.0091 per °C of origin per °C of garden (Wald p = 0.038, permutation
p = 0.043). The SNP coding burden (−0.002 % per SNP, p = 0.14) and assembly route (+0.08, p = 0.50) are null.

### What this does not establish

⚠ **Robustness is not identification.** §§11–12 show the estimate does not depend on particular ecotypes. Whether
something correlated with SV burden, rather than the SVs, causes the fitness difference is a separate question; the
local-adaptation control (`obio1c`, `obio1c:bio1c`) is the relevant test, and `obio1c` is a single summary of
provenance, so the control is incomplete.

⚠ **A count does not divide out detection.** A missing call counts like an absent allele, and a founder with its
own assembly is called a carrier of more events. `cactus` absorbs a mean shift between the panels (here +0.08,
p = 0.50), not a panel-specific slope; §9 is the check, and both panels point the same way.

⚠ **The 0.90 call-rate filter matters.** The claim is about coding SVs that can be genotyped reliably across the
panel; relaxed floors are in `sv_burden_callrate_count.ipynb`.

⚠ The per-garden panels (§6) come from the fitted model, so they carry every covariate and are shrunk toward the
fitted line. The 29-of-31 count describes the fit, not independent evidence; the test is the fixed effect.

⚠ Nothing is corrected for the seven burden main effects and six interactions tested; the coding main effect at
p = 0.049 would not survive such a correction, the coding and promoter interactions are the stronger results.

### Suggested reporting

> Coding SVs carry a negative association with founder fitness (−0.91 % per carried minor allele at a garden of
> average temperature, 95 % CI −1.81 to −0.005, p = 0.049; permutation p = 0.050) that strengthens in warmer gardens (−0.12 % per °C,
> permutation p = 0.039), controlling for founder origin climate and its interaction with garden climate, a matched
> SNP coding burden, the other SV burdens, assembly route and SNP kinship. The direction holds in every leave-one-out
> and subsampled refit and in both sequencing panels; its significance at the average garden is marginal.
"""

md_methods_count = """## As run

**The fit.** `_sv_burden_pooled_models.R` with `BURDEN_MODE=count CRTAG=_minor`,
`POOL_SET=all6 INTER_SET=all BURDEN_ORIGIN=all ONESTAGE_DIR=onestage_all FINAL_OUT=final_models_pooled_all`,
`EXTRA_FIXED="obio1c + obio1c:bio1c"`, `EXTRA_RE="(0 + obio1c | garden)"`, `RE_DROP=fid`, refitted on 2026-10-10 by
the overnight chain (`_submit_overnight_minorfilter.sh`, which runs `_submit_minor_refit.sh` and the other fit
scripts with `BURDEN_MODE=count`). Outputs carry the suffix
`_x_obio1cobio1cbio1c_re0obio1cgarden_all6_refid_count_intall_minor`. Nothing is refitted in this notebook; every
number is read from the R output.

- **Burdens.** `founder_burden_event_minor.csv` (`_sv_burden_build.py`, `SV_UNIT=event COUNT=minor`) — truvari-collapsed
  SV **events** called in ≥ 90 % of founders with ≥ 2 minor-allele carriers (18,397), insertions and deletions summed
  within a context, origin class `all`; under `BURDEN_MODE=count` the R script z-scores the **carried count** across
  the 231 founders. `snp_CDS` is the minor-allele SNP coding rate. The stratified sections read the strata tables of
  `_sv_burden_strata.py` (`COUNT=minor STRATUM=freq|size`), which lowers the carrier floor to 1 for the frequency bins
  and holds it at 2 for the size bins so the singleton class cannot leak in.
- **`RE_DROP=fid`.** Pruned on the strength of an earlier unpruned rate fit, where the independent founder intercept
  was estimated at essentially zero. The count fit is not singular; the intergenic garden slope sits at 1.0 × 10⁻⁵.
- **`obio1c` vs `bio1c`.** `obio1c` is the **founder's origin** bio1, centred over the founders and *not*
  standardised (hence the rescaling in §5); `bio1c` is the **garden's** bio1, centred over the 31 gardens.
  lme4 names the interaction `bio1c:obio1c` by model-frame order; the load cell resolves the spelling.
- **Per-variant scaling.** The SD of the count, read as `sd_rate × med_called` from the arm's
  `pooled_rate_scale*_count_minor.csv` (under `BURDEN_MODE=count` the R script stores `sd_rate` = SD(count) / median
  called, so the product is the SD of the count). A display scaling only. `RE_DROP` does not change the burdens, so the
  reported fit shares the scale file of its unpruned twin; each stratified arm has its own file.
- **LRTs.** Read from the named `loglik_*.csv` files, never by globbing: this directory also holds
  `SUBSET=`, `RE_DROP=` and other `EXTRA_FIXED` runs.
- **Permutation null.** `_submit_perm_count.sh` tasks 0–99: 1,000 garden-temperature permutations of this model,
  `perm/perm_M2p_reml<suffix>_<seed>.csv`.
- **Main effects without asymptotics.** `_sv_burden_main_perm_count.py all6 20000` (`_submit_count_fixes.sh`,
  2026-10-14): Freedman-Lane permutation and residual bootstrap on the founder-mean GLS, variance components held at
  the fitted values, the garden random slopes included (their mean over gardens stays in a founder mean; without them
  the SEs were too small, 2026-10-14 fix, now within 0.6 % of the LMM's) → `perm_main_effects_all6_count_minor.csv`, `boot_main_effects_all6_count_minor.csv`
  (`perm_main_effects_minor.csv` and `boot_main_effects_minor.csv` are the rate fits').
- **Diagnostics (§§10–13).** Computed here, not in R. The response is averaged over the 31 gardens, reducing
  the mixed model to a 231-observation GLS whose main effects reproduce the LMM's to machine precision (§10
  verifies it) because `bio1c` is centred and the design is balanced. The founder table is read with `mode="count"`
  (`_burden_founder_table.py`, which checks that it reproduces the fit). Leave-one-out and delete-d refits
  *condition* on the retained founders — the covariance is re-inverted on the retained submatrix of `V`,
  not row-deleted from `V⁻¹`, which would be a different model.
- **Every fit shown** (reported model, frequency / size strata, technology panels, trims, the 24 equalised-count
  refits and the interaction permutation null) is a count fit on minor alleles, on the 2026-10-07 classification:
  RepBase-only TE classification, SVs located by their flanking bases, TE-derived genes removed from the gene models.
- **Every other specification** ever fitted — `shared` origin filter, TE dropped, no local-adaptation
  control, split insertions/deletions, single-technology panels — is indexed in
  `results/sv_adaptive/model_specs.csv` and `model_registry.csv`, each fit carrying a `spec_*.csv` with its
  literal formula, founder counts, singularity flag and git commit."""

# rate markdown -> count markdown; in count mode a cell whose source equals a key is replaced by its value
COUNT_MD = {md_title: md_title_count, md_counts: md_counts_count, md_cascade: md_cascade_count,
            md_inter: md_inter_count, md_scale: md_scale_count, md_garden: md_garden_count,
            md_freq: md_freq_count, md_size: md_size_count, md_tech: md_tech_count, md_infl: md_infl_count,
            md_trim: md_trim_count, md_lare: md_lare_count, md_tab: md_tab_count, md_read: md_read_count,
            md_methods: md_methods_count}
for _r, _c in COUNT_MD.items():
    assert _r != _c, "a count text did not change -- a rate passage no longer matches the rate text"
# printed text in code cells that is rate-specific; replaced in count mode only
COUNT_CODE = [
    ('print( "  p-values are anti-conservative. Main effects are reported as fitted -- there a Freedman-Lane")\n'
     '    print( "  permutation and a residual bootstrap (20k each) agree with Wald to three decimals.")',
     'print( "  p-values are anti-conservative. Main effects are reported as fitted (Wald p); a Freedman-Lane")\n'
     '    print( "  permutation and a residual bootstrap (20k each, section 2) agree with Wald.")'),
    ('"burden (z-scored rate) -- one panel per garden', '"burden (z-scored count) -- one panel per garden'),
    ('how many events one SD of the rate corresponds to', 'how many events one SD of the count corresponds to'),
    ('(call rate >= 90%, >= 2 carriers)', '(call rate >= 90%, >= 2 minor-allele carriers)'),
]

if __name__ == "__main__":
    cells = [
        new_markdown_cell(md_title), new_markdown_cell(definitions("frame", "unit", "pa", "region", "filter", "burden")), new_code_cell(code_setup), new_code_cell(code_load),
        new_markdown_cell(md_counts), new_code_cell(code_counts),
        new_markdown_cell(md_model),  new_code_cell(code_model),
        new_markdown_cell(md_cascade), new_code_cell(code_cascade),
        new_markdown_cell(md_inter),  new_code_cell(code_inter),
        new_markdown_cell(md_scale),  new_code_cell(code_scale),
        new_markdown_cell(md_garden), new_code_cell(code_garden),
        new_markdown_cell(md_garden2), new_code_cell(code_garden2),
        new_markdown_cell(md_pergarden), new_code_cell(code_pergarden),
        new_markdown_cell(md_freq),   new_code_cell(code_freq),
        new_markdown_cell(md_size),   new_code_cell(code_size),
        new_markdown_cell(md_tech),   new_code_cell(code_tech),
        new_markdown_cell(md_avp),    new_code_cell(code_load_diag), new_code_cell(code_avp),
        new_markdown_cell(md_infl),   new_code_cell(code_infl),
        new_markdown_cell(md_deld),   new_code_cell(code_deld),
        new_markdown_cell(md_trim),   new_code_cell(code_trim),
        new_markdown_cell(md_lare),   new_code_cell(code_lare),
        new_markdown_cell(md_tab),    new_code_cell(code_tab),
        new_markdown_cell(md_read),
        new_markdown_cell(md_methods),
    ]
    if MODE == "count":
        cells = [new_markdown_cell(md_count_note)] + [new_markdown_cell(COUNT_MD[c.source]) if c.cell_type == "markdown" and c.source in COUNT_MD else c for c in cells]
        assert sum(c.cell_type == "markdown" and c.source in COUNT_MD.values() for c in cells) == len(COUNT_MD), \
            "a rate markdown cell with a count version is missing from the notebook"
        hit = set()
        for c in cells:
            if c.cell_type != "code": continue
            if 'MODE="rate"' in c.source: c.source = c.source.replace('MODE="rate"', 'MODE="count"')
            for old, new in COUNT_CODE:
                if old in c.source: c.source = c.source.replace(old, new); hit.add(old)
        assert hit == {o for o, _ in COUNT_CODE}, "a count-mode code-text replacement no longer matches"
    build("burden_rate/sv_burden_model.ipynb" if MODE == "rate" else "sv_burden_model_count.ipynb", cells)   # rate notebooks: notebooks/burden_rate/
