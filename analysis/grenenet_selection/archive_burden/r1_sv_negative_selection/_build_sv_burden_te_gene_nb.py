#!/usr/bin/env python
"""Build+execute `burden_count/sv_burden_te_gene_count.ipynb`: burden model 3, three content groups in the six locations.

TE (at least 10% TE sequence, no gene: TE + partial TE) / carries a gene (gene, with or without TE) / other (< 10% TE, no gene),
each x CDS, UTR, intron, reference TE, promoter, intergenic (the six locations of burden model 1, catalog `context`):
18 burden terms, minor alleles counted. Inputs: `_sv_burden_class_build.py --loc6` -> founder_burden_event_gte18_minor.csv;
fits `_sv_burden_pooled_models.R` (POOL_SET=gte18) in final_models_cargo, `_submit_gte18.sh` (fits, 1,000-replicate
garden-temperature permutation null, main-effect permutation). Run with BURDEN_MODE=count (the reported build; the rate
build of the retired five-location model gte15 is archived). `basic` env.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _main_fig_common import build, new_markdown_cell, new_code_cell, code_setup_burden as code_setup
from _nb_definitions import definitions

md_title = """# Burden model 3: TE, gene and other content, each in every location

## Details of this notebook

**Question.** Is it TE sequence or gene content that matters? Burden model 2 (`sv_burden_cargo_count.ipynb`) asks whether
SVs that are mostly TE (≥ 50%) behave differently from the rest, and ignores genes. Burden model 3 separates TE sequence
from gene content. Its three groups are mutually exclusive by construction (TE sequence and no gene, a gene, neither), and
merging the eight content classes into three keeps enough events in every one of the **six** locations (the earlier
eight-class gene model could only be read genic vs non-genic):

| group | classes of `sv_event_gcargo.csv` | rule |
|---|---|---|
| **TE** | TE + partial TE | TE sequence of at least 10% of the SV (`span_te` ≥ 0.10), no gene |
| **carries a gene** | known / unannotated gene, with or without TE | a gene that is not the TE's own (Definitions) |
| **other** | simple repeat + nothing identified | less than 10% TE, no gene |

⚠ "TE" here means **at least 10% TE**, deliberately lower than model 2's ≥ 50%: partial-TE SVs (10–50% TE) join the TE
group, so "other" carries essentially no TE sequence. A gene-carrying SV is in the gene group whatever its TE content.
(The 10% floor is the project-wide "some TE" threshold, `TE_FLOOR` in `_sv_gcargo_classes.py`, since 2026-10-08;
before that partial TE meant any TE sequence, > 0.)

**Location**: the six locations of burden model 1, from the event catalogue's `context` (CDS > UTR > intron > reference TE
> promoter ≤ 1 kb > intergenic at the SV's flanking bases; Definitions). **Burden**: per founder and term, the **number**
of events whose **minor allele** the founder carries, insertions and deletions pooled, z-scored across founders.
**Model**: the covariates and random effects of burden models 1 and 2, with these 18 burdens, each with its own
garden-temperature interaction and random garden slope.

**Significance.** Main effects: Freedman-Lane permutation (20,000, `perm_main_effects_gte18_count_minor.csv`).
Interactions: 1,000 garden-temperature permutations of this model (`perm/`). p < 0.05, uncorrected.

**Thin terms.** The gene group is small (§1): a median founder carries only a few gene-carrying SVs in UTR or intron,
so those terms take a handful of distinct values and their estimates are not interpretable."""

code_load = r"""
PA=f"{G}/final_models_cargo"; MT="_minor"
MODE="rate"; MS="_count" if MODE=="count" else ""   # the reported build is count (BURDEN_MODE=count)
PS="gte18"                                          # burden model 3
SUF=f"_x_obio1cobio1cbio1c_re0obio1cgarden_{PS}_refid{MS}_intall{MT}"; SCS=f"_x_obio1cobio1cbio1c_{PS}{MS}{MT}"
LOC6=["cds","utr","intron","rte","promoter","intergenic"]; GR=["aTE","gn","oth"]
CT=[f"sv_{g}{l}" for g in GR for l in LOC6]
CN={"aTE":"TE","gn":"carries a gene","oth":"other"}
LN={"cds":"CDS","utr":"UTR","intron":"intron","rte":"reference TE","promoter":"promoter","intergenic":"intergenic"}
PAL={"aTE":["#7A2E00","#A3480F","#C96A2B","#D9834A","#E39A5C","#F2C79E"],"gn":["#1F3315","#3E5C2B","#5E7F46","#6E8C58","#7E9B6B","#B5C9A3"],
     "oth":["#3A3A3A","#5C5C5C","#7E7E7E","#919191","#A3A3A3","#C8C8C8"]}
parts=lambda t: next((g,t.split(":")[0][3+len(g):]) for g in GR if t.split(":")[0][3:].startswith(g))
LAB=lambda t: f"{CN[parts(t)[0]]} · {LN[parts(t)[1]]}"
COL=lambda t: PAL[parts(t)[0]][LOC6.index(parts(t)[1])]
CO=pd.read_csv(f"{PA}/coef_M2p_reml{SUF}.csv").set_index("term"); VV=pd.read_csv(f"{PA}/vcov_M2p_reml{SUF}.csv",index_col=0)
VC=pd.read_csv(f"{PA}/varcomp_M2p_reml{SUF}.csv")
ll=lambda n: pd.read_csv(f"{PA}/loglik_{n}{SUF}.csv").iloc[0]
LRT={t: stats.chi2.sf(2*(ll("M2p_ml").logLik-ll(f"M2p_ml_drop_{t}").logLik),1) for t in CT}
# interactions: the garden-temperature permutation null of this model; main effects: the Freedman-Lane permutation
_pf=glob.glob(f"{PA}/perm/perm_M2p_reml{SUF}_*.csv")
PERM=pd.concat([pd.read_csv(f) for f in _pf],ignore_index=True) if _pf else None
NPERM=int(PERM.seed.nunique()) if PERM is not None else 0
PP={t:((np.sum(np.abs(PERM[PERM.term==f"{t}:bio1c"].z.to_numpy())>=abs(CO.loc[f"{t}:bio1c","z"]))+1)/(NPERM+1) if NPERM else LRT[t]) for t in CT}
_mf=f"{PA}/perm_main_effects_{PS}{MS}{MT}.csv"
PM=pd.read_csv(_mf).set_index("term")["PERMUTATION p"] if os.path.exists(_mf) else CO.p
SCL=pd.read_csv(f"{PA}/pooled_rate_scale{SCS}.csv").set_index("context")
VPS={f"sv_{c}": SCL.loc[c,"sd_rate"]*SCL.loc[c,"med_called"] for c in SCL.index}
PV=lambda t: 100/VPS[t.split(":")[0]]
LLR=ll("M2p_reml")
print(f"burden model 3 ({len(CT)} terms): logLik (REML) {LLR.logLik:.3f}, df {int(LLR.df)}, singular {LLR.singular}")
print(f"interaction permutation null: {NPERM} replicates; main-effect permutation: {'yes' if os.path.exists(_mf) else 'NOT RUN (Wald p shown)'}")
print("\nper term: events per SD of the burden (the per-carried-event divisor), median minor alleles carried per founder")
for t in CT:
    c=t[3:]; print(f"  {LAB(t):30s} {VPS[t]:7.1f}   median carried {int(SCL.loc[c,'med_carried']):5d}")
"""

md_counts = """## 1 · What enters the model

Passing SV events per burden term: content group (rows) × location (columns), each cell with its total and the
insertion / deletion split; colour on a log scale. Location is the catalogue's `context`, the same for all three burden
models."""

code_counts = r"""
GROUP={"TE":"aTE","partialTE":"aTE","gene":"gn","geneTE":"gn","other":"oth"}
CTX2L={"CDS":"cds","UTR":"utr","intron":"intron","TE":"rte","promoter":"promoter","intergenic":"intergenic"}
GC_=pd.read_csv(f"{G}/sv_event_gcargo.csv"); CAT=pd.read_csv(f"{G}/sv_event_catalog.csv",usecols=["key","context","passes"])
A=GC_[GC_.passes].drop(columns="passes").merge(CAT[CAT.passes][["key","context"]],on="key",validate="1:1")
A["term"]="sv_"+A.content.map(GROUP)+A.context.map(CTX2L)
n=pd.crosstab(A.term,A.kind).reindex(CT).fillna(0).astype(int)
from matplotlib.colors import LogNorm
tot=n.sum(1); cmap=plt.get_cmap("YlOrBr"); norm=LogNorm(vmin=max(tot.min(),1),vmax=tot.max())
fig,a=plt.subplots(figsize=(11,3.3))
for r,g in enumerate(GR):
    for x,l in enumerate(LOC6):
        t=f"sv_{g}{l}"; v=int(tot[t]); tc="white" if norm(max(v,1))>0.6 else "0.15"
        a.add_patch(plt.Rectangle((x,r),1,1,facecolor=cmap(norm(max(v,1))),edgecolor="white",lw=2))
        a.text(x+0.5,r+0.42,f"{v:,}",ha="center",va="center",fontsize=10,color=tc)
        a.text(x+0.5,r+0.72,f"ins {n.loc[t,'ins']:,} · del {n.loc[t,'del']:,}",ha="center",va="center",fontsize=6.6,color=tc)
a.set_xlim(0,len(LOC6)); a.set_ylim(len(GR),0); a.set_xticks(np.arange(len(LOC6))+0.5); a.set_xticklabels([LN[l] for l in LOC6],fontsize=8.5); a.xaxis.tick_top()
a.set_yticks(np.arange(len(GR))+0.5); a.set_yticklabels([CN[g] for g in GR],fontsize=8.5)
for sp_ in a.spines.values(): sp_.set_visible(False)
a.tick_params(length=0)
cb=fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=cmap),ax=a,fraction=0.03,pad=0.02); cb.set_label("passing SV events (log scale)",fontsize=8)
save(fig,"te_gene_burden_counts",nb=True); plt.show()
t_=n.assign(total=tot); t_.index=[LAB(i) for i in t_.index]
print(t_.to_string()); print(f"\ntotal passing events: {int(n.values.sum()):,} (every passing event of the burden models)")
"""

md_main = """## 2 · The burden effects

Each burden's effect at a garden of **average temperature**, in % fitness per carried event (the minor allele), 95%
CI. Filled markers: Freedman-Lane permutation p < 0.05."""

code_main = r"""
def forest(terms,suffix,fname,xl):
    fig,a=plt.subplots(figsize=(7.8,0.40*len(terms)+1.4)); style(a); a.axvline(0,color="0.5",lw=1,ls=(0,(4,2)),zorder=0)
    yy=np.arange(len(terms))[::-1]
    for k,t in enumerate(terms):
        nm=t+suffix; e,se=CO.loc[nm,"estimate"]*PV(t),CO.loc[nm,"se"]*PV(t)
        pp=PP[t] if suffix else PM[t]
        a.errorbar(e,yy[k],xerr=1.96*se,fmt="o",ms=6,lw=1.5,capsize=2.5,color=COL(t),markerfacecolor=COL(t) if pp<0.05 else "white",zorder=3)
        a.annotate("perm p = "+f"{pp:.3g}",xy=(1.02,yy[k]),xycoords=("axes fraction","data"),fontsize=7,color="0.35",va="center")
        if (k+1)%len(LOC6)==0 and k<len(terms)-1: a.axhline(yy[k]-0.5,color="0.85",lw=0.8)
    a.set_yticks(yy); a.set_yticklabels([LAB(t) for t in terms],fontsize=8); a.set_xlabel(xl,fontsize=8.3)
    save(fig,fname,nb=True); plt.show()
forest(CT,"","te_gene_burden_main","% fitness per carried event at an average-temperature garden  (95% CI)")
rows=[dict(term=LAB(t),events_per_SD=round(VPS[t],1),pct_per_event=CO.loc[t,"estimate"]*PV(t),
           ci_lo=(CO.loc[t,"estimate"]-1.96*CO.loc[t,"se"])*PV(t),ci_hi=(CO.loc[t,"estimate"]+1.96*CO.loc[t,"se"])*PV(t),
           wald_p=CO.loc[t,"p"],perm_p=PM[t]) for t in CT]
print("BURDEN EFFECTS at an average-temperature garden\n"); print(pd.DataFrame(rows).round(4).to_string(index=False))
print(f"\nSNP coding burden (minor alleles): beta {CO.loc['snp_CDS','estimate']:+.3f} per SD, perm p = {PM['snp_CDS']:.3g}")
"""

md_inter = """## 3 · How the effects change with garden temperature

Each burden's interaction with garden temperature, in % per carried event per °C, judged on this model's own
permutation null: 1,000 refits with the garden temperatures shuffled among gardens (`_submit_gte18.sh`). Wald and
likelihood-ratio p (that one interaction dropped from the ML fit, 1 df) are printed alongside; the null SD of z shows by
how much they are anti-conservative. Filled: permutation p < 0.05."""

code_inter = r"""
forest(CT,":bio1c","te_gene_burden_interactions","change in % fitness per carried event, per °C of garden temperature (95% CI)")
rows=[dict(term=LAB(t),pct_per_event_per_degC=CO.loc[f"{t}:bio1c","estimate"]*PV(t),wald_p=CO.loc[f"{t}:bio1c","p"],LRT_p=LRT[t],perm_p=PP[t],
           null_SD_z=(PERM[PERM.term==f"{t}:bio1c"].z.std(ddof=1) if NPERM else np.nan)) for t in CT]
print(f"BURDEN x GARDEN TEMPERATURE (permutation null: {NPERM} replicates)\n"); print(pd.DataFrame(rows).round(4).to_string(index=False))
"""

md_contrast = """## 4 · Within coding sequence: does content matter?

Contrasts between the three coding terms of the **same fit**, on the per-carried-event scale, with SEs from the fitted
covariance matrix, so the correlation between estimates is accounted for. Main effect (average-temperature garden) and
temperature interaction (Wald; the interaction contrasts inherit the anti-conservative SEs of §3)."""

code_contrast = r"""
def contrast(a_,b_,suffix=""):
    ka,kb=PV(a_),PV(b_); ta,tb=a_+suffix,b_+suffix
    d=CO.loc[ta,"estimate"]*ka-CO.loc[tb,"estimate"]*kb
    v=VV.loc[ta,ta]*ka**2+VV.loc[tb,tb]*kb**2-2*VV.loc[ta,tb]*ka*kb; se=np.sqrt(v)
    return d,se,2*stats.norm.sf(abs(d/se))
rows=[]
for a_,b_ in (("sv_aTEcds","sv_othcds"),("sv_gncds","sv_othcds"),("sv_aTEcds","sv_gncds")):
    for suf,q in (("","main (% per event)"),(":bio1c","x temperature (% per event per °C)")):
        d,se,p=contrast(a_,b_,suf); rows.append(dict(contrast=f"{LAB(a_)} − {LAB(b_)}",quantity=q,difference=d,se=se,p=p))
print("CODING CONTRASTS (first minus second)\n"); print(pd.DataFrame(rows).round(4).to_string(index=False))
"""

md_vc = """## 5 · Variance components

Random-effect variances of the REML fit. Garden slopes at (or near) zero sit at the variance boundary, which is what
makes the fit singular."""

code_vc = r"""
print(VC[["grp","var1","vcov"]].to_string(index=False)); print(f"\nsingular: {LLR.singular}")
"""

md_cmp = """## 6 · Against burden model 2

The same coding question in burden model 2 (`sv_burden_cargo_count.ipynb`: TE = ≥ 50% TE vs everything else, the same
six locations), and model fit: both are ML fits on the same rows and response, so AIC compares directly."""

code_cmp = r"""
S2=f"_x_obio1cobio1cbio1c_re0obio1cgarden_cargo12t_refid{MS}_intall{MT}"
C2=pd.read_csv(f"{PA}/coef_M2p_reml{S2}.csv").set_index("term"); SC2=pd.read_csv(f"{PA}/pooled_rate_scale_x_obio1cobio1cbio1c_cargo12t{MS}{MT}.csv").set_index("context")
k2=lambda c: 100/(SC2.loc[c,"sd_rate"]*SC2.loc[c,"med_called"])
PM2=pd.read_csv(f"{PA}/perm_main_effects_cargo12t{MS}{MT}.csv").set_index("term")["PERMUTATION p"]
_p2=pd.concat([pd.read_csv(f) for f in glob.glob(f"{PA}/perm/perm_M2p_reml{S2}_*.csv")],ignore_index=True)
pp2=lambda t: (np.sum(np.abs(_p2[_p2.term==f"{t}:bio1c"].z.to_numpy())>=abs(C2.loc[f"{t}:bio1c","z"]))+1)/(_p2.seed.nunique()+1)
l2=lambda n: pd.read_csv(f"{PA}/loglik_{n}{S2}.csv").iloc[0]
print("coding terms, % fitness per carried event (perm p) and x temperature (perm p):\n")
for lab,co,t,k,pm,px in (("model 2: TE (>= 50%) · CDS",C2,"sv_TEcds",k2("TEcds"),PM2["sv_TEcds"],pp2("sv_TEcds")),
                         ("model 2: non-TE · CDS",C2,"sv_nTEcds",k2("nTEcds"),PM2["sv_nTEcds"],pp2("sv_nTEcds")),
                         ("model 3: TE (any) · CDS",CO,"sv_aTEcds",PV("sv_aTEcds"),PM["sv_aTEcds"],PP["sv_aTEcds"]),
                         ("model 3: carries a gene · CDS",CO,"sv_gncds",PV("sv_gncds"),PM["sv_gncds"],PP["sv_gncds"]),
                         ("model 3: other · CDS",CO,"sv_othcds",PV("sv_othcds"),PM["sv_othcds"],PP["sv_othcds"])):
    print(f"  {lab:34s} {co.loc[t,'estimate']*k:+.2f}% (p {pm:.3g})   x temp {co.loc[t+':bio1c','estimate']*k:+.3f}%/°C (p {px:.3g})")
a=ll("M2p_ml"); b=l2("M2p_ml")
print(f"\nML fit: model 3 logLik {a.logLik:.2f} (df {int(a.df)}, AIC {2*a.df-2*a.logLik:.1f}); "
      f"model 2 logLik {b.logLik:.2f} (df {int(b.df)}, AIC {2*b.df-2*b.logLik:.1f}); dAIC {(2*a.df-2*a.logLik)-(2*b.df-2*b.logLik):+.1f}")
"""

md_read_count = """## 7 · Reading it

Burden model 3: count burdens (minor alleles carried), 18,397 passing events, the six locations of burden model 1. Main
effects: Freedman-Lane permutation p (20,000); interactions: garden-temperature permutation p (1,000). p < 0.05,
uncorrected.

**TE content in coding sequence carries the cost, as in burden model 2.** With "TE" widened to at least 10% TE sequence
(no gene), TE · CDS
costs −2.75% per carried event at an average-temperature garden (95% CI −4.84 to −0.67, permutation p = 0.0096), and the
cost grows with garden temperature (−0.31% per event per °C, permutation p = 0.021). Model 2's TE (≥ 50%) · CDS term is
−2.60% (p = 0.016), −0.43% per °C (p = 0.003) (§6). Other coding SVs are null (other · CDS −0.81%, p = 0.17; × temperature
p = 0.20).

**Content within CDS (§4).** TE coding SVs differ from gene-carrying ones in their main effect (−4.74 percentage points,
p = 0.021). Not significant: TE vs other (main p = 0.11, interaction p = 0.14), gene-carrying vs other (main p = 0.13,
interaction p = 0.34), TE vs gene-carrying interaction (p = 0.092). Wald tests on the fitted covariance.

**No gene-carrying term has a main effect** (all p ≥ 0.085; gene · CDS +1.98%, p = 0.25). Three gene terms have positive
temperature interactions, opposite in sign to TE · CDS: gene · intergenic (+0.77% per °C, permutation p = 0.007), gene ·
reference TE (+0.82% per °C, p = 0.023) and gene · intron (+0.69% per °C, p = 0.023). These are the thinnest terms (36–155
events; 1.2–3.5 events per SD of the burden, a median founder carrying 1–8), so they rest on very few events and are not
interpretable on their own. Other interactions below 0.05: other · promoter (+0.10% per °C, p = 0.009); TE · UTR is
borderline (−0.24% per °C, p = 0.060). TE content inside reference TEs and in intergenic sequence leans positive
(+0.61%, p = 0.033; +0.67%, p = 0.029), as in model 2.

**Fit.** Model 3's ML log-likelihood is −10,942.47 (63 df) against −11,022.04 (45 df) for model 2: ΔAIC = −123.1 in its
favour. Which terms carry the gain is not tested (a drop-one comparison of the gene terms would say).

**Caveats.** The gene group is thin; the fit is singular (§5); the SNP coding burden is −0.25 per SD (p = 0.14)."""

md_methods = """## As run

- **Classes**: `sv_event_gcargo.csv` (`_sv_gcargo_classes.py`), grouped TE + partial TE / gene + gene with TE / simple
  repeat + nothing identified, carried in `sv_event_classes.csv` (`content`). Location: the event catalogue's `context`
  (burden model 1's six locations).
- **Burdens**: `_sv_burden_class_build.py --loc6` (variant gte15 on six locations) → `founder_burden_event_gte18_minor.csv`,
  from the master inputs (`sv_event_carriers.npz`, `sv_event_classes.csv`, `sv_event_catalog.csv`); per founder the 18
  terms add up exactly to burden model 2's burdens (checked in the build).
- **Model**: `_sv_burden_pooled_models.R` with POOL_SET=gte18, BURDEN_FILE=founder_burden_event_gte18_minor.csv,
  CRTAG=_minor, BURDEN_ORIGIN=all, BURDEN_MODE=count, EXTRA_FIXED="obio1c + obio1c:bio1c", EXTRA_RE="(0 + obio1c |
  garden)", RE_DROP=fid, INTER_SET=all; 21 fits (M1p REML, M2p REML, M2p ML, 18 drop-one ML fits) in
  `final_models_cargo/`, tagged `_count`, by `_submit_gte18.sh`, which also runs the 1,000-replicate garden-temperature
  permutation null (`perm/`) and the main-effect Freedman-Lane permutation (`_sv_burden_main_perm_count.py gte18`).
- This notebook: `BURDEN_MODE=count python _build_sv_burden_te_gene_nb.py`."""

if __name__ == "__main__":
    import _count_mode as CM
    nm, cells = CM.apply("sv_burden_te_gene.ipynb", [
        new_markdown_cell(md_title), new_markdown_cell(definitions("frame", "unit", "pa", "region", "content", "filter", "burden")),
        new_code_cell(code_setup), new_code_cell(code_load),
        new_markdown_cell(md_counts), new_code_cell(code_counts),
        new_markdown_cell(md_main), new_code_cell(code_main),
        new_markdown_cell(md_inter), new_code_cell(code_inter),
        new_markdown_cell(md_contrast), new_code_cell(code_contrast),
        new_markdown_cell(md_vc), new_code_cell(code_vc),
        new_markdown_cell(md_cmp), new_code_cell(code_cmp),
        new_markdown_cell(md_read_count), new_markdown_cell(md_methods),
    ], "sv_burden_te_gene.ipynb", text={md_title: md_title})
    build(nm, cells)
