#!/usr/bin/env python
"""Build+execute `sv_burden_size.ipynb`: the SIZE counterpart of `sv_burden_cargo.ipynb`. The same burden model, the same
events, founders, minor alleles and settings, with every SV described by its SIZE (< 500 / >= 500 bp) instead of its TE
content, crossed with the same five locations (POOL_SET=size10). Reads the fits only. `basic` env, compute node."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _main_fig_common import build, new_markdown_cell, new_code_cell, code_setup_burden as code_setup
from _nb_definitions import definitions
import _sv_te_common as TC                           # shared burden-fit readers

md_title = """# Size × location burden model: the cargo model with size in place of content

`sv_burden_cargo.ipynb` splits every SV by **what it carries** (TE / non-TE content) and **where it lands** (five
locations). This notebook fits the same model with the first axis replaced by **size**: every passing SV event is
**small (< 500 bp)** or **large (≥ 500 bp)**, content ignored, × the same five locations — 10 burden terms, as in the
cargo model, so the two are directly comparable (same events, founders, minor alleles, covariates, random effects,
number of parameters). Built by `_sv_burden_class_build.py size10`, fitted as `POOL_SET=size10` in
`_sv_burden_pooled_models.R`. The cargo model stays the model of record; `sv_burden_size_vs_te.ipynb` holds the
head-to-head tests (nested models, continuous TE × size, the size-conditioned label shuffle).

**Significance.** Main effects on Wald p; interactions on their likelihood-ratio test (that interaction dropped from the
ML fit, 1 df), p < 0.05, no correction. **No garden-temperature permutation null has been run for this model** (the
cargo model's showed its LRT p-values are mildly anti-conservative, null SD of z 1.0–1.2)."""

md_specific = """## What is specific to this notebook

Size is defined above (*Size and reading frame*); location is the content models' cascade (*Genomic region*).
- **Burden**: summed over the 10 terms, each founder's carried and called counts equal the model of record's
  minor-allele burden (checked in the build).
- **Sources**: classes `sv_event_classes.csv` (`_sv_event_classes.py`); burden tables `_sv_burden_class_build.py`
  (from `sv_event_carriers.npz`, `_sv_event_carriers.py`); fits `_sv_burden_pooled_models.R`; shared notebook code
  `_sv_te_common.py`."""

code_load = TC.code_fit + r"""
FS=fit("size10_loc6")                                # size x the six locations of burden model 1
LOC5=["cds","utr","intron","rte","promoter","intergenic"]; LN={"cds":"CDS","utr":"UTR","intron":"intron","rte":"reference TE","promoter":"promoter","intergenic":"intergenic"}
RAMP={"L":dict(zip(LOC5,["#1B4D3E","#2E6B50","#4E8A66","#679C78","#7FAF8A","#B8D4BC"])),"S":dict(zip(LOC5,["#1F3A5F","#35577F","#55789E","#6E8DAF","#86A3C0","#BFD0E0"]))}
CNAME={"L":"large (≥ 500 bp)","S":"small (< 500 bp)"}
CT=[f"sv_{c}{l}" for c in ("L","S") for l in LOC5]
def split_term(t):
    b=t.split(":")[0][3:]
    for c in ("L","S"):
        if b.startswith(c) and b[len(c):] in LOC5: return c,b[len(c):]
LAB=lambda t: f"{CNAME[split_term(t)[0]]} · {LN[split_term(t)[1]]}"
COL=lambda t: RAMP[split_term(t)[0]][split_term(t)[1]]
print(f"size model: ML logLik {FS['ml'].logLik:.2f}, df {int(FS['ml'].df)}, singular {bool(FS['ml'].singular)}")
print("\nevents per SD of each burden (the per-carried-event divisor):")
for t in CT: print(f"  {LAB(t):30s} {FS['SC'].loc[t[3:],'sd_rate']*FS['SC'].loc[t[3:],'med_called']:8.1f}")
"""

md_classes = """## 1 · The classes

Passing events per size class × location (the same events and locations as burden model 2), and the share of each cell that is TE
content (≥ 50% TE): how much of each size class is model 2's TE class."""

code_classes = r"""
A=pd.read_csv(f"{G}/sv_event_classes.csv"); A=A[A.passes.astype(bool)]          # one source: `_sv_event_classes.py`
# location = the catalogue's six-region `context` (burden model 1), never re-derived
A["loc"]=A.key.map(pd.read_csv(f"{G}/sv_event_catalog.csv",usecols=["key","context"]).set_index("key").context).map({"CDS":"cds","UTR":"utr","intron":"intron","TE":"rte","promoter":"promoter","intergenic":"intergenic"})
assert A["loc"].notna().all()
A["size"]=np.where(A.large,"L","S")
N_=pd.crosstab(A["size"],A["loc"]).reindex(index=["L","S"],columns=LOC5)
TEs=A.pivot_table(index="size",columns="loc",values="te",aggfunc="mean").reindex(index=["L","S"],columns=LOC5)
fig,axs=plt.subplots(1,2,figsize=(13.5,2.6),gridspec_kw=dict(wspace=0.35))
for a,M_,cm,fmt,lab in ((axs[0],N_,"Greens","{:,.0f}","passing events"),(axs[1],100*TEs,"Oranges","{:.0f}%","share that is TE content")):
    im=a.imshow(M_.to_numpy(),cmap=cm,aspect="auto")
    for i in range(2):
        for j in range(len(LOC5)): a.text(j,i,fmt.format(M_.iloc[i,j]),ha="center",va="center",fontsize=8.5,color="white" if M_.iloc[i,j]>M_.to_numpy().max()*0.6 else "0.15")
    a.set_xticks(range(len(LOC5))); a.set_xticklabels([LN[l] for l in LOC5]); a.set_yticks(range(2)); a.set_yticklabels([CNAME["L"],CNAME["S"]])
    for s_ in a.spines.values(): s_.set_visible(False)
    a.set_xlabel(lab,fontsize=8.5)
save(fig,"size_burden_classes",nb=True); plt.show()
print("passing events:"); print(N_.to_string()); print(f"\ntotal {int(N_.to_numpy().sum()):,}")
print("\nshare TE content (>= 50% TE):"); print((100*TEs).round(1).to_string())
"""

md_main = """## 2 · Effects at an average-temperature garden

Each burden's effect at a garden of average temperature, in % fitness per carried event (left) and per SD of the burden
(right), 95% CI; filled = Wald p < 0.05. The content model's ten terms are in `sv_burden_cargo.ipynb` §3."""

code_main = r"""
def forest(F,terms,title,fname):
    yy=np.arange(len(terms))[::-1]*1.0
    fig,axs=plt.subplots(1,2,figsize=(12.6,0.42*len(terms)+1.4),gridspec_kw=dict(wspace=0.55))
    for a,mode,xl in ((axs[0],"pv","% fitness per carried event  (95% CI)"),(axs[1],"sd","coefficient per SD of the burden  (95% CI)")):
        style(a); a.axvline(0,color="0.5",lw=1,ls=(0,(4,2)),zorder=0)
        for k,t in enumerate(terms):
            kf=F["k"](t) if mode=="pv" else 1.0; e,se,p=F["C"].loc[t,"estimate"]*kf,F["C"].loc[t,"se"]*kf,F["C"].loc[t,"p"]
            a.errorbar(e,yy[k],xerr=1.96*se,fmt="o",ms=6,lw=1.5,capsize=2.5,color=COL(t),markerfacecolor=COL(t) if p<0.05 else "white",zorder=3)
        a.set_yticks(yy); a.set_yticklabels([LAB(t) for t in terms],fontsize=8); a.set_xlabel(xl,fontsize=8.5)
    for k,t in enumerate(terms):
        axs[1].annotate(f"p = {F['C'].loc[t,'p']:.3g}",xy=(1.03,yy[k]),xycoords=("axes fraction","data"),ha="left",va="center",fontsize=7,color="0.35")
    axs[0].annotate(title,xy=(0,1.04),xycoords="axes fraction",fontsize=8.6,fontweight="bold",color="0.3")
    save(fig,fname,nb=True); plt.show()
forest(FS,CT,"a   size model: size x location","size_burden_main")
rows=[]
for t in CT:
    e,se=pct(FS,t); rows.append(dict(term=LAB(t),events_per_SD=round(FS["SC"].loc[t[3:],"sd_rate"]*FS["SC"].loc[t[3:],"med_called"],1),
                                    pct_per_event=e,ci_lo=e-1.96*se,ci_hi=e+1.96*se,beta_SD=FS["C"].loc[t,"estimate"],z=FS["C"].loc[t,"z"],p=FS["C"].loc[t,"p"]))
print("BURDEN EFFECTS at an average-temperature garden (size model)\n"); print(pd.DataFrame(rows).round(4).to_string(index=False))
"""

md_inter = """## 3 · How the effects change with garden temperature

Each burden's interaction with garden temperature: the change in its effect per °C, with Wald and likelihood-ratio
p-values; filled = LRT p < 0.05. The content model's interactions, with their permutation p-values, are in
`sv_burden_cargo.ipynb` §4."""

code_inter = r"""
fig,a=plt.subplots(figsize=(7.4,0.42*10+1.4)); style(a); a.axvline(0,color="0.5",lw=1,ls=(0,(4,2))); yy=np.arange(len(CT))[::-1]
for k,t in enumerate(CT):
    e,se=pct(FS,t,":bio1c"); p=FS["LRT"][t]
    a.errorbar(e,yy[k],xerr=1.96*se,fmt="o",ms=6,lw=1.5,capsize=2.5,color=COL(t),markerfacecolor=COL(t) if p<0.05 else "white")
    a.annotate(f"LRT p = {p:.2g}",xy=(1.02,yy[k]),xycoords=("axes fraction","data"),fontsize=7,color="0.35",va="center")
a.set_yticks(yy); a.set_yticklabels([LAB(t) for t in CT],fontsize=8); a.set_xlabel("change in % fitness per carried event, per °C of garden temperature (95% CI)",fontsize=8)
save(fig,"size_burden_interactions",nb=True); plt.show()
rows=[]
for t in CT:
    e,se=pct(FS,t,":bio1c"); rows.append(dict(term=LAB(t),pct_per_event_per_degC=e,se=se,beta_SD_per_degC=FS["C"].loc[f"{t}:bio1c","estimate"],
                                          z=FS["C"].loc[f"{t}:bio1c","z"],wald_p=FS["C"].loc[f"{t}:bio1c","p"],LRT_p=FS["LRT"][t]))
print("BURDEN x GARDEN TEMPERATURE (size model)\n"); print(pd.DataFrame(rows).round(4).to_string(index=False))
print(f"\nLRT p < 0.05: {[LAB(t) for t in CT if FS['LRT'][t]<0.05]}")
"""

md_contrast = """## 4 · Contrasts

Differences between coefficients of the same fit, % per carried event (or per °C), SEs from the fitted covariance, so
the correlation between the two estimates is accounted for; filled = p < 0.05.
* **Size at a fixed location**: large minus small, at each location — the size counterpart of the cargo notebook's
  TE minus non-TE contrasts.
* **Location at a fixed size**: CDS minus intergenic, within each size class."""

code_contrast = r"""
CQ=[(f"sv_L{l}",f"sv_S{l}",f"large − small, {LN[l]}") for l in LOC5]+[("sv_Lcds","sv_Lintergenic","CDS − intergenic, large"),("sv_Scds","sv_Sintergenic","CDS − intergenic, small")]
fig,axs=plt.subplots(1,2,figsize=(12.6,0.42*len(CQ)+1.4),gridspec_kw=dict(wspace=0.75)); yy=np.arange(len(CQ))[::-1]; rows=[]
for a,(suf,xl) in zip(axs,(("","difference, % fitness per carried event"),(":bio1c","difference, per °C of garden temperature"))):
    style(a); a.axvline(0,color="0.5",lw=1,ls=(0,(4,2)))
    for k,(x_,y_,q) in enumerate(CQ):
        d,se,p=diff(FS,x_,y_,suf); a.errorbar(d,yy[k],xerr=1.96*se,fmt="s",ms=6,lw=1.5,capsize=2.5,color="0.25",mfc="0.25" if p<0.05 else "white")
        a.annotate(f"p = {p:.2g}",xy=(1.02,yy[k]),xycoords=("axes fraction","data"),fontsize=7,color="0.35",va="center")
        rows.append(dict(contrast=q,quantity="main" if not suf else "x temperature",difference=d,se=se,p=p))
    a.set_yticks(yy); a.set_yticklabels([q for *_,q in CQ],fontsize=8); a.set_xlabel(xl,fontsize=8.5)
save(fig,"size_burden_contrasts",nb=True); plt.show()
print("CONTRASTS (first minus second)\n"); print(pd.DataFrame(rows).round(4).to_string(index=False))
"""

md_comp = """## 5 · Random effects

The fitted random-effect variances (kinship, garden, per-garden slopes of every burden). The comparison of this model
with the content model (AIC, nested tests) is in `sv_burden_size_vs_te.ipynb` §2."""

code_comp = r"""
VCs=pd.read_csv(f"{PA}/varcomp_M2p_reml_x_obio1cobio1cbio1c_re0obio1cgarden_size10_loc6_refid{MS}_intall{MT}.csv")
print("\nRANDOM EFFECTS (size model)"); print(VCs.to_string(index=False))
"""

# ---- COUNT text (BURDEN_MODE=count, 2026-10-10): every number from the executed count notebook's printed outputs ----
md_title_count = """# Size × location burden model: burden model 2 with size in place of content

`sv_burden_cargo_count.ipynb` (burden model 2) splits every SV by **what it carries** (TE / non-TE content) and **where it
lands** (the six locations of burden model 1). This notebook fits the same model with the first axis replaced by **size**:
every passing SV event is **small (< 500 bp)** or **large (≥ 500 bp)**, content ignored, × the same six locations, 12
burden terms, as in model 2, so the two are directly comparable (same events, founders, minor alleles, count burdens,
covariates, random effects, number of parameters). Built by `_sv_burden_class_build.py --loc6` (variant size10), fitted
as `POOL_SET=size10 LOC6=1`. Model 2 stays the model of record; `sv_burden_size_vs_te_count.ipynb` holds the head-to-head
tests (nested models, continuous TE × size, the size-conditioned label shuffle).

**Significance.** Main effects on Wald p; interactions on their likelihood-ratio test (that interaction dropped from the
ML fit, 1 df), p < 0.05, no correction. No garden-temperature permutation null has been run for this variant, so the LRT
p-values are provisional (anti-conservative; see model 2's null)."""

md_specific_count = """## What is specific to this notebook

Size is defined above (*Size and reading frame*); location is the content models' cascade (*Genomic region*).
- **Burden**: per class, the number of passing events whose minor allele the founder carries, z-scored. Summed over
  the 10 terms, each founder's carried (and called) counts equal the model of record's minor-allele burden (checked in
  the build).
- **Sources**: classes `sv_event_classes.csv` (`_sv_event_classes.py`); burden tables `_sv_burden_class_build.py`
  (from `sv_event_carriers.npz`, `_sv_event_carriers.py`); fits `_sv_burden_pooled_models.R`; shared notebook code
  `_sv_te_common.py`."""

md_inter_count = """## 3 · How the effects change with garden temperature

Each burden's interaction with garden temperature: the change in its effect per °C, with Wald and likelihood-ratio
p-values; filled = LRT p < 0.05. The content model's interactions are in `sv_burden_cargo.ipynb` §4."""

md_reading_count = """## Reading (count burdens)

- **Classes.** 18,397 passing events on the six locations of burden model 1. Large classes are mostly TE content (60.0%
  in CDS to 80.5% inside reference TEs), small ones mostly not (8.9% in CDS to 38.8% inside reference TEs): size and
  content are far from independent.
- **Average-temperature garden.** Only large · CDS differs from zero: −1.74% per carried event (95% CI −3.40 to −0.09,
  Wald p 0.039); small · CDS −0.48% (p 0.38). Every other term p ≥ 0.086 (both reference-TE terms lean positive,
  +0.64% and +0.60%, p 0.091 and 0.086).
- **Garden temperature.** LRT p < 0.05 for large · CDS (−0.18%/°C, LRT p 0.025), large · promoter (−0.063%/°C, LRT p
  0.024) and small · promoter (+0.093%/°C, LRT p 0.0001); the rest p ≥ 0.093.
- **Contrasts.** Large minus small is not significant at any location for the main effect (p ≥ 0.12); × temperature only
  in promoters (−0.16%/°C, p 0.0001). CDS minus intergenic among large SVs: −2.18% (p 0.024), × temperature −0.25%/°C
  (p 0.0078); among small SVs −0.70% (p 0.23), × temperature −0.064%/°C (p 0.30).
- **Random effects.** The large · reference TE and large · promoter garden-slope variances are 0 (singular fit), so their
  interaction LRTs are anti-conservative; no permutation null was run for this variant.

Whether size or content describes the coding cost better, with the same fits: `sv_burden_size_vs_te_count.ipynb` §2."""

if __name__ == "__main__":
    import _count_mode as CM
    nm, cells = CM.apply("sv_burden_size.ipynb", [
        new_markdown_cell(md_title), new_markdown_cell(definitions("frame", "unit", "pa", "region", "content", "sizeframe", "filter", "burden")),
        new_markdown_cell(md_specific), new_code_cell(code_setup), new_code_cell(code_load),
        new_markdown_cell(md_classes), new_code_cell(code_classes),
        new_markdown_cell(md_main), new_code_cell(code_main),
        new_markdown_cell(md_inter), new_code_cell(code_inter),
        new_markdown_cell(md_contrast), new_code_cell(code_contrast),
        new_markdown_cell(md_comp), new_code_cell(code_comp),
    ] + ([new_markdown_cell(md_reading_count)] if CM.MODE == "count" else []), "sv_burden_size.ipynb",
       text={md_title: md_title_count, md_specific: md_specific_count, md_inter: md_inter_count})
    build(nm, cells)
