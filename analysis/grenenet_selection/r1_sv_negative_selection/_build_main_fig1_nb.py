#!/usr/bin/env python
"""Build+execute `notebooks/panel_description/sv_main_fig1{VSUF}.ipynb` (purifying selection in the founders) and the
paper figure `notebooks/paper_figures/sfs_per_region/sfs_per_region.{pdf,png}`. Shared setup/data code in
`_main_fig_common.py`. `basic` env, compute node, ~10 min.

Panel version from KMATE_PANEL (lib.py): every table is read from the panel's SV layer lib.SV_ADAPTIVE
(results/sv_adaptive{VSUF}/: sv_event_catalog.csv, sv_event_catalog_p_poolaf.npy, sv_event_gcargo.csv,
sv_event_classes.csv, classic_sfs.npz, classic_sfs_cr50.npz), the genomic length share of each context from the
panel-independent lib.SV_ADAPTIVE_SHARED/context_genome_share.csv (`_context_genome_share.py`, TAIR10 only). Working
plots go to notebooks/plots{VSUF}/. The paper figure goes to notebooks/paper_figures/ only under PAPER_PANEL (arch3v2,
the paper's panel since 2026-10-22); under another panel it goes to notebooks/plots{VSUF}/paper_figures/, so a rerun
cannot overwrite the paper's files.

Usage: KMATE_PANEL=arch3v2 python r1_sv_negative_selection/_build_main_fig1_nb.py
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
import lib                                                                   # noqa: E402  (KMATE_PANEL guard)
from _main_fig_common import code_setup, code_grenenet, build, new_markdown_cell, new_code_cell   # noqa: E402

PAPER_PANEL = "arch3v2"                     # the panel whose figures go to notebooks/paper_figures/
lib.check_version_dir(lib.SV_ADAPTIVE, "SV layer")
NBPLOTS = f"{lib.GEA}/notebooks/plots{lib.VSUF}"
lib.check_version_dir(NBPLOTS, "notebook plots")
code_setup = code_setup + (f"NBPLOTS={NBPLOTS!r}   # this notebook's working plots (written by _build_main_fig1_nb.py)\n"
                           f"PAPER_PANEL={PAPER_PANEL!r}   # paper_figures/ is written only from this panel\n"
                           "os.makedirs(NBPLOTS,exist_ok=True)\n"
                           "print(f'panel {PANEL}; SV layer {G}; working plots {NBPLOTS}')\n")

md_title = """# Selection on structural variants — Figure 1: purifying selection on SVs in the founders

Condensed from `sv_selection_key_results.ipynb` (full per-context panels, tables and robustness there); Figures 1–3 are built separately (`_build_main_fig{1,2,3}_nb.py`), shared code in `_main_fig_common.py`.

**Unit and pooling.** The SV **event** (the panel version's records of a pangenome bubble merged with `truvari collapse`
defaults; the panel, arch3 or arch3v2, is printed by the setup cell). An SV is a presence/absence polymorphism of a segment; "insertion" and "deletion" only record which
allele Col-0 carries. So insertions and deletions are **pooled** into one SV class per genomic context, and every
frequency is the **minor-allele** frequency (folded; whichever of presence / absence is rarer among the called
founders), never the frequency of the non-Col-0 allele. No allele is called ancestral or derived.

**Sources** (the master tables every SV analysis reads): `sv_event_catalog.csv` (events, context, carriers of the
non-Col-0 allele and called founders, from which the presence allele and the folded frequency follow),
`sv_event_gcargo.csv` (what each event carries, `cls` / `cls5`; `_sv_gcargo_classes.py`). SNPs come from
`classic_sfs.npz` (`_sv_classic_sfs.py`), the only per-SNP source; its SV arrays are not used, only checked
against the event files.

**Filters.** Called in ≥ 90% of the 231 founders throughout. Spectra (a, b, S1, S2): every segregating variant,
singletons included. Density (c) and the reading-frame check: ≥ 2 carriers of the minor allele, the same rule for
SNPs, SVs and the burden model. Context, located at the catalogue's two flanking bases next to the SV's variable
segment (anchor base trimmed, `_sv_sfs_context.flanks`), first match wins: CDS > UTR > intron > reference TE > promoter (≤ 1 kb upstream) > intergenic; TE-derived TAIR10 genes are not
genes (`_nb_definitions.py`).

**Colours.** Pooled SVs in the purple ramp of the burden-model notebooks (`PAL2`, `sv_burden_model.ipynb`), SNPs
grey; darkest at CDS, lightest at intergenic, following the context order above (TE interpolated between intron and
promoter). The three reference-SNP lines are kept visually distinct from the class colours and from each other:
synonymous SNPs (light grey, dashed), nonsynonymous SNPs (black, solid, coding sequence only), SNPs of the context
(slate blue, dotted)."""

md_fig1 = """## Figure 1 — Purifying selection on SVs in the founders

**(a)** Folded site-frequency spectra as cumulative distributions of minor-allele frequency, for SVs (insertions and
deletions pooled) in coding sequence (left) and in introns (right), against the genome-wide neutral reference
(synonymous SNPs, dashed grey) that anchors every panel of this figure and the supplement. The **coding-sequence**
panel adds the known-selected comparator (nonsynonymous SNPs, black), a category that only exists in coding
sequence, so it is not drawn elsewhere. The **intron** panel instead adds SNPs of that same context (dotted), the
local reference: does the SV class sit further from neutral than the context's own SNPs do? A curve above the
neutral one = a class shifted towards rare variants, the footprint of purifying selection. Two-sample
Kolmogorov–Smirnov *D* against synonymous SNPs in each panel.
**(b)** Tajima's *D* per genomic context: SVs against SNPs of the same context (95% bootstrap CI); more negative =
shifted towards rare variants. Because Tajima's *D* depends on how many founders a variant is called in (complete
calls select simple pangenome bubbles, which are enriched for rare variants), the SNP reference (grey, shaded by
context) is drawn to the SVs' own distribution of called founders. The synonymous / nonsynonymous anchor for the
size of a selective shift is in (a).
**(c)** Where SVs are found: share of SVs in each context divided by the context's share of genomic length
(1 = uniform placement), against SNPs. Variants with minor-allele count ≥ 2. Point colour in (b)–(c) is the same
context shade as (a) and the supplement; context is also given by row position, so colour is a redundant encoding.

*Statistics.* Folded MAF per variant = min(c/k, 1 − c/k), c founders carrying one allele among k called (for an SV,
c = carriers of the non-Col-0 allele, `sv_event_catalog.csv`; folding makes the choice of allele irrelevant);
k ≥ 208 of 231, 1 ≤ c ≤ k − 1, singletons included. Tajima's *D* per class from the variants' allele counts
(Tajima 1989; identical to scikit-allel on complete data; missing calls handled per site), bootstrap CI over
variants; SNP references in (b) drawn to the SV class's call-rate distribution (up to 50 SNPs per event with exactly
the same number of called founders); synonymous / nonsynonymous calls from the reference codon and the codon
carrying the ALT base (representative gene model), from the one coding-site annotation `_coding_sites.py`, where a
base in the CDS of two genes is left out."""

code_fig1 = r"""
def ecdf(a,v,**k):
    v=np.sort(v); return a.step(np.r_[v[0],v],np.r_[0,np.arange(1,v.size+1)/v.size],where="post",**k)
# local overrides of the shared _main_fig_common helpers, for this figure only: panel letters without
# bold (a touch larger to still stand out) and a save() helper that writes into notebooks/plots{VSUF}/ (NBPLOTS,
# set by the setup cell), not results/sv_adaptive{VSUF}/plots/ as elsewhere in r1_sv_negative_selection
def panel(a,letter,x=-0.12,y=1.04): a.annotate(letter,xy=(x,y),xycoords="axes fraction",fontsize=13)
def save(fig,name): fig.savefig(f"{NBPLOTS}/{name}.png",dpi=200,bbox_inches="tight"); fig.savefig(f"{NBPLOTS}/{name}.pdf",bbox_inches="tight")
# --- SV events, insertions and deletions pooled, from the catalogue: context, and c = founders with the segment (the
# presence allele: an insertion's non-Col-0 allele, a deletion's Col-0 allele) among k called founders; the folded
# frequency min(c/k,1-c/k) is the minor-allele frequency, the same whichever allele is counted. Registered in CS as sv_{context} so maf(),
# tajD() and the call-rate matching read them exactly like the SNP classes.
MIN_MAC,CALL_MIN,SUF=1,0.9,""     # minimum minor-allele count, founder call-rate floor, plot-file suffix (the checks below change them)
if "CS_BY" not in globals(): CS_BY={}                                                   # classic_sfs*.npz as read, kept for re-runs
if CALL_MIN not in CS_BY:                                                               # one file per call-rate floor (_sv_classic_sfs.py)
    CS_BY[CALL_MIN]=dict(np.load(f"{G}/classic_sfs{'' if CALL_MIN==0.9 else f'_cr{int(round(CALL_MIN*100))}'}.npz"))
V=D[["key","kind","context","size_bp","n_called","n_carriers","cls5"]].copy()
V["presence_n"]=np.where(V.kind=="ins",V.n_carriers,V.n_called-V.n_carriers)          # founders with the segment
V["mac"]=np.minimum(V.presence_n,V.n_called-V.presence_n)                              # minor-allele count
V["minor_allele"]=np.where(V.presence_n<=V.n_called-V.presence_n,"presence","absence")  # ties: presence
SP=V[(V.n_called>=CALL_MIN*231)&(V.mac>=1)].copy()                                    # spectra: called >= CALL_MIN, segregating
CS=dict(CS_BY[CALL_MIN])
for x in CTX:
    d=SP[SP.context==x]; CS[f"sv_{x}_c"]=d.presence_n.to_numpy(np.int64); CS[f"sv_{x}_k"]=d.n_called.to_numpy(np.int64)
    old=np.sort(np.r_[maf(f"ins_{x}"),maf(f"del_{x}")])                                  # cross-check: classic_sfs.npz's own SV arrays
    assert old.size==len(d) and np.allclose(old,np.sort(maf(f"sv_{x}"))), f"event files and classic_sfs.npz disagree ({x})"
if MIN_MAC>1:                     # drop variants whose minor allele is carried by fewer founders, SNP and SV classes alike
    for n_ in [k_[:-2] for k_ in CS if k_.endswith("_c")]:
        keep=np.minimum(CS[f"{n_}_c"],CS[f"{n_}_k"]-CS[f"{n_}_c"])>=MIN_MAC; CS[f"{n_}_c"]=CS[f"{n_}_c"][keep]; CS[f"{n_}_k"]=CS[f"{n_}_k"][keep]
    SP=SP[SP.mac>=MIN_MAC]
    print(f"spectra restricted to minor-allele count >= {MIN_MAC} (SNPs and SVs alike): {len(SP):,} SV events")
if CALL_MIN!=0.9: print(f"call-rate floor {CALL_MIN:.0%} of founders (SNPs and SVs alike): {len(SP):,} SV events")
EV=SP[SP.mac>=2]                                                                         # density and frame: minor-allele count >= 2
REF=maf("snp_syn")                                                                       # neutral anchor, after any filter above
# --- palette: pooled SVs in the purple ramp of the burden-model notebooks (PAL2), darkest at CDS, lightest at
# intergenic; TE interpolated between intron and promoter. SNPs grey in the same order.
SVPAL={"sv_CDS":"#4A3B6B","sv_UTR":"#5A4A7E","sv_intron":"#6B5A8E","sv_TE":"#7E6F9E","sv_promoter":"#9084AE","sv_intergenic":"#C6BCD8",
       "snp_CDS":"0.25","snp_UTR":"0.30","snp_intron":"0.35","snp_TE":"0.40","snp_promoter":"0.45","snp_intergenic":"0.65"}
SNPCTX="#5B7A99"                                     # slate blue: "SNPs of the context" line, kept distinct from the SVPAL greys
fig=plt.figure(figsize=(17,4.6)); gs_=fig.add_gridspec(1,3,width_ratios=[2.2,1.05,1],wspace=0.38)
GSH=pd.read_csv(f"{G_SHARED}/context_genome_share.csv").set_index("context").share.reindex(CTX).to_numpy()
# density counts, the same rule for both: called >= CALL_MIN (classic_sfs*.npz holds only those) and minor-allele count >= 2
nsv=EV.context.value_counts().reindex(CTX).fillna(0).to_numpy()
nsn=np.array([int((np.minimum(CS[f"snp_{x}_c"],CS[f"snp_{x}_k"]-CS[f"snp_{x}_c"])>=2).sum()) for x in CTX])
TD={name:tajD_ci(name) for name in ["snp_syn","snp_nonsyn","snp_4fold","snp_0fold"]+[f"{k}_{x}" for k in ("snp","sv") for x in CTX]}
order=["TE","intergenic","promoter","intron","UTR","CDS"]                 # same fixed order in (b) and (c): CDS at the bottom
OFF={"sv":0.14,"snp":-0.14}; SF=[]
# (a) folded SFS as cumulative distributions, coding sequence and introns apart. nonsynonymous SNPs only exist as a
# category in coding sequence, so that line is drawn there only; the intron panel gets the context's SNPs instead.
# Legend labels name each line's ROLE: neutral anchor = light grey dashed; coding-only comparator = black solid;
# local reference = slate dotted; SVs = the context-shaded SVPAL colour.
gsa=gs_[0,0].subgridspec(1,2,wspace=0.06); a1=fig.add_subplot(gsa[0,0]); a2=fig.add_subplot(gsa[0,1],sharey=a1)
for a,x,ttl in ((a1,"CDS","coding sequence"),(a2,"intron","introns")):
    style(a)
    LINES=[("snp_syn","synonymous SNPs (neutral anchor)","0.55","--",1.5)]
    LINES.append(("snp_nonsyn","nonsynonymous SNPs","0.15","-",1.5) if x=="CDS" else (f"snp_{x}","SNPs of the context",SNPCTX,":",1.8))
    LINES.append((f"sv_{x}","SVs",SVPAL[f"sv_{x}"],"-",2.2))
    for name,lab,col,ls,lw in LINES:
        v=maf(name); ks=stats.ks_2samp(v,REF)
        lab_full=lab if name=="snp_syn" else f"{lab}: D = {ks.statistic:.2f}  (n = {v.size:,})"
        ecdf(a,v,color=col,ls=ls,lw=lw,label=lab_full)
        SF.append(dict(context=x,cls=lab,n=v.size,maf_lt1=(v<0.01).mean(),maf_lt5=(v<0.05).mean(),maf_lt10=(v<0.10).mean(),KS_D=ks.statistic,KS_p=ks.pvalue))
    a.set_xlim(0,0.5); a.set_ylim(0,1.01); a.set_xlabel("minor-allele frequency"); a.set_xticks([0,0.1,0.2,0.3,0.4]+([0.5] if x=="intron" else []))
    a.annotate(ttl,xy=(0.04,0.97),xycoords="axes fraction",ha="left",va="top",fontsize=8.5,fontweight="bold")
    a.legend(loc="lower right",fontsize=6.6,frameon=True,framealpha=0.85,edgecolor="none",handlelength=1.7,labelspacing=0.35,borderaxespad=0.5)
a1.set_ylabel("cumulative proportion of variants"); a2.tick_params(labelleft=False); panel(a1,"a")
# (b) Tajima's D per context: SVs against SNPs of the same context drawn to the SVs' call-rate distribution
a=fig.add_subplot(gs_[0,1]); style(a,axis="x"); panel(a,"b"); DD_={}; TM={}
for i,x in enumerate(order):
    v_=TD[f"sv_{x}"]; m_=tajD_matched(f"snp_{x}",f"sv_{x}"); TM[x]=m_; DD_[x]=(v_[0]-m_[0],v_[1]-m_[0],v_[2]-m_[0])
    a.errorbar(m_[0],i+OFF["snp"],xerr=[[m_[0]-m_[1]],[m_[2]-m_[0]]],fmt="o",color=SVPAL[f"snp_{x}"],ms=5.5,capsize=2,zorder=4)
    a.errorbar(v_[0],i+OFF["sv"],xerr=[[v_[0]-v_[1]],[v_[2]-v_[0]]],fmt="o",color=SVPAL[f"sv_{x}"],ms=5.5,capsize=2,zorder=3)
    if i<len(order)-1: a.axhline(i+0.5,color="0.92",lw=0.8)
a.set_yticks(range(len(order))); a.set_yticklabels(order); a.set_ylim(-0.6,len(order)-0.4)
a.set_xlabel("Tajima's D  (95% bootstrap CI)",fontsize=7.5)
gap=TD["snp_nonsyn"][0]-TD["snp_syn"][0]
# (c) where they are found: share in context / share of genomic length; same context-shaded colours as (a)-(b)
a=fig.add_subplot(gs_[0,2]); style(a,axis="x"); panel(a,"c"); a.axvline(1,color="0.35",lw=1,ls="--")
sh=nsv/nsv.sum(); rk=sh/GSH; ssh=nsn/nsn.sum(); rs=ssh/GSH
for j,x in enumerate(order):
    i=CTX.index(x)
    a.errorbar(rk[i],j+OFF["sv"],xerr=1.96*np.sqrt(sh[i]*(1-sh[i])/nsv.sum())/GSH[i],fmt="o",color=SVPAL[f"sv_{x}"],ms=5.5,capsize=2,zorder=3)
    a.errorbar(rs[i],j+OFF["snp"],xerr=1.96*np.sqrt(ssh[i]*(1-ssh[i])/nsn.sum())/GSH[i],fmt="o",color=SVPAL[f"snp_{x}"],ms=5.5,capsize=2,zorder=4)
    if j<5: a.axhline(j+0.5,color="0.92",lw=0.8)
a.set_xscale("log",base=2); a.set_xticks([0.125,0.25,0.5,1,2,4]); a.set_xticklabels(["⅛","¼","½","1","2","4"]); a.set_xlim(0.11,4.6)
a.set_yticks(range(6)); a.set_yticklabels(order); a.set_ylim(-0.6,5.8); a.set_xlabel("density vs genomic length",fontsize=7.5)
LEG=[("SVs, insertions and deletions pooled",SVPAL["sv_CDS"]),("SNPs of the context (b: call-rate matched to the SVs)",SVPAL["snp_CDS"])]
h_=[a1.plot([],[],"o",color=c,ms=6)[0] for _,c in LEG]; l_=[lab for lab,_ in LEG]
fig.legend(h_,l_,frameon=False,fontsize=7,loc="lower center",bbox_to_anchor=(0.5,-0.06),ncol=2,columnspacing=1.3,handlelength=1.5)
save(fig,f"main_fig1{SUF}"); plt.show()
print(f"SV events per context (called >= {CALL_MIN:.0%}, segregating; insertions and deletions pooled), and the minor allele")
print(pd.crosstab(SP.context,[SP.kind]).reindex(CTX).assign(SVs=lambda t:t.sum(1),
      pct_minor_is_presence=SP.groupby("context").minor_allele.apply(lambda s:100*(s=="presence").mean()).reindex(CTX).round(1)).to_string())
print("\nFigure 1a  cumulative spectra; KS vs synonymous SNPs:"); print(pd.DataFrame(SF).drop_duplicates(["context","cls"]).round(3).to_string(index=False))
print("\nneutral reference check — synonymous / nonsynonymous vs the stricter 4-fold / 0-fold sites:")
print(pd.DataFrame([dict(cls=n_,n=maf(n_).size,maf_lt5=(maf(n_)<0.05).mean(),TajD=TD[n_][0]) for n_ in ("snp_syn","snp_4fold","snp_nonsyn","snp_0fold")]).round(3).to_string(index=False))
print("\nFigure 1b  Tajima's D [95% CI]:"); print(pd.DataFrame({k_:dict(D=v[0],lo=v[1],hi=v[2]) for k_,v in TD.items()}).T.round(2).to_string())
print(f"\nFigure 1b  Tajima's D: SVs, SNPs of the context (all), SNPs call-rate matched to the SVs, the shift matching alone makes "
      f"(matched - all), and SVs minus matched SNPs [95% CI]; for scale, nonsynonymous - synonymous SNPs = {gap:+.2f}")
print(pd.DataFrame({x:dict(D_SVs=TD[f"sv_{x}"][0],D_snps_all=TD[f"snp_{x}"][0],D_snps_matched=TM[x][0],callability_shift=TM[x][0]-TD[f"snp_{x}"][0],
                           dD_matched=v[0],lo=v[1],hi=v[2]) for x,v in DD_.items()}).T.round(2).to_string())
print("\nFigure 1c  share / genomic share (minor-allele count >= 2):")
print(pd.DataFrame(dict(genome=GSH,SNPs=rs,SVs=rk,n_SNPs=nsn,n_SVs=nsv.astype(int)),index=CTX).round(2).to_string())
# reading frame (not drawn): share of events whose length is a multiple of 3 (1/3 expected outside coding sequence)
C=EV[EV.context=="CDS"]; rows=[]
for lab,d in (("CDS SVs, carrying a gene",C[C.cls5=="carries a gene"]),("CDS SVs, TE",C[C.cls5=="TE"]),("all CDS SVs",C),
              ("SVs, other contexts",EV[EV.context!="CDS"])):
    x_=int((d.size_bp%3==0).sum()); n=len(d); ci=stats.binomtest(x_,n,1/3).proportion_ci(); rows.append(dict(group=lab,n=n,in_frame=x_/n,lo=ci.low,hi=ci.high))
print("\nreading frame (not drawn; minor-allele count >= 2):"); print(pd.DataFrame(rows).round(3).to_string(index=False))
# robustness: spectra without singletons (minor-allele count >= 2), the synonymous reference filtered the same way
rows=[]
for mm in (1,2):
    cs_,ks_=CS["snp_syn_c"],CS["snp_syn_k"]; ref=maf("snp_syn")[np.minimum(cs_,ks_-cs_)>=mm]
    for n_ in ["snp_syn","snp_nonsyn"]+[f"sv_{x}" for x in CTX]:
        c_,k_=CS[f"{n_}_c"],CS[f"{n_}_k"]; v=maf(n_)[np.minimum(c_,k_-c_)>=mm]
        rows.append(dict(min_minor_count=mm,cls=n_,n=v.size,maf_lt5=(v<0.05).mean(),KS_D=stats.ks_2samp(v,ref).statistic))
print("\nrobustness — with singletons (1) and without (minor-allele count >= 2): share MAF < 5%, KS D vs synonymous SNPs")
print(pd.DataFrame(rows).pivot(index="cls",columns="min_minor_count",values=["n","maf_lt5","KS_D"])
      .reindex(["snp_syn","snp_nonsyn"]+[f"sv_{x}" for x in CTX]).round(3).to_string())
"""

md_fig1alt = """### Figure 1a — two ways to draw the same spectra (pick one)

Same data and classes in every row: insertions (orange) and deletions (green) against SNPs at 4-fold
(neutral, grey) and 0-fold (nonsynonymous, black) sites; coding sequence left, introns right.
**Top:** histograms of minor-allele frequency (bins of 0.02), as in Figure 1a now. **Middle:**
cumulative distribution of minor-allele frequency (no binning; the Kolmogorov–Smirnov *D* in the legend
is the largest vertical gap between a line and the 4-fold line). **Bottom:** the same cumulative
lines with frequency on a log axis, which spreads out the rare end where the classes differ."""

code_fig1alt = r"""
fig,ax=plt.subplots(3,2,figsize=(12,11),sharey="row")
def ecdf(a,v,**k):
    v=np.sort(v); return a.step(np.r_[v[0],v],np.r_[0,np.arange(1,v.size+1)/v.size],where="post",**k)
for c,(x,ttl) in enumerate((("CDS","coding sequence"),("intron","introns"))):
    CL=(("snp_4fold","SNPs, 4-fold (neutral)","0.6","--"),("snp_0fold","SNPs, 0-fold (nonsyn.)","0.15","-"),
        (f"del_{x}","deletions",KC["del"],"-"),(f"ins_{x}","insertions",KC["ins"],"-"))
    a=ax[0,c]; style(a,axis="y"); bw4=0.02/4.4
    for j,(name,lab,col,ls) in enumerate(CL):
        v=maf(name); a.bar(hx+(j-1.5)*bw4,np.histogram(v,hb)[0]/v.size,width=bw4,color=col,lw=0,label=lab)
    a.set_xlim(-0.005,0.505); a.set_xlabel("minor-allele frequency")
    a.annotate(f"{ttl} — histogram",xy=(0.97,0.97),xycoords="axes fraction",ha="right",va="top",fontsize=8.5)
    for r,logx in ((1,False),(2,True)):
        a=ax[r,c]; style(a)
        for name,lab,col,ls in CL:
            v=maf(name); ks=stats.ks_2samp(v,REF)
            ecdf(a,v,color=col,ls=ls,lw=1.8 if name.startswith(("ins","del")) else 1.4,
                 label=f"{lab}  (n = {v.size:,}"+(")" if name=="snp_4fold" else f"; KS D = {ks.statistic:.2f})"))
        a.set_xlabel("minor-allele frequency"+(" (log)" if logx else "")); a.set_ylim(0,1.01)
        if logx: a.set_xscale("log"); a.set_xlim(0.004,0.5); a.set_xticks([0.005,0.01,0.02,0.05,0.1,0.2,0.5]); a.set_xticklabels(["0.005","0.01","0.02","0.05","0.1","0.2","0.5"]); a.minorticks_off()
        else: a.set_xlim(0,0.5)
        a.annotate(f"{ttl} — cumulative"+(", log frequency" if logx else ""),xy=(0.97,0.03),xycoords="axes fraction",ha="right",va="bottom",fontsize=8.5)
        if c==0: a.legend(frameon=False,fontsize=7,loc="lower right",bbox_to_anchor=(1.0,0.1))
ax[0,0].legend(frameon=False,fontsize=7,loc="upper right",bbox_to_anchor=(1.0,0.9))
ax[0,0].set_ylabel("proportion of variants"); ax[1,0].set_ylabel("cumulative proportion of variants"); ax[2,0].set_ylabel("cumulative proportion of variants")
fig.tight_layout(); fig.savefig(f"{G}/plots/main_fig1a_alternatives.png",dpi=200); plt.show()
"""

md_te = """## TE content: are TE coding SVs rarer than other SVs in the founders?

The burden models find the fitness cost in **TE-content coding SVs** (`sv_burden_cargo.ipynb`). If that cost is real and
old, purifying selection in nature should have kept those SVs rare in the founders — independent of the garden
experiment. Classes as in the burden models (one source): **TE** = ≥ 50% of the SV's sequence masked as TE
(`sv_event_gcargo.csv` `span_te`); **location** from the flanking-base flags of `sv_event_catalog.csv`, CDS > UTR >
intron > promoter > intergenic, no reference-TE layer (so "intergenic" here includes SVs in reference TEs, unlike the
six-context panels above). Spectra set as in (a): called in ≥ 90% of founders, segregating, singletons included.

**a** cumulative folded spectra of TE and non-TE SVs in CDS and in intergenic sequence, against synonymous (neutral
anchor) and nonsynonymous SNPs; KS *D* against synonymous SNPs. **b** Tajima's *D* (95% bootstrap CI), with the
synonymous and nonsynonymous SNP values as reference lines. **c** like-for-like contrasts on the share of rare variants
(minor-allele frequency < 5%): the second class of each pair reweighted to the first's joint distribution of **size**
(deciles of log10 length) × **call rate** (terciles of founders called), because longer and harder-to-call SVs read
as rarer for technical reasons alone. TE vs non-TE in CDS cannot be size-matched above ~3 kb (almost every coding SV
there is TE), so its weighting rests on the overlap; TE · CDS vs TE · intergenic compares SVs of similar length."""

code_te = r"""
T_=SP.merge(pd.read_csv(f"{G}/sv_event_classes.csv",usecols=["key","loc","span_te","te"]),on="key",how="left",validate="1:1")   # classes: `_sv_event_classes.py`
assert T_.span_te.notna().all(); T_["TE"]=T_.te.astype(bool); T_["maf_"]=np.minimum(T_.presence_n,T_.n_called-T_.presence_n)/T_.n_called
TCL={"TE · CDS":(T_["loc"]=="cds")&T_.TE,"non-TE · CDS":(T_["loc"]=="cds")&~T_.TE,
     "TE · intergenic":(T_["loc"]=="intergenic")&T_.TE,"non-TE · intergenic":(T_["loc"]=="intergenic")&~T_.TE}
TCOL={"TE · CDS":("#7A2E00","-",2.2),"non-TE · CDS":("#4A3B6B","-",1.8),"TE · intergenic":("#D9925B","--",1.8),"non-TE · intergenic":("#C6BCD8","--",1.8)}
for nm,m in TCL.items():                                   # register in CS so tajD_ci reads them like every other class
    k_=f"svte_{nm.replace(' · ','_').replace('-','')}"; CS[f"{k_}_c"]=T_.loc[m,"presence_n"].to_numpy(np.int64); CS[f"{k_}_k"]=T_.loc[m,"n_called"].to_numpy(np.int64)
KEYS={nm:f"svte_{nm.replace(' · ','_').replace('-','')}" for nm in TCL}
fig=plt.figure(figsize=(17,4.4)); gs_=fig.add_gridspec(1,3,width_ratios=[1.3,1,1.25],wspace=0.42); ROWS=[]
a=fig.add_subplot(gs_[0,0]); style(a)
for name,lab,col,ls,lw in (("snp_syn","synonymous SNPs (neutral anchor)","0.55","--",1.5),("snp_nonsyn","nonsynonymous SNPs","0.15","-",1.5)):
    v=maf(name); ecdf(a,v,color=col,ls=ls,lw=lw,label=lab if name=="snp_syn" else f"{lab}: D = {stats.ks_2samp(v,REF).statistic:.2f}")
for nm,(col,ls,lw) in TCOL.items():
    v=T_.loc[TCL[nm],"maf_"].to_numpy(); ks=stats.ks_2samp(v,REF); ecdf(a,v,color=col,ls=ls,lw=lw,label=f"{nm}: D = {ks.statistic:.2f}  (n = {v.size:,})")
    td=tajD_ci(KEYS[nm]); ROWS.append(dict(cls=nm,n=v.size,median_size_bp=T_.loc[TCL[nm],"size_bp"].median(),median_called=T_.loc[TCL[nm],"n_called"].median(),
                                          maf_lt1=(v<0.01).mean(),maf_lt5=(v<0.05).mean(),mean_maf=v.mean(),TajD=td[0],TajD_lo=td[1],TajD_hi=td[2],KS_D_vs_syn=ks.statistic))
a.set_xlim(0,0.5); a.set_ylim(0,1.01); a.set_xlabel("minor-allele frequency"); a.set_ylabel("cumulative proportion of variants")
a.legend(loc="lower right",fontsize=6.6,frameon=True,framealpha=0.85,edgecolor="none"); panel(a,"a")
a=fig.add_subplot(gs_[0,1]); style(a,axis="x"); panel(a,"b")
for ref_,lab_,ls_ in (("snp_syn","synonymous SNPs","--"),("snp_nonsyn","nonsynonymous SNPs","-")):
    a.axvline(tajD(ref_)[0],color="0.4",ls=ls_,lw=1,label=lab_)
for i,r_ in enumerate(ROWS):
    col=TCOL[r_["cls"]][0]; a.errorbar(r_["TajD"],i,xerr=[[r_["TajD"]-r_["TajD_lo"]],[r_["TajD_hi"]-r_["TajD"]]],fmt="o",ms=6,capsize=2.5,color=col)
a.set_yticks(range(len(ROWS))); a.set_yticklabels([r_["cls"] for r_ in ROWS],fontsize=8); a.invert_yaxis(); a.set_ylim(3.5,-0.5)
a.set_xlabel("Tajima's D  (95% bootstrap CI)",fontsize=7.5); a.legend(fontsize=6.8,loc="lower right",frameon=False)
# (c) matched contrasts on the share of rare variants
def mweights(ref,x):
    r_=T_.loc[ref]; x_=T_.loc[x]; cr=np.zeros(len(r_),int); cx=np.zeros(len(x_),int); mult=1
    for col,nb in (("size_bp",10),("n_called",3)):
        e=np.unique(np.quantile(np.log10(r_[col]) if col=="size_bp" else r_[col],np.linspace(0,1,nb+1))); e[0],e[-1]=-np.inf,np.inf
        tr=np.log10(r_[col]) if col=="size_bp" else r_[col]; tx=np.log10(x_[col]) if col=="size_bp" else x_[col]
        cr=cr+mult*np.digitize(tr,e[1:-1]); cx=cx+mult*np.digitize(tx,e[1:-1]); mult*=len(e)
    sr=pd.Series(cr).value_counts(normalize=True); sx=pd.Series(cx).value_counts(normalize=True)
    w=sr.reindex(cx).fillna(0).to_numpy()/sx.reindex(cx).to_numpy(); cover=sr[sr.index.isin(sx.index)].sum()
    return w/w.mean(),cover
PAIRS=[("TE · CDS","non-TE · CDS"),("TE · CDS","TE · intergenic"),("non-TE · CDS","non-TE · intergenic"),("TE · intergenic","non-TE · intergenic")]
r=np.random.default_rng(5); CROWS=[]
for A_,B_ in PAIRS:
    va=(T_.loc[TCL[A_],"maf_"]<0.05).to_numpy(float); vb=(T_.loc[TCL[B_],"maf_"]<0.05).to_numpy(float)
    w,cover=mweights(TCL[A_],TCL[B_]); raw=va.mean()-vb.mean(); adj=va.mean()-np.average(vb,weights=w)
    bs=np.empty(2000)
    for b in range(2000):
        ia=r.integers(0,va.size,va.size); ib=r.integers(0,vb.size,vb.size); bs[b]=va[ia].mean()-np.average(vb[ib],weights=w[ib])
    CROWS.append(dict(contrast=f"{A_} − {B_}",raw=raw,matched=adj,lo=np.percentile(bs,2.5),hi=np.percentile(bs,97.5),
                      p=min(1,2*min((bs<=0).mean(),(bs>=0).mean())),ref_share_with_a_match=cover))
a=fig.add_subplot(gs_[0,2]); style(a,axis="x"); panel(a,"c"); a.axvline(0,color="0.5",lw=1,ls=(0,(4,2)))
for i,c_ in enumerate(CROWS):
    a.errorbar(100*c_["matched"],i,xerr=[[100*(c_["matched"]-c_["lo"])],[100*(c_["hi"]-c_["matched"])]],fmt="o",ms=6,capsize=2.5,color="0.2",mfc="0.2" if c_["p"]<0.05 else "white")
    a.plot(100*c_["raw"],i,"x",color="0.55",ms=5)
    a.annotate(f"p = {c_['p']:.2g}" if c_["p"]>0 else "p < 0.0005",xy=(1.02,i),xycoords=("axes fraction","data"),fontsize=7,color="0.35",va="center")
a.set_yticks(range(len(CROWS))); a.set_yticklabels([c_["contrast"] for c_ in CROWS],fontsize=7.5); a.invert_yaxis()
a.set_xlabel("difference in % of variants with MAF < 5%\n(● size × call-rate matched, ± 95% CI;  × unmatched)",fontsize=7.5)
save(fig,f"main_fig1_te_content{SUF}"); plt.show()
print("SPECTRA BY TE CONTENT x LOCATION (burden-model classes; called >= 90%, segregating)"); print(pd.DataFrame(ROWS).round(3).to_string(index=False))
print(f"\nreference: synonymous SNPs Tajima's D {tajD('snp_syn')[0]:.2f}, MAF<5% {(maf('snp_syn')<0.05).mean():.3f}; "
      f"nonsynonymous {tajD('snp_nonsyn')[0]:.2f}, {(maf('snp_nonsyn')<0.05).mean():.3f}")
print("\nRARE-VARIANT SHARE, matched contrasts (second class reweighted to the first's size x call-rate distribution; 2,000 bootstraps)")
print(pd.DataFrame(CROWS).round(4).to_string(index=False))
"""

md_gradient = """## Figure 1b, replotted — the call-rate-matched gradient

Panel 1b draws the SVs and their call-rate-matched SNP reference as two separate points; the quantity the
purifying-selection argument actually rests on is the **gap between them**, which is hard to read off two
points. Here that difference is plotted directly, from the same numbers (`DD_`, printed under Figure 1).

**What it is.** Tajima's *D* of the SVs of a context minus Tajima's *D* of SNPs of that context drawn to the *same
distribution of called founders*, i.e. the part of the SVs' rare-variant shift that is **not** explained by how
completely the pangenome calls them. Below 0 = shifted towards rare beyond the matched SNPs.

**Why it carries the argument.** The coding-sequence spectrum in Figure 1a is a single comparison, and it has an
available technical explanation: complete calls select simple pangenome bubbles, which are themselves enriched for
rare variants. That explanation predicts a shift everywhere the calling is hard. A gradient that tracks functional
density, strongest in coding sequence and weakest in reference TEs, is not something a calling artifact can produce:
it has no way to know where the exons are. Two reference lines are drawn: 0 (indistinguishable from matched SNPs)
and the nonsynonymous − synonymous gap, the canonical selected-vs-neutral shift measured in this same panel, as the
yardstick for how large a shift is large.

*Caveat.* The interval is the SVs' own bootstrap CI recentred on the matched-SNP point estimate, so it carries the
class's uncertainty but not the matching step's; read it as a precision on the class, not a formal test of the
difference."""

code_gradient = r"""
# The Figure 1b gap, drawn. DD_[context] = (dD, lo, hi) was computed for Figure 1b. Same palette, same context
# order as 1b, so a row matches across figures.
fig,a=plt.subplots(figsize=(5.6,3.7)); style(a,axis="x")
a.axvline(0,color="0.35",lw=1,ls="--"); a.axvline(gap,color=SNPCTX,lw=1,ls=":")
for i,x in enumerate(order):
    d,lo,hi=DD_[x]
    a.errorbar(d,i,xerr=[[d-lo],[hi-d]],fmt="o",color=SVPAL[f"sv_{x}"],ms=6,capsize=2,zorder=3)
    if i<len(order)-1: a.axhline(i+0.5,color="0.92",lw=0.8)
a.set_yticks(range(len(order))); a.set_yticklabels(order); a.set_ylim(-0.6,len(order)-0.4)
a.set_xlabel("Tajima's $D$, SVs − call-rate-matched SNPs  (95% CI)",fontsize=8)
a.annotate("no shift beyond\nmatched SNPs",xy=(0,1.01),xycoords=("data","axes fraction"),
           ha="center",va="bottom",fontsize=6.8,color="0.35")
a.annotate(f"nonsyn − syn\n({gap:+.2f})",xy=(gap,1.01),xycoords=("data","axes fraction"),
           ha="center",va="bottom",fontsize=6.8,color=SNPCTX)
save(fig,f"main_fig1_matched_gradient{SUF}"); plt.show()
print(f"Call-rate-matched Tajima's D gap (SVs − matched SNPs), CDS → TE; nonsynonymous − synonymous SNPs = {gap:+.2f}")
print(pd.DataFrame([dict(context=x,dD_matched=DD_[x][0],lo=DD_[x][1],hi=DD_[x][2]) for x in order[::-1]]).round(2).to_string(index=False))
"""

md_figS1 = """## Supplementary Figure S1 — Folded spectra in every genomic context

Figure 1a for all six contexts. One panel per context (first match wins: CDS > UTR > intron > reference TE >
promoter > intergenic): cumulative distribution of minor-allele frequency for the SVs of that context, insertions
and deletions pooled, against synonymous SNPs (neutral reference, light grey dashed), the one anchor reused in every
panel. SVs are drawn in the context's shade of the purple ramp, darkest at CDS and lightest at intergenic.
**Nonsynonymous SNPs (black, solid) are drawn only in the coding-sequence panel**: "nonsynonymous" is a codon
property and does not exist for a UTR, intron, TE, promoter or intergenic site. In its place the other panels show
SNPs of the context itself (slate blue, dotted): does the SV class sit further from neutral than the context's own
SNPs do? This is the locally meaningful comparison, and it is not the same thing as distance from synonymous SNPs:
SNPs in reference TEs, promoters and intergenic sequence are themselves shifted towards rare variants relative to
synonymous SNPs (most sharply in TEs), so in those panels the distance of the SVs from the synonymous line is not a
selective shift by itself (Figure 1b makes the same comparison with Tajima's *D*, call-rate matched). *Caveat:*
unlike panel 1b, the context-SNP line here is not call-rate matched to the SVs, so in low-callability contexts (TE)
part of its own rare-shift may be a genotyping artifact rather than constraint. Two-sample Kolmogorov–Smirnov *D*
against synonymous SNPs in each panel, and against the SNPs of the context in the table printed below. Same variants
and filters as Figure 1a (called in ≥ 90% of the 231 founders, singletons included)."""

code_figS1 = r"""
# nonsynonymous SNPs are a CDS-only category (needs a codon), so that line is drawn in the CDS panel only; every
# other panel gets "SNPs of the context" (dotted) in its place -- the local reference. Each panel carries its OWN
# legend (line style/colour + KS D + n); curves are monotonic 0->1 and (folded MAF, mostly rare variants) already
# near 1 by MAF ~0.3, so the lower-right corner is reliably empty for the legend.
PAN=[("CDS","coding sequence"),("UTR","UTRs"),("intron","introns"),("TE","reference TEs"),("promoter","promoters (≤ 1 kb upstream)"),("intergenic","intergenic")]
fig,ax=plt.subplots(2,3,figsize=(15.5,9.6),sharex=True,sharey=True); S1=[]
for a,(x,ttl),letter in zip(ax.ravel(),PAN,"abcdef"):
    style(a); loc=maf(f"snp_{x}")
    LINES=[("snp_syn","synonymous SNPs","0.55","--",1.5)]
    LINES.append(("snp_nonsyn","nonsynonymous SNPs","0.15","-",1.5) if x=="CDS" else (f"snp_{x}","SNPs of the context",SNPCTX,":",1.8))
    LINES.append((f"sv_{x}","SVs",SVPAL[f"sv_{x}"],"-",2.2))
    for name,lab,col,ls,lw in LINES:
        v=maf(name); ks=stats.ks_2samp(v,REF); ksl=stats.ks_2samp(v,loc)
        lab_full=lab if name=="snp_syn" else f"{lab}: D = {ks.statistic:.2f}  (n = {v.size:,})"
        ecdf(a,v,color=col,ls=ls,lw=lw,label=lab_full)
        S1.append(dict(context=x,cls=lab,n=v.size,maf_lt1=(v<0.01).mean(),maf_lt5=(v<0.05).mean(),maf_lt10=(v<0.10).mean(),
                       KS_D_vs_syn=ks.statistic,KS_D_vs_context_SNPs=ksl.statistic,above_context_SNPs=bool(np.mean(v<0.05)>np.mean(loc<0.05))))
    a.set_xlim(0,0.5); a.set_ylim(0,1.01); a.set_xticks([0,0.1,0.2,0.3,0.4,0.5])
    a.annotate(ttl,xy=(0.04,0.97),xycoords="axes fraction",ha="left",va="top",fontsize=8.5)
    a.legend(loc="lower right",fontsize=6.6,frameon=True,framealpha=0.85,edgecolor="none",handlelength=1.7,labelspacing=0.35,borderaxespad=0.5)
    panel(a,letter,x=-0.07,y=1.03)
for a in ax[1]: a.set_xlabel("minor-allele frequency")
for a in ax[:,0]: a.set_ylabel("cumulative proportion of variants")
fig.tight_layout(); save(fig,f"supp_fig1_sfs_by_context{SUF}"); plt.show()
T=pd.DataFrame(S1); T=T[~T.cls.isin(["synonymous SNPs","nonsynonymous SNPs"])]
print("Supplementary Figure S1  per context: share of variants below MAF 1 / 5 / 10%; KS D against synonymous SNPs and against the SNPs of the same context")
print("(above_context_SNPs: the class has a larger share below MAF 5% than the context's SNPs, i.e. sits above the dotted line)")
print(T.round(3).to_string(index=False))
"""

md_figS2 = """## Supplementary Figure S2 — the same spectra, against a call-rate-matched reference

Figure S1 compares every class to one fixed anchor: genome-wide synonymous SNPs. That anchor is neither in the
SVs' genomic context nor called in the same number of founders, and callability moves these spectra a lot (the
shift matching alone makes to the SNPs' Tajima's *D* is printed under Figure 1, `callability_shift`). So a gap
against the synonymous line is not, by itself, a selective shift.

Here the SVs of each context are drawn against **their own reference**: SNPs **of the same context**, resampled to
the SVs' exact distribution of called founders, the *identical* SNP draw that Figure 1b's matched Tajima's *D* uses
(`maf_matched` and `tajD_matched` share one sampler, `_match_pick`, so the two figures cannot drift apart). The
reference is drawn in the SVs' own hue, dashed; the SVs solid. The Kolmogorov–Smirnov *D* in each legend is the SVs
against **that** reference, so it is the spectrum-level counterpart of the matched Tajima's *D* gap, and it is not
comparable to S1's *D* (different reference). How exact the matching is (SV variants at a call-rate value with no
SNP, and strata capped by availability) is printed below the figure. Read each panel as: does the solid line sit
above its own dashed line?"""

code_figS2 = r"""
# Same six contexts as S1, but the SVs against SNPs of their own context resampled to the SVs' call-rate
# distribution -- the same draw tajD_matched uses.
fig,ax=plt.subplots(2,3,figsize=(15.5,9.6),sharex=True,sharey=True); S2=[]; REP=[]
for a,(x,ttl),letter in zip(ax.ravel(),PAN,"abcdef"):
    style(a)
    v=maf(f"sv_{x}"); ref_k,rep=maf_matched(f"snp_{x}",f"sv_{x}")
    ks=stats.ks_2samp(v,ref_k); ks_syn=stats.ks_2samp(v,REF)
    ecdf(a,ref_k,color=SVPAL[f"sv_{x}"],ls="--",lw=1.3,label=f"SNPs of the context, matched to the SVs (n = {ref_k.size:,})")
    ecdf(a,v,color=SVPAL[f"sv_{x}"],ls="-",lw=2.2,label=f"SVs: D = {ks.statistic:.2f}  (n = {v.size:,})")
    S2.append(dict(context=x,n=v.size,KS_D_vs_matched=ks.statistic,KS_D_vs_syn=ks_syn.statistic,
                   dD_tajima=DD_[x][0],above_matched=bool(np.mean(v<0.05)>np.mean(ref_k<0.05))))
    REP.append(dict(context=x,**rep))
    a.set_xlim(0,0.5); a.set_ylim(0,1.01); a.set_xticks([0,0.1,0.2,0.3,0.4,0.5])
    a.annotate(ttl,xy=(0.04,0.97),xycoords="axes fraction",ha="left",va="top",fontsize=8.5)
    a.legend(loc="lower right",fontsize=6.6,frameon=True,framealpha=0.85,edgecolor="none",
             handlelength=1.9,labelspacing=0.35,borderaxespad=0.5)
    panel(a,letter,x=-0.07,y=1.03)
for a in ax[1]: a.set_xlabel("minor-allele frequency")
for a in ax[:,0]: a.set_ylabel("cumulative proportion of variants")
fig.tight_layout(); save(fig,f"supp_fig2_sfs_callrate_matched{SUF}"); plt.show()
T2=pd.DataFrame(S2)
print("Supplementary Figure S2  KS D of the SVs against their OWN call-rate-matched, same-context SNPs,")
print("with S1's D against synonymous SNPs and Figure 1b's matched Tajima's D gap for comparison:")
print(T2.round(3).to_string(index=False))
R=pd.DataFrame(REP)
print(f"\nmatch quality: max unmatched {R.frac_unmatched.max():.2%}, max capped {R.frac_capped.max():.2%} "
      f"(over {len(R)} context draws)")
"""

md_noprivate = """## Check — every panel again, without private variants

The same Figure 1, gradient, S1 and S2, with **private variants removed**: variants whose minor allele is carried by a
single founder (minor-allele count 1). This applies to SNPs and SVs alike, so every comparison stays like for like; for
an SV, "private" means either a segment present in one founder or a segment absent from one founder, whichever allele
is the rarer. Plots are saved with the suffix `_noprivate`. Panel c (density) and the reading-frame check already use
minor-allele count ≥ 2, so they do not change.

*Reading the numbers.* Dropping the rarest class of sites raises Tajima's *D* and lowers the share of rare variants
for every class, so absolute values are not comparable with the main figure; what is compared is the SVs against SNPs
filtered the same way (the matched gap in b, the KS *D* in a, S1, S2). The robustness table under Figure 1 is
redundant here (both columns are the filtered set)."""

md_cr50 = """## Check — without private variants, and called in ≥ 50% of founders

As the check above (minor-allele count ≥ 2, SNPs and SVs alike), with the call-rate floor lowered from ≥ 90% to
**≥ 50%** of the 231 founders, for SNPs and SVs alike. This brings in the variants that complete calls leave out
(complex pangenome bubbles, and SVs seen only in the long-read founders), the population the ≥ 90% floor selects
against. SNPs come from `classic_sfs_cr50.npz` (`SV_CALL_MIN=0.5 _sv_classic_sfs.py`), SVs from the same event files.
Plots are saved with the suffix `_noprivate_cr50`. Density (c) uses the same ≥ 50% set.

*Reading the numbers.* Two things differ from the main figure, so read the comparisons, not absolute values. Dropping
singletons raises every class's Tajima's *D* (as above). And called founders now range from 116 to 231, while
Tajima's *D* is computed with the constants for the class's median number of called founders and without
down-projection; the call-rate-matched SNPs in (b) and S2 are drawn to the SVs' exact number of called founders, so
that comparison stays like for like."""

md_methods = """## Models and statistics, as run

- **Sources.** SV events: `sv_event_catalog.csv` (context, carriers, called founders; presence allele, minor allele and
  folded frequency follow from them), `sv_event_gcargo.csv` (classes); SNPs:
  `classic_sfs.npz`. The SV spectra built from the event files are checked against `classic_sfs.npz`'s own SV arrays
  (identical, asserted).
- **Spectra (Fig. 1a, b; S1, S2).** Insertions and deletions pooled per context. Per variant, c founders carrying one
  allele among *k* called founders (k ≥ 208 of 231, 1 ≤ c ≤ k − 1; singletons included); folded MAF = min(c/k,
  1 − c/k), the minor-allele frequency. Two-sample Kolmogorov–Smirnov on MAF against synonymous SNPs (effect size
  *D* reported; p-values are driven by *n*). Tajima's *D* = (π − S/a₁) / √(e₁S + e₂S(S−1)) with the Tajima (1989)
  constants for n = median called founders of the class, π = Σ<sub>v</sub> 2c<sub>v</sub>(k<sub>v</sub> −
  c<sub>v</sub>)/(k<sub>v</sub>(k<sub>v</sub> − 1)), S = number of variants; both are unchanged by which allele c
  counts. CI from bootstrap resampling of variants (300 draws; 40 for the SNP classes, whose CI is negligible). No
  down-projection: the ≥ 90% floor keeps every variant called in at least 208 of 231 founders (the median per class
  is printed for the TE × location classes). Degeneracy from the one coding-site annotation `_coding_sites.py`
  (standard code, reference codon, `.1` gene models; a base in the CDS of two genes is left out).
- **Density (Fig. 1c).** Variants called in ≥ 90% of founders with minor-allele count ≥ 2, SNPs and SVs alike. Share
  of the class in a context ÷ exact base-pair share of the context (Chr1–5, same first-match rule); 95% CI from the
  binomial SE of the share.
- **Frame (not drawn; printed under Fig. 1).** SVs with minor-allele count ≥ 2; binomial test of the in-frame share
  against 1/3.
- **Robustness.** Spectra without singletons (minor-allele count ≥ 2, the synonymous reference filtered the same
  way): printed under Figure 1. Burden model with founder origin bio1 (and bio1²) as extra covariates, and the
  burden–fitness relation within origin tertiles, by `_sv_main_figures_checks.py`, which this notebook does not run;
  its β₁ and per-tertile ρ are in `results/sv_adaptive/main_fig_checks_lmm.csv` (arch3 only; that script is not
  panel-aware)."""


# ---- paper figure: Supplementary Figure S1 in the paper style (MAC >= 2, call rate >= 90%), right after setup.
# Data prep = the head of code_fig1 (up to the neutral anchor REF), with the filters set; the figure cells below
# rebuild CS from CS_BY with their own filters, so this cell does not change them.
_i0 = code_fig1.index('MIN_MAC,CALL_MIN,SUF=1,0.9,""'); _i1 = code_fig1.index('REF=maf("snp_syn")')
code_paper_prep = ("# data for the paper figure: SV events and SNPs, minor-allele count >= 2, called in >= 90% of founders\n"
                   + code_fig1[_i0:code_fig1.index("\n", _i1) + 1].replace('MIN_MAC,CALL_MIN,SUF=1,0.9,""', 'MIN_MAC,CALL_MIN,SUF=2,0.9,"_paper"'))
md_paper = """## Paper figure — folded spectra in every genomic context

The supplementary figure planned for the paper, in the paper style (`paper_style.py`, `paper_figures/CONVENTIONS.md`).
Exported to `paper_figures/sfs_per_region/sfs_per_region.{pdf,png}` when built on the paper's panel (arch3v2); on
another panel to `notebooks/plots{VSUF}/paper_figures/sfs_per_region/`. Everything after this section is the working analysis (Figure 1, S1, S2 and the filter checks).

Same content as Supplementary Figure S1 below, with **private variants removed (minor-allele count ≥ 2) and call rate
≥ 90%**, SNPs and SV events alike. Per context: cumulative distribution of minor-allele frequency for SV events
(insertions and deletions pooled, the context's shade of the purple ramp), synonymous SNPs (grey dashed, the same
in every panel), nonsynonymous SNPs (black, coding sequence only) and SNPs of the same context (slate dotted, every
other panel). The Kolmogorov–Smirnov D and n for the caption are printed below the figure."""
code_paper = r"""
import sys
sys.path.insert(0, os.path.abspath(os.path.join(GSROOT, "genes", "convergence")))
sys.path.insert(0, os.path.abspath(os.path.join(GSROOT, "notebooks")))          # paper_style.py
import plot_theme as TH, paper_style as PS
from matplotlib.lines import Line2D
if PANEL != PAPER_PANEL: PS.OUT = f"{NBPLOTS}/paper_figures"   # the paper's files are made from PAPER_PANEL only
print(f"paper figure -> {PS.OUT}/sfs_per_region/")
assert MIN_MAC == 2 and CALL_MIN == 0.9
def ecdf_(a, v, **k):
    v = np.sort(v); return a.step(np.r_[v[0], v], np.r_[0, np.arange(1, v.size + 1) / v.size], where="post", **k)
SVPAL_ = {"CDS": "#4A3B6B", "UTR": "#5A4A7E", "intron": "#6B5A8E", "TE": "#7E6F9E", "promoter": "#9084AE", "intergenic": "#C6BCD8"}
SNPCTX_ = "#5B7A99"
PAN_ = [("CDS", "coding sequence"), ("UTR", "UTRs"), ("intron", "introns"), ("TE", "reference TEs"),
        ("promoter", "promoters (1 kb upstream)"), ("intergenic", "intergenic")]   # no "≤": not in Helvetica's WinAnsi set (CONVENTIONS.md)
REF_ = maf("snp_syn"); rows_ = []
with PS.style():
    fig, axs = plt.subplots(2, 3, figsize=(PS.FULL_W, 4.7), sharex=True, sharey=True, gridspec_kw=dict(wspace=0.22, hspace=0.3))
    for a, (x, ttl), letter in zip(axs.ravel(), PAN_, "ABCDEF"):
        loc = maf(f"snp_{x}")
        lines = [("snp_syn", "synonymous SNPs", "0.55", "--", PS.LW)]
        lines.append(("snp_nonsyn", "nonsynonymous SNPs", "0.1", "-", PS.LW) if x == "CDS"
                     else (f"snp_{x}", "SNPs of the same context", SNPCTX_, ":", 1.3))
        lines.append((f"sv_{x}", "SV events", SVPAL_[x], "-", 1.6))
        for name, lab, col, ls, lw in lines:
            v = maf(name); ecdf_(a, v, color=col, ls=ls, lw=lw)
            if name != "snp_syn":
                rows_.append(dict(context=x, cls=lab, n=v.size, D_vs_synonymous=stats.ks_2samp(v, REF_).statistic,
                                  D_vs_context_SNPs=(stats.ks_2samp(v, loc).statistic if name.startswith("sv_") else np.nan),
                                  share_maf_below_5pct=(v < 0.05).mean()))
        a.set_xlim(0, 0.5); a.set_ylim(0, 1.01)
        a.annotate(ttl, (0.97, 0.04), xycoords="axes fraction", ha="right", va="bottom", fontsize=PS.SIZE, color=TH.LABEL)
        PS.panel(a, letter)
    for a in axs[1]: a.set_xlabel("minor-allele frequency")
    for a in axs[:, 0]: a.set_ylabel("cumulative proportion")
    L = lambda col, ls, lw, lab: Line2D([], [], color=col, ls=ls, lw=lw, label=lab)
    axs[0, 0].legend(handles=[L("0.55", "--", PS.LW, "synonymous SNPs"), L("0.1", "-", PS.LW, "nonsynonymous SNPs"),
                              L(SVPAL_["CDS"], "-", 1.6, "SV events")], loc="lower right", bbox_to_anchor=(1.0, 0.12))
    axs[0, 1].legend(handles=[L("0.55", "--", PS.LW, "synonymous SNPs"), L(SNPCTX_, ":", 1.3, "SNPs of the same context"),
                              L(SVPAL_["UTR"], "-", 1.6, "SV events")], loc="lower right", bbox_to_anchor=(1.0, 0.12))
    PS.save(fig, "sfs_per_region", "sfs_per_region"); plt.show()
print(f"synonymous SNPs (reference): n = {REF_.size:,}, share below MAF 5% = {(REF_ < 0.05).mean():.3f}")
print(pd.DataFrame(rows_).round(3).to_string(index=False))
"""

if __name__ == "__main__":
    build(f"panel_description/sv_main_fig1{lib.VSUF}.ipynb", [new_markdown_cell(md_title), new_code_cell(code_setup),
                                  new_markdown_cell(md_paper), new_code_cell(code_paper_prep), new_code_cell(code_paper),
                                  new_markdown_cell(md_fig1), new_code_cell(code_fig1),
                                  new_markdown_cell(md_te), new_code_cell(code_te),
                                  new_markdown_cell(md_gradient), new_code_cell(code_gradient),
                                  new_markdown_cell(md_figS1), new_code_cell(code_figS1),
                                  new_markdown_cell(md_figS2), new_code_cell(code_figS2),
                                  new_markdown_cell(md_noprivate), new_code_cell(code_fig1.replace('MIN_MAC,CALL_MIN,SUF=1,0.9,""','MIN_MAC,CALL_MIN,SUF=2,0.9,"_noprivate"')),
                                  new_code_cell(code_gradient), new_code_cell(code_figS1), new_code_cell(code_figS2),
                                  new_markdown_cell(md_cr50), new_code_cell(code_fig1.replace('MIN_MAC,CALL_MIN,SUF=1,0.9,""','MIN_MAC,CALL_MIN,SUF=2,0.5,"_noprivate_cr50"')),
                                  new_code_cell(code_gradient), new_code_cell(code_figS1), new_code_cell(code_figS2),
                                  new_markdown_cell(md_methods)])
