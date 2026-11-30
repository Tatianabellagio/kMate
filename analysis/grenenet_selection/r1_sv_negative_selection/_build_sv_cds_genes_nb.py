#!/usr/bin/env python
"""Build+execute `sv_cds_genes.ipynb`: which genes carry segregating SVs in their coding sequence?

Inputs: `_sv_cds_genes.py` (per-gene table cds_sv_genes.csv, plant GO-slim enrichment cds_sv_goslim.csv) and
the 1001 Genomes transcriptome (1001T, rosettes) by the one expression rule `lib.expression` (made by
`_export_1001t_cpm.R`; per-gene summary data/eqtl/expr_1001T_gene_summary_cpm.csv: mean log2(CPM + 1) and the fraction of
the 556 non-MU samples with >= 5 CPM) (the lab's length-normalised, batch-corrected CPM,
nothing set to NA, 0 CPM kept, batch MU dropped, replicates averaged on CPM).
`basic` env.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _main_fig_common import build, new_markdown_cell, new_code_cell, code_setup_burden as code_setup
from _nb_definitions import definitions

md_title = """# Which genes carry SVs in their coding sequence?

## Details of this notebook

**Why.** Every founder burden model finds that SVs in coding sequence cost fitness, the clearest and most
stable burden result (`sv_burden_model.ipynb`, `sv_burden_cargo.ipynb`). An SV that adds or removes sequence
inside an exon is the kind of variant purifying selection should remove, yet these segregate among the
founders and still cost fitness in the gardens. This notebook asks **which genes they hit**: core,
broadly expressed (housekeeping-like) genes, or something else.

**Which SVs.** The burden model's input: Truvari SV events (> 50 bp), called in ≥ 90% of the 231 founders,
with ≥ 2 carriers of the minor allele, located in protein-coding CDS by the catalogue's two flanking bases next to the
variable segment, anchor base trimmed (`_sv_sfs_context.flanks`; *Genomic region* in Definitions;
TAIR10 `CDS` features; TE genes carry no CDS rows in this annotation and the TE-derived "protein-coding" genes are
removed from the gene models, so neither can be hit). Insertions and
deletions pooled (an SV is a presence/absence polymorphism of a segment); content from the project's one classification (`sv_event_gcargo.csv`: TE = at least half TE; the 5 groups).
Each event is assigned to every gene whose CDS contains one of its flanking bases; the number of genes hit is
printed under the loading cell.

**Background.** All protein-coding genes, TE-derived ones excluded (their number is printed under the loading cell). The comparison is **length-matched** throughout: a gene
with more coding sequence is a larger target, so for every gene property the expectation is its value
among random background genes drawn with the same CDS-length distribution as the hit set (20 CDS-length
quantile bins, 20,000 draws). Reported: observed, expected, ratio, two-sided empirical p.

**Gene descriptors.**
- **Expression (housekeeping axis)**: 1001 Genomes transcriptome, rosettes (`TG_data_20180606.Rdata`), with batch MU
  dropped as the lab's eQTL scripts do (the number of samples is printed under §1). Values follow the project's one
  expression rule (`lib.expression`, made by `_export_1001t_cpm.R`), the lab's length-normalised, batch-corrected CPM
  with nothing set to NA, so 0 CPM is kept as non-expression, and replicate libraries of an accession averaged on the
  CPM scale. Per gene: the fraction of samples with ≥ 5 CPM (expression *breadth across accessions*) and the mean
  log2(CPM + 1) over **every** sample. The published log2 matrix is NA wherever a gene is ≤ 1 CPM, so a mean over it
  skips exactly the samples where the gene is off; here those samples count as low or zero. A housekeeping gene is expressed in essentially
  every accession; a gene silent in most accessions is conditional, tissue-specific, or presence/absence
  variable. This is one tissue, so it measures breadth across accessions, not across tissues. ⚠ It is quantified per
  TAIR10 gene, i.e. on **Col-0 gene models**, so the within-gene comparison (§2) is relative to Col-0: how the gene is
  expressed in founders that differ from the Col-0 gene, against founders that match it.
- **Gene families**: keyword classes on the gene's GO Consortium name (F-box, NLR disease resistance,
  receptor-like kinase / LRR, PPR, P450, defensin-like, uncharacterised): the families known to be
  structurally variable in Arabidopsis.
- **Plant GO slim**: TAIR GO annotations propagated to the plant GO slim. ⚠ The hit genes carry **fewer GO
  annotations of every kind** (§4), so slim terms are almost uniformly "depleted". That is annotation depth
  (hit genes are less characterised), not a functional depletion; only the comparison matched on annotation depth
  (§4) speaks to function.

- **Evolutionary rate and TE-likeness** (§6): nonsynonymous and synonymous diversity among the founders (πN, πS,
  πN/πS) and partial TE signals per gene, `_cds_gene_evolution.py` → `cds_gene_evolution.csv`.

**Scripts.** `_sv_cds_genes.py` → `results/sv_adaptive/cds_sv_genes.csv`, `cds_sv_goslim.csv`;
`_cds_gene_evolution.py` → `cds_gene_evolution.csv`; every length-matched null (20,000 draws) `_cds_genes_matched.py` →
`cds_matched_*.csv`, so this notebook only reads tables and plots; this notebook: `_build_sv_cds_genes_nb.py`."""

code_load = r"""
import re, sys
sys.path.insert(0,os.path.dirname(os.path.dirname(G)))     # r1_sv_negative_selection: the gene table shared with the nulls
from _cds_genes_common import FAMS, SETS, SETS3, load_genes, load_evolution, evo_measures, evo_classes
GN=load_genes(G)
# every length-matched null (20,000 draws) is precomputed by _cds_genes_matched.py -> cds_matched_*.csv; nothing random runs here
print(f"protein-coding genes {len(GN):,}; with a passing coding SV {int(GN.hit.sum()):,} "
      f"(TE content {int(GN.hit_TE.sum())}, non-TE {int(GN.hit_nonTE.sum())}, LTR {int(GN.hit_LTR.sum())}); "
      f"with 1001T expression {int(GN.frac_expr.notna().sum()):,}")
"""

md_counts = """## 1 · How many genes, and how hard are they hit

Most hit genes carry a single coding SV event. Hit genes have longer coding sequence than the average
gene, as expected for a bigger target, which is why every comparison below is length-matched."""

code_counts = r"""
H=GN[GN.hit]
fig,axs=plt.subplots(1,2,figsize=(11,3.4),gridspec_kw=dict(wspace=0.35))
a=axs[0]; style(a,axis="y"); v=H.n_events.clip(upper=5).value_counts().sort_index()
a.bar(v.index,v.values,color="#4A3B6B",width=0.7); a.set_xticks(v.index); a.set_xticklabels([str(i) if i<5 else "5+" for i in v.index])
a.set_xlabel("passing coding SV events in the gene",fontsize=8.5); a.set_ylabel("genes",fontsize=8.5)
a.annotate("a   events per hit gene",xy=(0,1.04),xycoords="axes fraction",fontsize=8.6,fontweight="bold",color="0.3")
a=axs[1]; style(a,axis="both"); b=np.linspace(np.log10(100),np.log10(GN.cds_len.max()),50)
a.hist(np.log10(GN.cds_len),bins=b,density=True,histtype="step",color="0.5",lw=1.5,label="all protein-coding genes")
a.hist(np.log10(H.cds_len),bins=b,density=True,histtype="step",color="#B04A00",lw=1.8,label="genes with a coding SV")
a.set_xlabel("coding sequence length (log10 bp)",fontsize=8.5); a.set_ylabel("density",fontsize=8.5); a.legend(fontsize=7,frameon=False)
a.annotate("b   hit genes are longer",xy=(0,1.04),xycoords="axes fraction",fontsize=8.6,fontweight="bold",color="0.3")
save(fig,"cdsgenes_counts",nb=True); plt.show()
print(f"median CDS length: hit genes {H.cds_len.median():.0f} bp, all genes {GN.cds_len.median():.0f} bp")
print(f"hit genes with 1 event {int((H.n_events==1).sum())}, 2 {int((H.n_events==2).sum())}, 3+ {int((H.n_events>=3).sum())}")
"""

md_q1 = """## 1 · Are genes that carry a coding SV less expressed than other genes?

Expression: the 1001 Genomes rosette transcriptome, counted per TAIR10 gene (Col-0 gene models), as log2(CPM + 1)
from the project's one expression rule (`lib.expression`, the lab's length-normalised, batch-corrected CPM, zeros
kept, batch MU dropped, replicates averaged on CPM; Definitions). Each gene's mean log2 expression, for genes
with a passing coding SV measured only in founders that do not carry the event's minor allele (so the SV itself does
not pull the value down), for all other protein-coding genes over every founder with expression. Every gene in the
1001T matrix is shown (genes never detected sit at 0). Grey: all other genes; outlines: genes with a TE-content coding
SV and genes with only other coding SVs; dashed lines: medians. The table adds the same comparison over
all non-MU samples (their number is printed with it) and the difference against length-matched genes (genes with a
coding SV are longer)."""

code_q1 = r"""
GE_=pd.read_csv(f"{G}/cds_sv_gene_expression_noncarriers.csv")
d0=GE_[~GE_.hit].mean_noncarrier_founders.dropna(); d1=GE_[GE_.hit].mean_noncarrier_founders.dropna()
dT=GE_[GE_.n_TE>0].mean_noncarrier_founders.dropna(); dN=GE_[GE_.hit&(GE_.n_TE==0)].mean_noncarrier_founders.dropna()
fig,a=plt.subplots(figsize=(7.5,3.6)); style(a,axis="both"); bins=np.linspace(-0.25,12,50)
a.hist(d0,bins=bins,density=True,color="0.75",alpha=0.8,label=f"genes without a coding SV (n={len(d0):,}; median {np.median(d0):.2f})")
a.hist(dN,bins=bins,density=True,histtype="step",color="#4A3B6B",lw=1.8,label=f"only non-TE coding SVs (n={len(dN):,}; median {np.median(dN):.2f})")
a.hist(dT,bins=bins,density=True,histtype="step",color="#B04A00",lw=2,label=f"a TE-content coding SV (n={len(dT):,}; median {np.median(dT):.2f})")
for d_,c in ((d0,"0.45"),(dN,"#4A3B6B"),(dT,"#B04A00")): a.axvline(np.median(d_),color=c,lw=1.2,ls=(0,(4,2)))
a.set_xlabel("mean log2 expression of the gene (1001T rosettes)",fontsize=8.3); a.set_ylabel("density of genes",fontsize=8.3)
a.legend(fontsize=7,loc="upper right")
save(fig,"cdsgenes_carrier_expression",nb=True); plt.show()
u,p=stats.mannwhitneyu(d1,d0)
print(f"FOUNDERS WITHOUT THE MINOR ALLELE: genes with a coding SV {d1.mean():.3f} log2; other genes {d0.mean():.3f}; "
      f"difference {d1.mean()-d0.mean():+.3f} log2 (fold {2**(d1.mean()-d0.mean()):.2f}); Mann-Whitney p = {p:.1e}")
Y=GN[GN.mean_log2.notna()]; a_,b_=Y.mean_log2[Y.hit],Y.mean_log2[~Y.hit]; u,p=stats.mannwhitneyu(a_,b_)
o,e,pm=pd.read_csv(f"{G}/cds_matched_expression.csv").iloc[0][["obs","exp","p"]]
print(f"ALL 556 SAMPLES (MU dropped): genes with a coding SV {a_.mean():.3f}; other genes {b_.mean():.3f}; difference {a_.mean()-b_.mean():+.3f} log2 "
      f"(fold {2**(a_.mean()-b_.mean()):.2f}); Mann-Whitney p = {p:.1e}; against length-matched genes {o-e:+.3f} (p = {pm:.2g})")
print("\nshare of genes by expression level (founders without the minor allele):")
for nm,d in (("a TE-content coding SV",dT),("only non-TE coding SVs",dN),("any coding SV",d1),("no coding SV",d0)):
    print(f"  {nm:24s} barely expressed (< 1 log2) {100*(d<1).mean():.0f}%   low (1-3) {100*((d>=1)&(d<3)).mean():.0f}%   expressed (>= 3) {100*(d>=3).mean():.0f}%")
print(f"\nTE-content vs only non-TE coding SVs: medians {np.median(dT):.2f} vs {np.median(dN):.2f} log2; Mann-Whitney p = {stats.mannwhitneyu(dT,dN).pvalue:.1e} (not length-matched)")
"""

md_q2 = """## 2 · Within a gene: do founders that differ from the reference express it less, and is it the TEs?

For every gene × coding SV event, the gene's mean log2 expression in the founders that **differ from the reference** in
that gene (they carry inserted sequence, or lack sequence, relative to the Col-0 gene) minus that in the founders that
**match the reference**, with kinship in the model (`_cds_sv_expression_lmm.py`: `expression = mu + beta · allele + g +
e`, `g ~ N(0, s_g² K)`, K the founder kinship of the burden model). Below 0: the gene is less active in the founders that
differ. Every founder with rosette RNA-seq outside batch MU counts, whatever its expression, so founders in which the gene is
off enter as zero rather than dropping out; pairs need at least one such founder of the rarer allele and five of the
commoner (`_cds_sv_carrier_expression.py`). **Plotted and tested: the pairs where the gene is on (≥ 1 log2) in
the founders that match the reference**: a gene that is off there has nothing to lose, and those pairs (most of
the TE ones) sit at zero by construction. They and the pooled set are in the tables under the figure. Split as in the burden model: **TE** (at least half TE, no gene; the TE · CDS term)
against every other coding SV.

Because expression is counted on Col-0 gene models, insertions and deletions measure different things and are shown
apart. **a** insertions: the founders that differ still carry the whole Col-0 gene, so the comparison is like for like;
this is the clean test, and the burden model's TE · CDS term is itself almost all insertions. **b** deletions: the
founders that differ lack part of the Col-0 gene and lose reads for that reason alone, so a lower value there is partly
the missing sequence. **c** both pooled. Each line is one gene × SV pair, from the founders **matching** the reference (observed mean) to the founders
**differing** from it (that mean plus the kinship-adjusted difference); thick lines are the means. The tests treat the pairs as independent, but
they share founders and events, so p is approximate."""

code_q2 = r"""
import warnings; warnings.filterwarnings("ignore",category=RuntimeWarning)   # t-tests on groups of 1-2 pairs (TE deletions)
PR_=pd.read_csv(f"{G}/cds_sv_carrier_expression_pairs.csv")
PR_=PR_.dropna(subset=["diff_pa"]); PR_=PR_[(PR_[["n_pres_expr","n_abs_expr"]].min(axis=1)>=1)&(PR_[["n_pres_expr","n_abs_expr"]].max(axis=1)>=5)].copy()
L_=pd.read_csv(f"{G}/cds_sv_expression_lmm.csv")
PR_=PR_.merge(L_[["key","gene","beta"]],on=["key","gene"],how="inner"); assert len(PR_)==len(L_), (len(PR_),len(L_))
INS=(PR_.kind=="ins").to_numpy()
PR_["ref"]=np.where(INS,PR_.mean_abs,PR_.mean_pres)               # founders matching the reference (Col-0) gene
PR_["alt_raw"]=np.where(INS,PR_.mean_pres,PR_.mean_abs)           # founders differing from it (observed mean)
PR_["d"]=np.where(INS,PR_.beta,-PR_.beta)                         # kinship-adjusted, differing minus reference-like
PR_["grp"]=np.where(PR_.content=="TE","TE","non-TE")
GC2={"TE":"#B04A00","non-TE":"0.45"}
PR_["alt"]=PR_.ref+PR_.d                                         # plotted end point: reference-like mean + adjusted difference
ALL_=PR_.copy(); PR_=PR_[PR_.ref>=1].copy()                       # informative pairs: the gene is on (>= 1 log2) where it matches Col-0
def paired(a,d,x0,c):
    for r in d.itertuples(): a.plot([x0,x0+1],[r.ref,r.alt],color=c,alpha=0.15,lw=0.7)
    a.scatter(np.full(len(d),x0),d.ref,s=5,color=c,alpha=0.35,lw=0); a.scatter(np.full(len(d),x0+1),d.alt,s=5,color=c,alpha=0.35,lw=0)
    a.plot([x0,x0+1],[d.ref.mean(),d.alt.mean()],color=c,lw=3,marker="o",ms=6)
fig,axs=plt.subplots(1,3,figsize=(17,4.8),sharey=True,gridspec_kw=dict(wspace=0.06))
for a,(D,lab) in zip(axs,((PR_[PR_.kind=="ins"],"a   insertions (Col-0 gene intact on both sides)"),(PR_[PR_.kind=="del"],"b   deletions (part of the Col-0 gene missing)"),(PR_,"c   both pooled"))):
    style(a,axis="y"); ticks=[]
    for k,g in enumerate(("TE","non-TE")):
        d=D[D.grp==g]; x0=k*2.4; paired(a,d,x0,GC2[g]); ticks+=[x0,x0+1]
        p=stats.ttest_1samp(d.d,0).pvalue
        a.annotate(f"{g}\n{len(d)} pairs, {100*(d.d<-0.1).mean():.0f}% lower\nmean {d.ref.mean():.2f} -> {d.alt.mean():.2f}\ndifference {d.d.mean():+.2f} log2, p = {p:.1e}",
                   xy=(x0+0.5,0.99),xycoords=("data","axes fraction"),ha="center",va="top",fontsize=7.2,color=GC2[g])
    pb=stats.ttest_ind(D[D.grp=="TE"].d,D[D.grp=="non-TE"].d,equal_var=False).pvalue
    a.annotate(f"TE vs non-TE difference: p = {pb:.1e}",xy=(0.5,0.01),xycoords="axes fraction",ha="center",fontsize=7.4,color="0.25")
    a.set_xticks(ticks); a.set_xticklabels(["matching","differing"]*2,fontsize=7.8); a.set_xlim(-0.5,3.9)
    a.annotate(lab,xy=(0,1.03),xycoords="axes fraction",fontsize=8.6,color="0.3")
axs[0].set_ylabel("mean log2 expression of the gene (founders)",fontsize=8.3)
lo=min(PR_.ref.min(),PR_.alt.min()); hi=max(PR_.ref.max(),PR_.alt.max()); axs[0].set_ylim(lo-1.2,hi*1.35)
save(fig,"cdsgenes_mean_expression",nb=True); plt.show()
def row(d):
    t=stats.ttest_1samp(d.d,0).pvalue if len(d)>2 else np.nan
    return dict(pairs=len(d),mean=round(d.d.mean(),3),median=round(d.d.median(),3),pct_lower=round(100*(d.d<-0.1).mean(),1),pct_higher=round(100*(d.d>0.1).mean(),1),p=f"{t:.1e}")
def table(P):
    tab=pd.DataFrame({f"{k}: {g}":row(P[(P.grp==g)&((P.kind==k[:3]) if k!="all" else True)]) for k in ("insertions","deletions","all") for g in ("TE","non-TE")}).T
    tab.loc["all: any"]=row(P); return tab
for lab,P in (("GENE ON where it matches Col-0 (>= 1 log2; plotted)",PR_),("gene off where it matches Col-0 (< 1 log2; nothing to lose)",ALL_[ALL_.ref<1]),("all pairs pooled",ALL_)):
    print(f"{lab}: {len(P)} gene x SV pairs ({P.gene.nunique()} genes, {P.key.nunique()} SV events); differing minus reference-like, kinship-adjusted (log2); lower/higher = by > 0.1\n")
    print(table(P).to_string()); print()
off=(ALL_.alt_raw<1)&(ALL_.ref>=2); rev=(ALL_.ref<1)&(ALL_.alt_raw>=2); PR2=ALL_
te2=(PR2.ref>=2)&(PR2.grp=="TE")&(PR2.kind=="ins")
print(f"switched off in the differing founders (mean < 1 log2 while the reference-like are >= 2): {int(off.sum())} pairs "
      f"(TE insertions {int((off&te2).sum())} of the {int(te2.sum())} TE-insertion pairs with the gene >= 2 log2); the reverse: {int(rev.sum())}")
"""

md_expr = """## 3 · Housekeeping or not? Expression breadth across accessions

For each gene, the fraction of the 556 non-MU 1001T rosette samples in which it is expressed (≥ 5 CPM).
Housekeeping genes sit at the right edge, expressed in essentially every accession. **a** the distribution
for hit genes against their length-matched expectation. **b** the share of genes that are broadly expressed
(≥ 90% of samples) and silent (< 10%), observed vs length-matched expected, per hit set."""

code_expr = r"""
X=GN[GN.frac_expr.notna()].copy()
fig,axs=plt.subplots(1,2,figsize=(12.4,3.8),gridspec_kw=dict(wspace=0.35))
a=axs[0]; style(a,axis="both"); b=np.linspace(0,1,26)
hit=np.flatnonzero(GN.hit.to_numpy()&GN.frac_expr.notna().to_numpy()); need=pd.Series(GN.lbin.to_numpy()[hit]).value_counts()
pick=np.concatenate([rng.choice([i for i in BINS[bn] if not np.isnan(GN.frac_expr.iat[i])],n*20,replace=True) for bn,n in need.items()])
a.hist(GN.frac_expr.iloc[pick],bins=b,density=True,histtype="step",color="0.5",lw=1.6,label="length-matched background")
a.hist(GN.frac_expr.iloc[hit],bins=b,density=True,histtype="stepfilled",alpha=0.55,color="#B04A00",label="genes with a coding SV")
a.set_xlabel("fraction of 1001T rosette samples expressing the gene",fontsize=8.5); a.set_ylabel("density",fontsize=8.5)
a.legend(fontsize=7,frameon=False,loc="upper center")
a.annotate("a   expression breadth",xy=(0,1.04),xycoords="axes fraction",fontsize=8.6,fontweight="bold",color="0.3")
rows=[]
for lab,col in SETS:
    m=GN[col].to_numpy()&GN.frac_expr.notna().to_numpy()
    for cls in ["broad (>=90% of samples)","silent (<10% of samples)"]:
        o,e,p=matched(m,(GN.expr_class==cls).astype(float).where(GN.frac_expr.notna()))
        rows.append(dict(set=lab,n=int(m.sum()),cls=cls,obs=100*o,exp=100*e,ratio=o/e,p=p))
    o,e,p=matched(m,GN.mean_log2); rows.append(dict(set=lab,n=int(m.sum()),cls="mean log2 expression",obs=o,exp=e,ratio=o/e,p=p))
RX=pd.DataFrame(rows)
a=axs[1]; style(a,axis="y"); x=np.arange(len(SETS))
for k,(cls,c) in enumerate([("broad (>=90% of samples)","#2F6B3A"),("silent (<10% of samples)","#8C8C8C")]):
    d=RX[RX.cls==cls].set_index("set").reindex([s for s,_ in SETS])
    a.bar(x+(k-0.5)*0.38,d.obs,width=0.36,color=c,label=f"{cls}, observed")
    a.scatter(x+(k-0.5)*0.38,d.exp,marker="_",s=260,color="0.1",zorder=4,label="length-matched expectation" if k==0 else None)
a.set_xticks(x); a.set_xticklabels([s for s,_ in SETS],fontsize=7.4,rotation=15,ha="right"); a.set_ylabel("% of genes",fontsize=8.5)
a.legend(fontsize=6.6,frameon=False,loc="upper right")
a.annotate("b   broad vs silent, per hit set",xy=(0,1.04),xycoords="axes fraction",fontsize=8.6,fontweight="bold",color="0.3")
save(fig,"cdsgenes_expression",nb=True); plt.show()
print("EXPRESSION, observed vs length-matched expected\n"); print(RX.round(3).to_string(index=False))
"""

md_fam = """## 3 · Which gene families

**a** share of the genes with a coding SV that fall in each family class (bars) against the length-matched
expectation (black tick). **b** the same as an enrichment, log2(observed / expected), for genes hit by any coding SV,
by a TE-content SV and by a non-TE SV; above 0 the family carries more coding SVs than genes of the same coding
length. Faded bars: p ≥ 0.05. The LTR (Copia/Gypsy) set, a subset of TE content, is in the table below."""

code_fam = r"""
RF=pd.read_csv(f"{G}/cds_matched_families.csv")
from matplotlib.patches import Patch
SETS2=[("any coding SV","#4A3B6B"),("TE content","#B04A00"),("non-TE content","#9084AE")]   # LTR is a subset of TE content: table only
d=RF[RF.set=="any coding SV"].set_index("family").reindex(FAMS)
fig,axs=plt.subplots(1,2,figsize=(12.4,4.6),gridspec_kw=dict(wspace=0.55))
a=axs[0]; style(a,axis="x"); y=np.arange(len(FAMS))[::-1]
a.barh(y,d.obs,color="#4A3B6B",height=0.6,label="genes with a coding SV")
a.scatter(d.exp,y,marker="|",s=260,linewidths=2,color="0.1",zorder=4,label="length-matched expectation")
a.set_yticks(y); a.set_yticklabels(FAMS,fontsize=7.6); a.set_xlabel("% of genes with a coding SV",fontsize=8.5)
a.legend(fontsize=7,frameon=False,loc="lower left",bbox_to_anchor=(0,1.0),ncol=2,handlelength=1.2)
a.annotate("a",xy=(-0.42,1.02),xycoords="axes fraction",fontsize=11,fontweight="bold")
a=axs[1]; style(a,axis="x"); a.axvline(0,color="0.35",lw=0.9); h=0.26
for k,(lab,c) in enumerate(SETS2):
    dd=RF[RF.set==lab].set_index("family").reindex(FAMS)
    v=np.log2(dd.ratio.where(dd.ratio>0)).clip(lower=-2.5).to_numpy(); sig=(dd.p<0.05).to_numpy(); yy=y+(1-k)*(h+0.02)
    a.barh(yy[sig],v[sig],height=h,color=c); a.barh(yy[~sig],v[~sig],height=h,color=c,alpha=0.3)
a.set_yticks(y); a.set_yticklabels(FAMS,fontsize=7.6); a.set_xlabel("log2 (observed / length-matched expected)",fontsize=8.5)
a.legend(handles=[Patch(color=c,label=lab) for lab,c in SETS2]+[Patch(color="0.5",alpha=0.3,label="faded: p \u2265 0.05")],
         fontsize=7,frameon=False,loc="lower left",bbox_to_anchor=(0,1.0),ncol=4,handlelength=1.2)
a.annotate("b",xy=(-0.42,1.02),xycoords="axes fraction",fontsize=11,fontweight="bold")
save(fig,"cdsgenes_families",nb=True); plt.show()
print(RF.round(3).to_string(index=False))
"""

md_go = """## 4 · GO: what the hit genes do

Plant GO slim (biological process) terms among the hit genes, against background genes drawn to match them
(`_sv_cds_genes.py`, 20,000 draws, annotated genes only). Hit genes are much less studied than other genes (fewer GO
annotations of any kind), which on its own makes almost every term look depleted. So two nulls are compared:
matched on **coding length only**, and matched on **coding length and annotation depth** (distinct GO terms per gene).
Only the second says something about function.

**a** every slim term with ≥ 5 hit genes, enrichment under each null (log2 observed / expected); filled = q < 0.05
(Benjamini–Hochberg within the null), size = number of hit genes. **b** the depth-matched enrichment for genes hit
by TE-content and by non-TE-content SVs. The annotation-depth comparison (share of hit genes with any slim term,
slim terms per gene) is printed under the figure."""

code_go = r"""
DEP=pd.read_csv(f"{G}/cds_matched_annotation_depth.csv")
S=pd.read_csv(f"{G}/cds_sv_goslim.csv")
A_=S[(S.set=="any CDS SV")&(S.n_term_hit>=5)].copy(); A_["l2"]=np.log2(A_.ratio)
order=A_[A_.null=="length + annotation depth"].sort_values("l2").term.tolist()
fig,axs=plt.subplots(1,2,figsize=(15,0.26*len(order)+2.0),gridspec_kw=dict(wspace=0.75))
y=np.arange(len(order))
for a,(sets,lab,cols) in zip(axs,((("any CDS SV",),"a   any coding SV, under each null",None),
                                  (("TE content","non-TE content"),"b   by SV content (length + depth null)",None))):
    style(a,axis="x"); a.axvline(0,color="0.4",lw=0.9,ls=(0,(4,2)))
    if lab.startswith("a"):
        series=[("length",S[(S.set=="any CDS SV")&(S.null=="length")],"0.55",0.18),("length + annotation depth",S[(S.set=="any CDS SV")&(S.null=="length + annotation depth")],"#B04A00",-0.18)]
    else:
        series=[(st,S[(S.set==st)&(S.null=="length + annotation depth")],c,o) for st,c,o in (("TE content","#C46A10",0.18),("non-TE content","#4A3B6B",-0.18))]
    for nm,d_,c,off in series:
        d_=d_.set_index("term").reindex(order)
        sz=8+2.2*d_.n_term_hit.fillna(0).clip(upper=120)
        sig=d_.q<0.05
        a.scatter(np.log2(d_.ratio),y+off,s=sz,color=c,edgecolor=c,lw=0.8,facecolor=np.where(sig,c,"white"),label=nm,zorder=3)
    a.set_yticks(y); a.set_yticklabels(order,fontsize=7.2); a.set_xlabel("log2 (observed / expected)",fontsize=8.2)
    a.legend(fontsize=6.8,loc="lower right"); a.set_ylim(-0.7,len(order)-0.3)
    a.annotate(lab,xy=(0,1.01),xycoords="axes fraction",fontsize=8.4,fontweight="bold",color="0.3",va="bottom")
save(fig,"cdsgenes_go",nb=True); plt.show()
print("ANNOTATION DEPTH, observed vs length-matched expected\n"); print(DEP.round(3).to_string(index=False))
for nl in ("length","length + annotation depth"):
    d_=S[(S.set=="any CDS SV")&(S.null==nl)&(S.n_term_hit>=5)]
    print(f"\nnull = {nl}: {len(d_)} terms, {int((d_.ratio<1).sum())} below expectation, {int((d_.q<0.05).sum())} with q < 0.05")
s_=S[(S.set=="any CDS SV")&(S.null=="length + annotation depth")&(S.n_term_hit>=5)].sort_values("p")
print("\nany coding SV, length + annotation depth null, terms by p\n")
print(s_[["term","n_term_hit","obs","exp","ratio","p","q"]].round(3).to_string(index=False))
"""

md_te = """## 5 · The genes carrying TE sequence in their exons

The coding-sequence TE events and the genes they land in, with the TE family and the gene's expression breadth.

**Which TEs end up in coding sequence.** The TE-content coding SV events (≥ 50% of the segment masked as TE; passing
events, insertions and deletions pooled) against the TE-content SV events at every other location (UTR, intron,
promoter, intergenic; the content models' location cascade, `sv_event_classes.csv` `loc`). TE family = the family
covering most of the segment (RepeatMasker with RepBase, `graffite/sv_repeat_class_events.csv`; library entries of one
family merged, as in `sv_insertion_cargo_repeatmasker.ipynb` §7, whose superfamily colours are used here). **a** share of
each superfamily, coding vs elsewhere (Fisher's exact test per superfamily, no correction); **b** the 15 commonest
families among the coding TE events, bar = % of coding TE events, tick = % of TE events elsewhere; **c** segment size by
superfamily, coding events as points (filled = insertion, open = deletion) over the distribution elsewhere (box)."""

code_te = r"""
T=GN[GN.hit_TE].copy()
print(f"genes with a TE-content coding SV: {len(T)}; with an LTR (Copia/Gypsy) one: {int(GN.hit_LTR.sum())}")
print("\nfamily class of these genes:"); print(T.family.value_counts().to_string())
print("\nexpression class of these genes:"); print(T.expr_class.value_counts().to_string())
fams=T.families.fillna("").str.split(";").explode()
fams=fams[fams.str.len()>0].map(lambda f: re.sub(r"(_I|-I|_LTR|-LTR|LTR|_INT)$","",re.sub(r"_AT\dTE\d+$","",f)))
print("\nmost frequent TE families among the genes' coding SVs (any content):"); print(fams.value_counts().head(12).to_string())
on=T[T.families.fillna("").str.contains("ATCOPIA78")]
print(f"\ngenes with an ONSEN (ATCOPIA78) coding SV: {len(on)}")
print(on[["gene","name","cds_len","n_events","frac_expr","family"]].sort_values("frac_expr",ascending=False).to_string(index=False))
# ---- which TEs end up in coding sequence: TE-content events in CDS vs at every other location ----
from scipy.stats import fisher_exact
SFG={"RC/Helitron":"Helitron","LTR/Copia":"LTR/Copia","LTR/Gypsy":"LTR/Gypsy","LINE/L1":"LINE/L1","DNA/MULE-MuDR":"MuDR","DNA/MuDR":"MuDR",
     "DNA/PIF-Harbinger":"PIF-Harbinger","DNA/Harbinger":"PIF-Harbinger","DNA/hAT":"hAT","DNA/HAT":"hAT","DNA/CMC-EnSpm":"CACTA","DNA/En-Spm":"CACTA"}
GORD=["Helitron","LTR/Copia","LTR/Gypsy","LINE/L1","MuDR","PIF-Harbinger","hAT","CACTA","other TE"]
SC_={"Helitron":"#B04A00","LTR/Copia":"#1F4E79","LTR/Gypsy":"#4E81BD","LINE/L1":"#2F6B3A","MuDR":"#8B6BA8","PIF-Harbinger":"#C9A227",
     "hAT":"#8C564B","CACTA":"#D17FB0","other TE":"#BDBDBD"}          # sv_insertion_cargo_repeatmasker.ipynb's superfamily colours
EC=pd.read_csv(f"{G}/sv_event_classes.csv"); EC=EC[EC.passes.astype(bool)&EC.te]
EV=pd.read_csv(f"{G}/graffite/sv_repeat_class_events.csv",usecols=["rep_key","top_family","top_superfamily","top_div"]).rename(columns={"rep_key":"key"})
EC=EC.merge(EV,on="key",how="left"); assert EC.top_family.notna().all(), "TE events without a family"
EC["fam"]=EC.top_family.map(lambda f: re.sub(r"(_I|-I|_LTR|-LTR|LTR|_INT)$","",re.sub(r"_AT\dTE\d+$","",str(f))))
EC["sf"]=EC.top_superfamily.map(SFG).fillna("other TE"); EC["in_cds"]=EC["loc"]=="cds"
CD,OT=EC[EC.in_cds],EC[~EC.in_cds]
fig,ax=plt.subplots(1,3,figsize=(17,5.2),gridspec_kw=dict(width_ratios=[1,1.05,1.25],wspace=0.55))
# (a) superfamily share, coding vs elsewhere
a=ax[0]; style(a,axis="x"); rows=[]; y=np.arange(len(GORD))[::-1]
for i,g in enumerate(GORD):
    nc,no=int((CD.sf==g).sum()),int((OT.sf==g).sum()); pc,po=100*nc/len(CD),100*no/len(OT)
    orr,p=fisher_exact([[nc,len(CD)-nc],[no,len(OT)-no]])
    a.barh(y[i]+0.19,pc,height=0.36,color=SC_[g]); a.barh(y[i]-0.19,po,height=0.36,color=SC_[g],alpha=0.35)
    a.annotate(f"{nc}   p = {p:.1g}",xy=(max(pc,po),y[i]),xytext=(4,0),textcoords="offset points",va="center",fontsize=6.8,color="0.3")
    rows.append(dict(superfamily=g,n_cds=nc,pct_cds=pc,n_elsewhere=no,pct_elsewhere=po,ratio=pc/po if po else np.nan,odds_ratio=orr,fisher_p=p))
a.set_yticks(y); a.set_yticklabels(GORD,fontsize=8); a.set_xlabel("% of TE-content SV events"); a.set_xlim(0,a.get_xlim()[1]*1.25)
a.legend(handles=[plt.Rectangle((0,0),1,1,color="0.35"),plt.Rectangle((0,0),1,1,color="0.35",alpha=0.35)],
         labels=[f"coding (n = {len(CD)})",f"elsewhere (n = {len(OT):,})"],fontsize=7,loc="lower right")
a.annotate("a",xy=(-0.3,1.02),xycoords="axes fraction",fontsize=11)
# (b) the commonest families in coding sequence
a=ax[1]; style(a,axis="x"); top=CD.fam.value_counts().head(15); y=np.arange(len(top))[::-1]
fsf=CD.groupby("fam").sf.agg(lambda v:v.mode().iloc[0]); pel=100*OT.fam.value_counts()/len(OT)
a.barh(y,100*top.to_numpy()/len(CD),color=[SC_[fsf[f]] for f in top.index],height=0.66)
a.scatter(pel.reindex(top.index).fillna(0).to_numpy(),y,marker="|",s=160,color="0.1",linewidths=1.6,zorder=3,label="% of TE events elsewhere")
for yi,(f,n) in zip(y,top.items()): a.annotate(f"{n}",xy=(100*n/len(CD),yi),xytext=(4,0),textcoords="offset points",va="center",fontsize=6.8,color="0.3")
a.set_yticks(y); a.set_yticklabels(top.index,fontsize=7.6); a.set_xlabel("% of coding TE-content SV events"); a.legend(fontsize=7,loc="lower right")
a.annotate("b",xy=(-0.42,1.02),xycoords="axes fraction",fontsize=11)
# (c) size by superfamily: coding events over the distribution elsewhere
a=ax[2]; style(a,axis="y"); rng_=np.random.default_rng(0); SR=[]
for i,g in enumerate(GORD):
    o=np.log10(OT.size_bp[OT.sf==g].to_numpy()); c=CD[CD.sf==g]
    if o.size: a.boxplot(o,positions=[i],widths=0.6,showfliers=False,patch_artist=True,boxprops=dict(facecolor="0.92",edgecolor="0.6"),
                         medianprops=dict(color="0.4"),whiskerprops=dict(color="0.6"),capprops=dict(color="0.6"),manage_ticks=False)
    for kd,fc in (("ins",SC_[g]),("del","white")):
        cc=c[c.kind==kd]; a.scatter(i+rng_.uniform(-0.2,0.2,len(cc)),np.log10(cc.size_bp),s=16,facecolor=fc,edgecolor=SC_[g],linewidth=0.9,alpha=0.85,zorder=3)
    SR.append(dict(superfamily=g,n_cds=len(c),median_bp_cds=c.size_bp.median() if len(c) else np.nan,median_bp_elsewhere=np.median(10**o) if o.size else np.nan,
                   median_div_cds=c.top_div.median() if len(c) else np.nan,pct_ins_cds=100*(c.kind=="ins").mean() if len(c) else np.nan))
a.set_xticks(range(len(GORD))); a.set_xticklabels(GORD,rotation=35,ha="right",fontsize=7.6)
a.set_yticks([2,3,4,5]); a.set_yticklabels(["100 bp","1 kb","10 kb","100 kb"]); a.set_ylabel("SV segment size")
a.legend(handles=[plt.Line2D([],[],marker="o",ls="",mfc="0.35",mec="0.35",label="coding, insertion"),plt.Line2D([],[],marker="o",ls="",mfc="white",mec="0.35",label="coding, deletion"),
                  plt.Rectangle((0,0),1,1,fc="0.92",ec="0.6",label="elsewhere")],fontsize=7,loc="upper right")
a.annotate("c",xy=(-0.18,1.02),xycoords="axes fraction",fontsize=11)
save(fig,"cdsgenes_te_families",nb=True); plt.show()
print(f"\nTE-content SV events (passing): coding {len(CD)}, elsewhere {len(OT):,}")
print("\nSUPERFAMILY, coding vs elsewhere (Fisher's exact, two-sided, uncorrected):"); print(pd.DataFrame(rows).round(3).to_string(index=False))
print("\nTOP FAMILIES in coding TE events:"); print(pd.DataFrame(dict(n_cds=top,pct_cds=(100*top/len(CD)).round(1),pct_elsewhere=pel.reindex(top.index).fillna(0).round(2),
      superfamily=fsf.reindex(top.index),median_bp=CD.groupby("fam").size_bp.median().reindex(top.index),
      median_div=CD.groupby("fam").top_div.median().reindex(top.index).round(1))).to_string())
print("\nSIZE by superfamily:"); print(pd.DataFrame(SR).round(1).to_string(index=False))
"""

md_evo = """## 6 · TE-like genes, or fast-evolving genes?

Two ideas for why coding SVs can reach ≥ 2 carriers of the minor allele in these genes. **TE-like**: the "genes" are partly TE themselves,
so an SV in them is a TE event rather than damage to a host gene. **Fast-evolving**: the genes are under weak
constraint and turn over quickly, so coding sequence there tolerates change. Both are measured per gene
(`_cds_gene_evolution.py` → `cds_gene_evolution.csv`), against length-matched genes as above.

- **What the exclusion removed.** The TE-derived "protein-coding" genes (Definitions) are no longer genes for
  location, so a passing SV event whose flanking bases fall in their coding sequence counts as intergenic, TE,
  promoter or UTR instead of coding.
- **TE-like, among the genes that remain:** a partial match to a curated TE protein (`te_prot_cov` > 0, below the
  50% that would make the gene TE-derived), some coding sequence inside annotated TE (`cds_frac_in_te` > 0), and the
  TE density around the gene (share of ± 2 kb and ± 50 kb covered by TAIR10 TEs; the second is high in the
  pericentromeric regions).
- **Fast-evolving:** nucleotide diversity among the 231 founders at nonsynonymous (πN) and synonymous (πS) sites
  (Nei–Gojobori sites on the `.1` gene models from the one coding-site annotation `_coding_sites.py`, where a base in
  two genes' CDS is left out; SNPs called in ≥ 90% of founders), and πN/πS, the classic measure of how
  much protein change a gene tolerates. Polymorphism, not divergence: there is no outgroup.

**a** each measure for the hit genes against length-matched genes (log2 observed / expected; filled = p < 0.05).
**b** πN/πS of hit genes, all other genes and the excluded TE-derived genes (genes with πS > 0). **c** share of hit
genes that are TE-like (any of the two protein / CDS signals), fast-evolving (πN/πS above the 90th percentile of all
genes) or both, against the length-matched expectation (ticks)."""

code_evo = r"""
EV,GE,q90=load_evolution(G,GN); MEAS=evo_measures(GE); CLS=evo_classes(GE)
RV=pd.read_csv(f"{G}/cds_matched_evolution.csv"); RC=pd.read_csv(f"{G}/cds_matched_evolution_classes.csv")
COL={"any coding SV":"0.25","TE content":"#B04A00","non-TE content":"#4A6FA5"}
fig,axs=plt.subplots(1,3,figsize=(15,4.2),gridspec_kw=dict(width_ratios=[1.15,1,1],wspace=0.45))
a=axs[0]; style(a,axis="x"); a.axvline(0,color="0.4",lw=1,ls="--"); y=np.arange(len(MEAS))
for k,(lab,_) in enumerate(SETS3):
    d=RV[RV.set==lab].set_index("measure").loc[[m for m,_ in MEAS]]
    a.scatter(np.log2(d.ratio),y+(k-1)*0.22,s=34,color=COL[lab],facecolors=[COL[lab] if p<0.05 else "white" for p in d.p],
              linewidths=1.3,label=lab,zorder=3)
a.set_yticks(y); a.set_yticklabels([m for m,_ in MEAS],fontsize=8); a.set_ylim(len(MEAS)-0.5,-0.5)
a.set_xlabel("log2 (hit genes / length-matched genes)",fontsize=8.5); a.legend(fontsize=7.2,frameon=False,loc="lower right")
a.annotate("a",xy=(-0.42,1.02),xycoords="axes fraction",fontsize=11)
a=axs[1]; style(a,axis="both"); bins=np.linspace(0,3,61)
for lab,m,c,ls in (("hit genes",GE.hit,"0.15","-"),("other genes",~GE.hit,"0.6","-")):
    v=GE.loc[m&(GE.pi_syn>0),"pnps"].clip(upper=3); a.hist(v,bins=bins,density=True,histtype="step",color=c,lw=1.7,ls=ls,label=f"{lab} (median {v.median():.2f})")
v=EV.loc[EV.te_gene&(EV.pi_syn>0),"pnps"].clip(upper=3)
a.hist(v,bins=bins,density=True,histtype="step",color="#B04A00",lw=1.4,ls="--",label=f"TE-derived genes, excluded (median {v.median():.2f})")
a.axvline(1,color="0.4",lw=0.8,ls=":"); a.set_xlabel("πN / πS among the 231 founders (clipped at 3)",fontsize=8.5); a.set_ylabel("density",fontsize=8.5)
a.legend(fontsize=7,frameon=False); a.annotate("b",xy=(-0.14,1.02),xycoords="axes fraction",fontsize=11)
a=axs[2]; style(a,axis="y"); x=np.arange(len(CLS))
for k,(lab,_) in enumerate(SETS3):
    d=RC[RC.set==lab].set_index("cls").loc[[c for c,_ in CLS]]
    a.bar(x+(k-1)*0.27,100*d.obs,width=0.25,color=COL[lab],label=lab)
    a.scatter(x+(k-1)*0.27,100*d.exp,marker="_",s=140,color="0.05",zorder=4,label="length-matched" if k==0 else None)
a.set_xticks(x); a.set_xticklabels([c.replace(" only","\nonly") for c,_ in CLS],fontsize=8); a.set_ylabel("% of hit genes",fontsize=8.5)
a.legend(fontsize=7,frameon=False); a.annotate("c",xy=(-0.14,1.02),xycoords="axes fraction",fontsize=11)
save(fig,"cdsgenes_te_like_fast_evolving",nb=True); plt.show()
print(f"fast-evolving = pi_N/pi_S above the 90th percentile of all genes ({q90:.2f}); TE-like = partial TE-protein match or CDS partly in TE\n")
print("HIT GENES vs LENGTH-MATCHED GENES"); print(RV.assign(obs=RV.obs.round(4),exp=RV.exp.round(4),ratio=RV.ratio.round(2)).to_string(index=False))
print("\nGENE CLASSES (% of hit genes vs length-matched)"); print(RC.assign(obs=(100*RC.obs).round(1),exp=(100*RC.exp).round(1)).to_string(index=False))
print("\nmedian pi_N/pi_S (genes with pi_S > 0): hit {:.3f}, other {:.3f}, TE-derived (excluded) {:.3f}".format(
      GE.loc[GE.hit&(GE.pi_syn>0),"pnps"].median(),GE.loc[~GE.hit&(GE.pi_syn>0),"pnps"].median(),EV.loc[EV.te_gene&(EV.pi_syn>0),"pnps"].median()))
F=GE[GE.hit&(GE.pi_syn>0)].groupby("family").pnps.agg(["size","median"]).sort_values("median",ascending=False)
B_=GE[(GE.pi_syn>0)].groupby("family").pnps.median().rename("all genes")
print("\npi_N/pi_S by gene family, hit genes vs all genes (median)"); print(F.join(B_).round(3).to_string())
print(f"\ngenes with no segregating coding SNP called in >= 90% of founders: hit {100*((GE.n_syn+GE.n_nonsyn)[GE.hit]==0).mean():.1f}%, "
      f"other {100*((GE.n_syn+GE.n_nonsyn)[~GE.hit]==0).mean():.1f}%")
"""

md_read = """## 7 · Reading it

**Genes that carry a coding SV are much less expressed than other genes, most of all with TE content (§1).** With
every sample counted (zeros included) and measured in founders without the event's minor allele, their mean log2
expression in 1001 Genomes rosettes is 1.30 against 2.89 for genes without a coding SV (1.58 log2, about 3-fold lower;
Mann–Whitney p = 2e-110); over all non-MU samples 1.28 against 2.87, and −1.57 against length-matched genes, so it is not
because they are longer. It is strongest for TE content: 77% of genes with a TE-content coding SV are barely expressed
(< 1 log2; median 0.05), against 57% of genes with only non-TE coding SVs (median 0.46) and 30% of genes without a
coding SV (TE vs non-TE p = 2e-7, not length-matched). Coding SVs, and TE insertions above all, sit mostly in genes
that are off in rosettes.

**Within a gene, a TE in the exon halves its expression (§2).** Expression is counted on Col-0 gene models, so this is
the change in the gene's activity relative to the reference. The informative pairs are those where the gene is on
(≥ 1 log2) in the founders that match the reference. There, with kinship in the model, a **TE** insertion in the exon
lowers the gene's expression by 0.98 log2 (about 2-fold; 62 pairs, lower in 73%, p = 1e-7), while other coding
insertions barely change it (−0.11 log2, 136 pairs, p = 0.10). Insertions are the like-for-like comparison, since both
sides carry the whole Col-0 gene. Deletions of non-TE sequence are lower (−0.52 log2, 185 pairs, p = 3e-9), partly
because their founders lack part of the gene and lose reads for that reason alone; only 1 TE deletion qualifies. In 7 of
the 46 TE-insertion pairs where the gene is clearly on (≥ 2 log2) it is effectively off (< 1 log2) in the carriers.
Most TE-insertion pairs (192 of 254) are genes that are off in every founder and carry no information; pooled with them
the TE-insertion effect is −0.20 log2. This mirrors the burden model, where TE in coding
sequence is the fitness-costly class and its term is almost all insertions. The pairs share founders and events, so
the p-values are approximate.

**They sit in fast-evolving, structurally variable families (§3).** F-box genes carry 3.1× more coding SVs than
length-matched expectation (94 genes; 3.9× for TE-content SVs). Receptor-like kinase / LRR genes carry 1.6× (33
genes, p = 0.008; 2.6× for TE content). NLRs trend the same way but are few (8 genes, p = 0.11). Genes with no
functional name are over-represented and characterised genes under-represented.

**GO (§4): mostly annotation depth, plus signalling.** Hit genes are less annotated: 53% carry any plant-slim GO term
(59% expected), with 1.9 terms per gene (2.8 expected). Matched on length alone, 27 of 32 slim terms look depleted (17
with q < 0.05), an artefact of that depth. Matched on length and annotation depth, three terms pass q < 0.05:
**signal transduction** and **cell communication** are enriched (1.6×, q = 0.036; largely the receptor-kinase genes of §3)
and **transport** is depleted (0.6×, q = 0.048). These are modest (about 48 and 34 hit genes) and sit near the
threshold, so their q depends on the null's random draws; the 20,000 draws per null fix it.

**Fast-evolving, more than TE-like (§6).** Among the genes that remain once the TE-derived genes are out of the gene
models, hit genes are clearly **fast-evolving**: their nonsynonymous diversity among the founders is 2.3× that of
length-matched genes while synonymous diversity is only 1.2×, so πN/πS is higher (median 0.44 against 0.21 for other
genes; 17% above 1, against 9% expected). That is close to the excluded TE-derived genes (median 0.51), and it holds
within every gene family (F-box 0.65 against 0.48 for all F-box genes; uncharacterised 0.81 against 0.41), so it is not
only the family mix. They are **TE-like only at the margin**: 2.6% have a partial match to a TE protein (2.6× expected)
and 8.4% have some coding sequence inside annotated TE (1.9×), and the TE density around them is barely higher (1.1–1.2×).
TE-content coding SVs show the strongest TE-protein enrichment (3.8×), but even for them 71% of hit genes are neither
TE-like nor in the top 10% of πN/πS (85% expected). So coding SVs sit mostly in ordinary host genes that tolerate
protein change, not in hidden TE genes. Caveats: diversity is measured only from SNPs called in ≥ 90% of founders,
and hit genes are almost all callable (0.2% without such a SNP, against 10.5% of other genes); SNP calls near an SV
could be inflated, though that would raise πS as well as πN; and polymorphism is not divergence (no outgroup).

**What this says about the burden puzzle.** Coding SVs reach ≥ 2 carriers of the minor allele mostly in genes where disrupting
or losing coding sequence is tolerated in a standard rosette: genes not expressed there, in families known
for presence/absence variation. That fits purifying selection having already cleared coding SVs from
broadly expressed genes. It also sharpens the question of where the fitness cost comes from. Either these
genes matter in the field, in other tissues or conditions (F-box and receptor-kinase genes are often
induced by stress or pathogens), or the coding burden marks something correlated with carrying many such
SVs, such as overall divergence. The direct test is to split the coding burden by expression class in the
model and see which part carries the cost.

**Limits.** One tissue (rosettes) in one condition, so "silent" means silent there, not non-functional.
Families are keyword classes on gene names, an approximation. Every test is length-matched but not
otherwise adjusted, for example for local recombination or gene-cluster membership."""

if __name__ == "__main__":
    build("sv_cds_genes.ipynb", [
        new_markdown_cell(md_title), new_markdown_cell(definitions("frame", "unit", "pa", "region", "content", "filter")), new_code_cell(code_setup), new_code_cell(code_load),
        new_markdown_cell(md_q1), new_code_cell(code_q1),
        new_markdown_cell(md_q2), new_code_cell(code_q2),
        new_markdown_cell(md_fam), new_code_cell(code_fam),
        new_markdown_cell(md_go), new_code_cell(code_go),
        new_markdown_cell(md_te), new_code_cell(code_te),
        new_markdown_cell(md_evo), new_code_cell(code_evo),
        new_markdown_cell(md_read),
    ])
