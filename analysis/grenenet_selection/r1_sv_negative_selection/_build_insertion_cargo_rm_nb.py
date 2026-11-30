#!/usr/bin/env python
"""Build and execute `notebooks/sv_insertion_cargo_repeatmasker{VSUF}.ipynb`: what is in the SV sequence, and the paper
figures `paper_figures/sv_classes/` (sv_classification, sv_class_composition) and `paper_figures/sv_insertion_genes/`
(te_genes_in_insertions).

Every SV event of the panel version (KMATE_PANEL, `lib.py`: arch3v2 by default since 2026-10-22, or arch3) described by its TE content
and gene content and the 8 classes built from them. The notebook reads the master tables of the SV classification layer
(`TE_CLASSIFICATION_PIPELINE.md`) and re-derives none of them:

  lib.SV_ADAPTIVE (results/sv_adaptive{VSUF}/)
    sv_event_catalog.csv                  events: kind, size, carriers, call rate, location (`context`), `passes`
    sv_event_gcargo.csv                   the 8 classes (`cls`), gene content (`gene_kind`, `gene_called`)
    sv_event_classes.csv                  `replacement` (large replacements, counted at the end of 1c)
    graffite/sv_repeat_class_{records,events}.csv   TE content per record / event
    graffite/mask/chunk_*/repeatmasker_dir/indels.fa.out   raw RepeatMasker hits (section 4.3)
    asm_genes/insertion_asm_genes{,_long}_Chr*.csv  carrier-assembly gene calls (section 4 detail)
    helixer_only_proteins.csv             protein class of every Helixer-only model
    sections 6, 7.2, 7.3 only, built when all exist: sv_event_polarity.csv, sv_founder_presence.npz,
      founder_burden_event.csv, onestage_all/kinship.csv (and arch3_event_map.npz, the panel's var_pa via
      lib.var_pa_prefix, r3_persite_gwas/results/sv_snp_ld_v2/longread_founders_78.txt)
  lib.TE_DERIVED_GENES                    TE-derived TAIR10 genes (`te_gene`), panel-independent
  class thresholds TE_FLOOR, SIMPLE_MIN   imported from `_sv_gcargo_classes.py` and written into the notebook
  panel-independent: TAIR GO names (r2_gea_nonsnp/phase1_replication/results/cache/tair.gaf.gz, 4.2) and the 1001G+
    Helixer GFFs (4.3)

Outputs: the notebook; working plots in results/sv_adaptive{VSUF}/plots/ and notebooks/plots{VSUF}/; the three paper
figures in notebooks/paper_figures/ only under PAPER_PANEL (arch3v2, the panel the paper figures moved to on 2026-10-21; under
another panel they go to notebooks/plots{VSUF}/paper_figures/, so a rerun cannot overwrite the paper's files).

Env: basic. Usage, on a compute node, from anywhere:
    KMATE_PANEL=arch3v2 python r1_sv_negative_selection/_build_insertion_cargo_rm_nb.py
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
import lib                                                                   # noqa: E402  (KMATE_PANEL guard)
from _main_fig_common import build, new_markdown_cell, new_code_cell        # noqa: E402
from _nb_definitions import definitions                                     # noqa: E402
from _sv_gcargo_classes import TE_FLOOR, SIMPLE_MIN                          # noqa: E402  the class thresholds: one source

PAPER_PANEL = "arch3v2"                     # the panel whose figures go to notebooks/paper_figures/
SA = lib.SV_ADAPTIVE
lib.check_version_dir(SA, "SV layer")
NBPLOTS = f"{lib.GEA}/notebooks/plots{lib.VSUF}"
lib.check_version_dir(NBPLOTS, "notebook plots")
# sections 6, 7.2 and 7.3 need tables that only some panel versions have (their producers are not panel-aware yet)
CLIMATE_INPUTS = ["sv_event_polarity.csv", "sv_founder_presence.npz", "founder_burden_event.csv", "onestage_all/kinship.csv"]
HAS_CLIMATE = all(os.path.exists(f"{SA}/{f}") for f in CLIMATE_INPUTS)

VARPA = {c: lib.var_pa_prefix(c) for c in ("Chr1", "Chr2", "Chr3", "Chr4", "Chr5")}
code_setup = f'''import os, sys, glob
import numpy as np, pandas as pd, matplotlib as mpl, matplotlib.pyplot as plt
from scipy import stats
from IPython.display import Markdown, display
plt.rcParams.update({{"figure.dpi":120,"font.size":8,"axes.linewidth":0.6,"savefig.bbox":"tight","legend.frameon":False}})
# written by _build_insertion_cargo_rm_nb.py from lib.py (KMATE_PANEL) and _sv_gcargo_classes.py
PANEL={lib.PANEL!r}; GSROOT={lib.GEA!r}
G={SA!r}  # the panel version's SV layer
TE_DERIVED={lib.TE_DERIVED_GENES!r}  # panel-independent
VARPA={VARPA!r}  # var_pa prefixes (7.3)
TE_FLOOR, SIMPLE_MIN = {TE_FLOOR!r}, {SIMPLE_MIN!r}  # the class thresholds of _sv_gcargo_classes.py
NBPLOTS={NBPLOTS!r}
os.makedirs(f"{{G}}/plots",exist_ok=True); os.makedirs(NBPLOTS,exist_ok=True)
sys.path.insert(0,f"{{GSROOT}}/notebooks"); sys.path.insert(0,f"{{GSROOT}}/genes/convergence")
import plot_theme as TH, paper_style as PS
if PANEL!={PAPER_PANEL!r}: PS.OUT=f"{{NBPLOTS}}/paper_figures"  # the paper's files are made from {PAPER_PANEL} only
def style(a,axis="x"):
    a.set_axisbelow(True); a.grid(color="0.9",lw=0.6,axis=axis)
    for s_ in a.spines.values(): s_.set_visible(False)
def save(fig,name,nb=False):
    for d in ([f"{{G}}/plots"]+([NBPLOTS] if nb else [])):
        fig.savefig(f"{{d}}/{{name}}.png",dpi=200,bbox_inches="tight"); fig.savefig(f"{{d}}/{{name}}.pdf",bbox_inches="tight")
RD={{}}  # numbers quoted in "Reading it", filled by each section
print(f"panel {{PANEL}}; SV layer {{G}}; paper figures -> {{PS.OUT}}")
'''

md_p2 = """## 1a · TE content: RepeatMasker with GraffiTE's settings

Every SV record of the panel (|ALT − REF| ≥ 50 bp; the records per kind are printed below, the events in 1c) is
masked for TE sequence. The
SVs come from the 135-assembly minigraph-cactus pangenome (82 1001G+, 53 from Lian et al. 2024), decomposed into
biallelic records. The full route, with every script, is in `r1_sv_negative_selection/TE_CLASSIFICATION_PIPELINE.md`.

**1. The sequence.** An insertion has no TAIR10 coordinates: the reference can say where it landed, never what it
contains. So the sequence classified is the allele itself, from the VCF: the whole ALT of an insertion, the whole
REF of a deletion (`_te_mask_prep.py`).

**2. The library: RepBase 31.09 `athrep.ref`**, 1,136 *A. thaliana* consensus sequences (headers converted to
RepeatMasker's `>name#Class/Superfamily`; three entries with a family name in the class field passed through as
`Unknown`). Dfam has no *A. thaliana* families. Of the libraries benchmarked in `te_library_choice.ipynb` (the
masked shares are printed there), RepBase masks clearly more of the burden model's SV sequence than the TAIR10
families, and adding the TAIR10 families to RepBase adds little while doubling the masking of protein-coding
sequence, so RepBase is used alone. A
Col-0-derived library would also miss families absent from Col-0, which is exactly where an excess of insertions in
some founders could hide.

**3. Masking.** RepeatMasker 4.2 inside the GraffiTE container, with GraffiTE's settings: slow mode (`-s`) and
low-complexity masking on (with it off, TE consensus sequences claim microsatellites). One run covers every record
(`_submit_te_mask.sh`). GraffiTE itself is not used for the masking, because it skips the records `bcftools` does not
type as indels (the replacement records, whose share is printed below); it is run separately, only for its TSD search
(`tsd_status` in the tables; not used in this notebook).

**4. From hits to a TE fraction.** From the raw RepeatMasker hits, per allele:

- coverage is the **union** of hit intervals, so an LTR element reported as separate 5′ LTR, internal and 3′ LTR
  hits is counted **once**, and overlapping hits are not double counted;
- only **TE classes** count towards the TE fraction; `Simple_repeat`, `Low_complexity` and `Satellite` are measured
  separately (`span_simple`);
- **family** is the TE family covering the most of the allele.

GraffiTE's own span (OneCodeToFindThemAll) is not used: OneCode emits no Helitron copies, the commonest superfamily
here.

**Replacement records.** Some records are not a pure gain or loss: the HPRC decomposition calls them `COMPLEX` (the
ALT path replaces reference nodes), or they swap one reference base. For these the classified sequence is the whole
longer allele, including what replaces the other allele. They are flagged (`repl`), and section 5 shows them
separately.

The TE fraction is what 1c cuts into the TE-content axis: mostly TE (≥ 0.5), partly TE (≥ 0.1) and, for sequences
with less than 10% TE, simple repeat (≥ 50% simple repeat / low complexity) or nothing identified. Keeping a fraction rather than a label separates an SV that *is* a
mobile element from one that carries a piece of one, and makes the loss of power on short sequences visible as a
gradient (section 5)."""

code_load = r'''# the TE classification of every SV record (TE_CLASSIFICATION_PIPELINE.md)
R=pd.read_csv(f"{G}/graffite/sv_repeat_class_records.csv")
for k,d in (("insertions",R[R.kind=="ins"]),("deletions",R[R.kind=="del"])):
    print(f"{k}: {len(d):,} records, {d.seq_len.sum()/1e6:.1f} Mb classified; masked as TE {d.te_bp.sum()/1e6:.1f} Mb "
          f"({100*d.te_bp.sum()/d.seq_len.sum():.1f}%); simple repeat / low complexity / satellite {(d.span_simple*d.seq_len).sum()/1e6:.1f} Mb")
repl=(R.hprc_type=="COMPLEX")|(R.unshared_bp>0)
print(f"replacement records (COMPLEX, or a swapped base): {int(repl.sum()):,} ({100*repl.mean():.1f}%)")
'''



md_size = """# 5 · TE content against SV length

Insertions and deletions pooled. Short sequences carry less of an element and also give an alignment search less to
work with, so TE content and length are related for both a biological and a methodological reason, and the two
cannot be fully separated. **a** the classes per size bin (SV events); **b** the mean fraction masked as TE (the graded
measure behind the classes) along SV size. Replacement records (the classified allele replaces some sequence of the
other, 1a) are compared with clean ones in the table."""

code_size = r"""EVT["szbin"]=pd.cut(EVT.size_bp,[0,100,300,1000,3000,10000,10**9],labels=["<100","100-300","300-1k","1k-3k","3k-10k",">10k"])
fig,axs=plt.subplots(1,2,figsize=(13.0,3.6),gridspec_kw=dict(wspace=0.30,width_ratios=[1.2,1]))
a=axs[0]; style(a,axis="y"); ct=pd.crosstab(EVT.szbin,EVT.cls,normalize="index").reindex(columns=IC).fillna(0)*100
x=np.arange(len(ct)); bot=np.zeros(len(ct))
for c in IC:
    a.bar(x,ct[c],bottom=bot,color=ICC[c],width=0.72,edgecolor="white",lw=0.4,label=c); bot+=ct[c].to_numpy()
for i,n in enumerate(EVT.szbin.value_counts().reindex(ct.index)): a.annotate(f"n={n:,}",xy=(i,101),ha="center",fontsize=6.4,color="0.35")
a.set_xticks(x); a.set_xticklabels(ct.index,fontsize=8); a.set_ylim(0,106); a.set_ylabel("% of SV events in that size bin",fontsize=8.5)
a.set_xlabel("SV size (bp)",fontsize=8.5); a.legend(fontsize=6.4,ncol=1,loc="center left",bbox_to_anchor=(1.0,0.5),frameon=False)
a.annotate("a",xy=(0,1.06),xycoords="axes fraction",fontsize=8.6,color="0.3")
a=axs[1]; style(a,axis="both")
b=EVT[EVT.size_bp>0].copy(); b["lg"]=np.log10(b.size_bp)
m=b.groupby(pd.qcut(b.lg,30,duplicates="drop"),observed=True).agg(x=("lg","median"),y=("span_te","mean"))
a.plot(10**m.x,m.y,color="#B04A00",lw=1.8); a.scatter(10**m.x,m.y,s=16,color="#B04A00",zorder=3)
a.set_xscale("log"); a.set_xlabel("SV size (bp)",fontsize=8.5); a.set_ylabel("mean fraction masked as TE",fontsize=8.5); a.set_ylim(0,1)
a.annotate("b",xy=(0,1.06),xycoords="axes fraction",fontsize=8.6,color="0.3")
save(fig,"cargorm_size",nb=True); plt.show()
print("SV EVENTS BY SIZE: mean TE fraction and % in each class\n")
t=ct.copy(); t.insert(0,"mean_te_frac",EVT.groupby("szbin",observed=True).span_te.mean()); t.insert(0,"n",EVT.szbin.value_counts().reindex(t.index))
print(t.round(1).to_string())
print("\n% in the TE class, CLEAN records vs REPLACEMENT records (the class of a replacement describes the whole ALT,")
print("including the sequence that replaces reference)\n")
rp_=(EVT.assign(te=EVT.cls=="TE").pivot_table(index="szbin",columns="repl",values="te",aggfunc=["size","mean"],observed=True)
      .set_axis(["n clean","n replacement","% TE clean","% TE replacement"],axis=1)
      .assign(**{"% TE clean":lambda d:(100*d["% TE clean"]).round(1),"% TE replacement":lambda d:(100*d["% TE replacement"]).round(1)}))
print(rp_.to_string())
RD.update(size_cls=ct,size_repl=rp_)
"""

md_fam = """# 7 · TE families

## 7.1 · Which families, and where they land

The TE class only (≥ 50% TE, no gene), insertions and deletions pooled: what a segment is and where it sits do not
depend on which allele Col-0 has. Family is the TE family covering the most of the event's sequence; library entries
for the same family (internal `_I`, `LTR`, and the TAIR10-copy `_AT#TE#####` versions) are merged, so ONSEN = every
`ATCOPIA78` entry. **a** the 15 commonest families; **b** the superfamily mix of the TE class at each landing site (the
burden model's cascade, as in section 3)."""

code_fam = r"""import re
def fam(f):
    f=re.sub(r"_AT\dTE\d+$","",str(f)); return re.sub(r"(_I|-I|_LTR|-LTR|LTR|_INT)$","",f)
EVT["fam"]=np.where(EVT.cls=="TE",EVT.top_family.map(fam),""); EI=EVT[EVT.kind=="ins"].copy(); ED=EVT[EVT.kind=="del"].copy()
TEc=EVT[EVT.cls=="TE"]; top=TEc.fam.value_counts().head(15)
fig,axs=plt.subplots(1,2,figsize=(12.6,4.0),gridspec_kw=dict(wspace=0.45,width_ratios=[0.8,1.2]))
a=axs[0]; style(a,axis="x"); yy=np.arange(len(top))[::-1]
a.barh(yy,100*top.to_numpy()/len(TEc),color=[GC.get(SFG.get(TEc[TEc.fam==f].top_superfamily.mode().iloc[0],""),"#BDBDBD") for f in top.index],height=0.66)
a.set_yticks(yy); a.set_yticklabels(top.index,fontsize=7.5); a.set_xlabel("% of TE-class SV events",fontsize=8.5)
a.xaxis.set_major_formatter(mpl.ticker.PercentFormatter(100,decimals=1))
a.annotate("a",xy=(0,1.04),xycoords="axes fraction",fontsize=8.4,color="0.3")
a=axs[1]; style(a,axis="x")
ct=pd.crosstab(TEc.context,TEc.tgrp,normalize="index").reindex(index=CX,columns=GORD+["other TE"]).fillna(0)*100
y=np.arange(len(CX))[::-1]; left=np.zeros(len(CX))
for c in GORD+["other TE"]:
    a.barh(y,ct[c],left=left,color=GC[c],height=0.66,edgecolor="white",lw=0.4,label=c)
    for yi,l,v in zip(y,left,ct[c]):
        if v>=7: a.text(l+v/2,yi,f"{v:.0f}",ha="center",va="center",fontsize=6.4,color="white")
    left+=ct[c].to_numpy()
a.set_yticks(y); a.set_yticklabels([f"{c}  ({int((TEc.context==c).sum()):,})" for c in CX],fontsize=7.4); a.set_xlim(0,100)
a.set_xlabel("% of TE-class SV events landing there",fontsize=8.2); a.legend(fontsize=6.4,ncol=5,loc="upper center",bbox_to_anchor=(0.5,-0.18),frameon=False)
a.annotate("b",xy=(0,1.04),xycoords="axes fraction",fontsize=8.4,color="0.3")
save(fig,"cargorm_families",nb=True); plt.show()
print(f"TE-class SV events: {len(TEc):,} ({int((TEc.kind=='ins').sum()):,} insertions, {int((TEc.kind=='del').sum()):,} deletions)\n\nTOP FAMILIES\n")
print(pd.DataFrame({"events":top,"of which deletions":TEc[TEc.fam.isin(top.index)].groupby("fam").kind.apply(lambda s:int((s=="del").sum())).reindex(top.index)}).to_string())
print("\nSUPERFAMILY MIX BY LANDING SITE (% of TE-class events)\n"); print(ct.round(1).to_string())
RD["fam_land"]=ct
"""

md_cold = """# 6 · TE content and the carriers' climate

These sections ask a question with a direction: is a TE **gain** more common in founders from cold or warm homes? So
each analysis is shown two ways, side by side:
- **Col-0 orientation**: insertions, i.e. segments absent from Col-0, with the climate of the founders carrying them
  (`carrier_bio1`), as before;
- **minor-allele presence**: every SV (insertions and deletions pooled) whose segment is the minor allele (presence
  frequency ≤ 0.5 among called founders; no other cut-off; `_sv_event_polarity.py`), with the
  climate of the founders carrying the segment (`presence_bio1`).

The two nearly coincide: Col-0 almost always carries the common allele, so the segment is the minor allele for
almost all insertions; the second group drops the insertions whose segment is the common allele and adds the
deletions whose segment is the minor allele. Direction here is frequency only (minor vs major allele); no allele is
called ancestral or derived, and TSDs are not used to define any group.

## 6.1 · Cold-origin vs warm-origin carriers

> **The trap this has to handle.** The carriers' mean origin climate is coupled to allele frequency: a singleton's
> value is one founder's origin exactly, an extreme, while a common SV averages many carriers and regresses to the
> panel mean. A naive cold/warm split pulls singletons into both tails, so any comparison between the groups is
> confounded **by construction**. The split is made **within carrier-count strata**, so the comparison is
> like-for-like, and consistency across strata is the evidence rather than the size of any single contrast.

**a**, **b** Col-0 orientation: share of insertion events in the TE class, and mean fraction masked as TE. **c**, **d**
the same for minor-allele presence, insertions and deletions pooled."""

code_cold = r"""POL=pd.read_csv(f"{G}/sv_event_polarity.csv",usecols=["key","presence_n","presence_freq","presence_bio1","maf","minor_allele","call_rate"])
EVT=EVT.merge(POL,on="key",how="left"); assert EVT.minor_allele.notna().all()
EI=EVT[EVT.kind=="ins"].copy(); ED=EVT[EVT.kind=="del"].copy()
GN_=EVT[EVT.minor_allele=="presence"].copy()                            # segment is the minor allele, pooled
SO=["1","2-3","4-7","8-20","21+"]
def coldwarm(D,ncol,bcol):
    B=D[D[bcol].notna()].copy(); B["stratum"]=pd.cut(B[ncol],[0,1,3,7,20,10**9],labels=SO)
    B["grp"]=np.where(B[bcol]<B[bcol].median(),"cold","warm")
    T=B.groupby(["stratum","grp"],observed=True).agg(n=("key","size"),pct_te=("cls",lambda s:100*(s=="TE").mean()),
                                                     mean_frac=("span_te","mean")).reset_index()
    pv=lambda v: T.pivot(index="stratum",columns="grp",values=v).reindex(SO).dropna(how="all")
    return pv("pct_te"),pv("mean_frac"),pv("n")
CW={"Col-0 orientation (insertions)":coldwarm(EI,"n_carriers","carrier_bio1"),
    "minor-allele presence (pooled)":coldwarm(GN_,"presence_n","presence_bio1")}
fig,axs=plt.subplots(1,4,figsize=(17,3.5),gridspec_kw=dict(wspace=0.38))
for i,(lab,(P,Pf,Pn)) in enumerate(CW.items()):
    for a,D,yl,L in ((axs[2*i],P,"% TE class","ac"[i]),(axs[2*i+1],Pf,"mean TE fraction","bd"[i])):
        style(a,axis="y"); x=np.arange(len(D))
        a.bar(x-0.19,D["cold"],width=0.36,color="#3B6FA0",label="cold-origin carriers"); a.bar(x+0.19,D["warm"],width=0.36,color="#C0504D",label="warm-origin carriers")
        a.set_xticks(x); a.set_xticklabels(D.index,fontsize=8); a.set_xlabel("founders carrying the segment" if i else "founders carrying the insertion",fontsize=8)
        a.set_ylabel(yl,fontsize=8.5); a.legend(fontsize=6.6,frameon=False)
        a.annotate(L,xy=(0,1.06),xycoords="axes fraction",fontsize=8.6,color="0.3")
save(fig,"cargorm_cold",nb=True); plt.show()
for lab,(P,Pf,Pn) in CW.items():
    print(f"{lab.upper()}: cold vs warm carriers within carrier-count strata (median carrier climate splits the two)\n")
    print(pd.concat({"n":Pn,"% TE class":P.round(1),"mean TE fraction":Pf.round(3)},axis=1).to_string())
    print(f"  cold > warm in {int((P['cold']>P['warm']).sum())}/{len(P)} strata on the class measure, "
          f"{int((Pf['cold']>Pf['warm']).sum())}/{len(Pf)} on the graded measure\n")
print("MINOR ALLELE (presence frequency <= 0.5 -> presence), insertions and deletions\n")
print(pd.crosstab(EVT.minor_allele,EVT.kind,margins=True).to_string())
RD["cw"]=CW
"""

md_clim = """## 6.2 · Does the TE mix shift along the carriers' climate?

Not "cold versus warm" as a split, but the whole temperature range as a gradient: among SVs carried by founders from
progressively warmer homes, does the **mix** change? The mix is the classes, with the TE class split by superfamily.

**The cleanest window is the singletons.** For an SV whose segment is carried by exactly one founder, the carrier
climate **is** that founder's home temperature: no averaging, no regression toward the panel mean.

**a** Col-0 orientation: singleton insertions. **b** minor-allele presence: singleton segments, insertions and deletions
pooled (the segment carried by one founder). **c** those singletons as lines (solid), with the Col-0
orientation dashed for the TE superfamilies.

**Bins hold equal numbers of singletons** (10 bins, each drawn at its median temperature): fixed 2 °C bins left the
cold and warm ends with 3–115 singletons, the private SVs of one or two founders. The printout gives each bin's number
of distinct home temperatures, roughly its number of founders: a bin is still the private SVs of the founders in it,
so the founder, not the SV, is the honest unit here.

⚠ A composition plot has no spare degrees of freedom: the shares sum to 100% in every bin, so one group rising forces
the others down. Read the lines, not the band thicknesses."""

code_clim = r"""EI=EVT[EVT.kind=="ins"].copy(); ED=EVT[EVT.kind=="del"].copy(); GN_=EVT[EVT.minor_allele=="presence"].copy()
ORDC=GORD+["other TE","partial TE","carries a gene","no TE"]
# equal-count bins: 10 temperature bins holding the same number of singletons each (fixed 2 C bins left the cold and
# warm ends with 3-115 singletons, one or two founders' private SVs); each bin is drawn at its median temperature
NQ=10
S1=EI[(EI.n_carriers==1)&EI.carrier_bio1.notna()].assign(t=lambda d:d.carrier_bio1)
S2=GN_[(GN_.presence_n==1)&GN_.presence_bio1.notna()].assign(t=lambda d:d.presence_bio1)
S1["tbin"]=pd.qcut(S1.t,NQ,duplicates="drop"); S2["tbin"]=pd.qcut(S2.t,NQ,duplicates="drop")
xm=lambda D:D.groupby("tbin",observed=False).t.median().to_numpy()
comp=lambda D:(pd.crosstab(D.tbin,D.tgrp,normalize="index")*100).reindex(columns=ORDC).fillna(0)
fig,axs=plt.subplots(1,3,figsize=(15.0,4.0),gridspec_kw=dict(wspace=0.34))
for a,D,L in ((axs[0],S1,"a"),(axs[1],S2,"b")):
    style(a,axis="both"); ct=comp(D); x=xm(D)
    a.stackplot(x,[ct[c] for c in ORDC],labels=ORDC,colors=[GC[c] for c in ORDC],edgecolor="white",linewidth=0.3)
    a.set_xlabel("carrier origin bio1 (C)",fontsize=8.5); a.set_ylabel("% of singleton SVs",fontsize=8.5); a.set_ylim(0,100); a.set_xlim(min(x),max(x))
    a.annotate(L,xy=(0,1.06),xycoords="axes fraction",fontsize=8.6,color="0.3")
a=axs[2]; style(a,axis="both"); c2=comp(S2); c1=comp(S1)
for c in ORDC:
    a.plot(xm(S2),c2[c],color=GC[c],lw=1.8,marker="o",ms=3.2,label=c)
    if c in GORD: a.plot(xm(S1),c1[c],color=GC[c],lw=1.0,ls=(0,(4,2)),alpha=0.8)
a.set_xlabel("carrier origin bio1 (C)",fontsize=8.5); a.set_ylabel("% of singleton SVs",fontsize=8.5); a.legend(fontsize=6.2,frameon=False,ncol=2)
a.annotate("c",xy=(0,1.06),xycoords="axes fraction",fontsize=8.6,color="0.3")
axs[0].legend(fontsize=6.0,frameon=False,loc="lower left",ncol=3)
save(fig,"cargorm_climate_gradient",nb=True); plt.show()
for lab,D in (("COL-0 ORIENTATION: singleton insertions",S1),("MINOR-ALLELE PRESENCE: singleton segments, pooled",S2)):
    ct=comp(D); n_=D.tbin.value_counts().reindex(ct.index)
    print(f"{lab} -- composition across carrier home temperature, {NQ} equal-count bins (%)\n"); t=ct.round(1); t["n"]=n_
    t["median C"]=xm(D).round(1); t["home temperatures"]=D.groupby("tbin",observed=False).t.nunique().to_numpy()   # ~ founders
    print(t.to_string()); print("  (home temperatures = distinct carrier bio1 values in the bin, a proxy for the number of founders)")
    v=ct[n_.values>=500]
    if len(v)>=2:
        print("\n  trend, coldest to warmest bin with >= 500 singletons:")
        for c in ORDC: print(f"    {c:16s} {v[c].iloc[0]:6.1f} -> {v[c].iloc[-1]:6.1f}  ({v[c].iloc[-1]-v[c].iloc[0]:+.1f})")
        RD.setdefault("trend",{})[lab]=v.iloc[-1]-v.iloc[0]
    print()
"""

md_fcomp = """## 6.3 · Does a founder's TE mix change with its home climate?

6.2 follows singletons only, because a singleton's climate is its one carrier's home. Here the unit is the **founder**:
every polymorphic SV segment a founder carries (the presence allele: an insertion's non-Col-0 allele, a deletion's Col-0
allele), common and rare alike, and that founder's composition over the same groups as 6.2 (the TE class by
superfamily; partial TE, gene-carrying and no-TE SVs). One dot per founder against its home temperature (bio1), coloured
by cohort, with a LOWESS trend per cohort. Data: `_sv_founder_presence.py` (founder × event presence, checked against
`sv_event_polarity.csv`).

**Two confounds, read before the trends.** (1) *Cohort*: the 78 long-read founders (genotyped from their own assemblies)
have more SVs called than the 153 short-read founders, possibly with a different mix, so the cohorts are drawn and tested
separately. Cohort = the cactus side of the panel (78; `longread_founders_78.txt`), **not** `is_cactus` of
`sv_origin_partition_founders.csv`, which also flags 5772 and 9947 (assemblies, but PanGenie-genotyped in the panel).
(2) *Population structure*: founders from one region are related and share SVs, so a composition difference between
cold and warm founders can be shared ancestry, not climate. This section is descriptive; it cannot separate the two."""

code_fcomp = r"""import scipy.sparse as sp
Z_=np.load(f"{G}/sv_founder_presence.npz",allow_pickle=True)
PM=sp.csr_matrix((Z_["P_data"],Z_["P_indices"],Z_["P_indptr"]),shape=tuple(Z_["P_shape"]))     # events x founders
FD=[str(x) for x in Z_["founders"]]; KZ=pd.Index(Z_["keys"])
grp_=EVT.set_index("key").tgrp.reindex(KZ); assert grp_.notna().all()
pol_=EVT.set_index("key")[["presence_n","n_called"]].reindex(KZ)
poly=((pol_.presence_n>=1)&(pol_.presence_n<=pol_.n_called-1)).to_numpy()          # segregating among called founders
GRPS=GORD+["other TE","partial TE","carries a gene","no TE"]
OH=sp.csr_matrix((np.ones(int(poly.sum())),(np.arange(int(poly.sum())),grp_[poly].map({g:i for i,g in enumerate(GRPS)}).to_numpy())),
                 shape=(int(poly.sum()),len(GRPS)))
CNT=pd.DataFrame((PM[poly].T@OH).toarray(),index=FD,columns=GRPS)                  # founders x groups: segments carried
SH=CNT.div(CNT.sum(1),axis=0)*100
FB=pd.read_csv(f"{G}/founder_burden_event.csv",dtype={"founder":str},usecols=["founder","bio1"]).set_index("founder").bio1.reindex(FD)
LR78=set(open(os.path.abspath(os.path.join(GSROOT, "r3_persite_gwas","results","sv_snp_ld_v2","longread_founders_78.txt"))).read().split())
COH=pd.Series(np.where(pd.Index(FD).isin(LR78),"long-read","short-read"),index=FD); assert (COH=="long-read").sum()==78
CCOL={"long-read":"#2F6B8F","short-read":"#B07A2A"}
from statsmodels.nonparametric.smoothers_lowess import lowess
fig,axs=plt.subplots(3,4,figsize=(15.5,9.6),sharex=True,gridspec_kw=dict(wspace=0.32,hspace=0.28))
for a,g in zip(axs.ravel(),GRPS):
    style(a,axis="both")
    for coh in ("short-read","long-read"):
        m=(COH==coh).to_numpy(); x=FB[m].to_numpy(); y=SH[g][m].to_numpy()
        a.scatter(x,y,s=9,color=CCOL[coh],alpha=0.55,lw=0,label=f"{coh} ({int(m.sum())})")
        lw_=lowess(y,x,frac=0.6); a.plot(lw_[:,0],lw_[:,1],color=CCOL[coh],lw=1.6)
    a.annotate(g,xy=(0.03,0.95),xycoords="axes fraction",ha="left",va="top",fontsize=8.2,color=GC.get(g,"0.3"))
    a.set_ylabel("% of the founder's SV segments",fontsize=7.6)
for a in axs[-1]: a.set_xlabel("founder home bio1 (C)",fontsize=8.3)
axs[0,0].legend(fontsize=6.8,loc="lower right",frameon=False)
save(fig,"cargorm_founder_te_mix_climate",nb=True); plt.show()
rows_=[]
for g in GRPS:
    r_={"group":g}
    for coh in ("long-read","short-read"):
        m=(COH==coh).to_numpy(); rho,pv=stats.spearmanr(FB[m],SH[g][m])
        r_[f"{coh} median %"]=SH[g][m].median(); r_[f"{coh} rho"]=rho; r_[f"{coh} p"]=pv
    rows_.append(r_)
print("FOUNDER TE MIX vs HOME TEMPERATURE: Spearman rho of each group's share against bio1, within each cohort")
print("(founders are related and cluster geographically, so p-values here are optimistic; read rho and the plot)\n")
print(pd.DataFrame(rows_).set_index("group").round(3).to_string())
tot_=pd.Series(np.asarray(PM[poly].sum(0)).ravel(),index=FD)
print(f"\nSV segments carried per founder (median): long-read {tot_[COH=='long-read'].median():,.0f}, short-read {tot_[COH=='short-read'].median():,.0f}")
print(f"home bio1 (median, range): long-read {FB[COH=='long-read'].median():.1f} ({FB[COH=='long-read'].min():.1f} to {FB[COH=='long-read'].max():.1f}); "
      f"short-read {FB[COH=='short-read'].median():.1f} ({FB[COH=='short-read'].min():.1f} to {FB[COH=='short-read'].max():.1f})")
"""

md_onsen = """## 7.3 · ATCOPIA78 / ONSEN

One family stands out, and it gets a section of its own because it is the only family-level signal in the dataset
and because it comes with a trap. **ATCOPIA78 is ONSEN**, the heat-activated copia retrotransposon of *Arabidopsis*.
It is present as **near-full-length, essentially undiverged** copies, and its copies are carried disproportionately by
**cold**-origin founders, the opposite of what the name suggests. ONSEN here = TE-class SV events whose family is
ATCOPIA78 (7.1), insertions and deletions pooled.

Three questions, in order of how much they could undo the result:

**(a) Is it real, or a mis-call?** Size, TE fraction and divergence say what kind of sequence it is.

**(b) Is the cold enrichment an artefact of allele frequency?** The comparison is made **within carrier-count strata**
(as 6.1), in the Col-0 orientation (insertions, their carriers) and minor-allele presence (insertions and
deletions pooled, the founders carrying the copy).

**(c) Is it one lineage, or the population?** Panel c counts the ONSEN copies each **founder** carries, pooled: the
presence allele of every ONSEN SV, an insertion's non-Col-0 allele or a deletion's Col-0 allele.

⚠ ONSEN is a retrotransposon: an ONSEN copy present in Col-0 and in most founders (a deletion with a common presence
allele) is far more likely an old insertion than a loss, whatever its frequency says."""

code_onsen = r'''import scipy.sparse as sp
from scipy import optimize
A78=EVT[EVT.fam.eq("ATCOPIA78")].copy(); BG=EVT[(EVT.cls=="TE")&~EVT.fam.eq("ATCOPIA78")]
A78["chrom"]=A78.key.str.split("|").str[0]; A78["rec"]=A78.key.str.split("|").str[1].astype(int)
print("(a) WHAT KIND OF SEQUENCE IS IT\n")
print(f"  {'':24s} {'ONSEN':>10s} {'other TE class':>15s}")
print(f"  {'SV events':24s} {len(A78):10,d} {len(BG):15,d}")
print(f"  {'  of which deletions':24s} {int((A78.kind=='del').sum()):10,d} {int((BG.kind=='del').sum()):15,d}")
for lab,col in (("median size (bp)","size_bp"),("median TE fraction","span_te"),("median divergence (%)","top_div")):
    print(f"  {lab:24s} {A78[col].median():10.3f} {BG[col].median():15.3f}")
print("\n  minor allele of the ONSEN events (by frequency only):")
print(A78.groupby(["kind","minor_allele"]).size().unstack(fill_value=0).to_string())
def strata(D,ncol,bcol):
    B2=D[D[bcol].notna()].copy(); B2["stratum"]=pd.cut(B2[ncol],[0,1,3,7,20,10**9],labels=SO); B2["is78"]=B2.fam.eq("ATCOPIA78")
    B2["grp"]=np.where(B2[bcol]<B2[bcol].median(),"cold","warm"); rows=[]
    for s,g in B2.groupby("stratum",observed=True):
        g78=g[g.is78]
        if len(g78)<10: continue
        rows.append(dict(stratum=str(s),n=len(g78),pct78=100*(g78.grp=="cold").mean(),pctrest=100*(g[~g.is78].grp=="cold").mean()))
    return pd.DataFrame(rows)
SB={"Col-0 orientation":strata(EI[EI.cls=="TE"],"n_carriers","carrier_bio1"),
    "minor-allele presence":strata(EVT[(EVT.cls=="TE")&(EVT.minor_allele=="presence")],"presence_n","presence_bio1")}
# ONSEN copies carried per founder, pooled: the presence allele of every ONSEN SV (Truvari event map)
EM=np.load(f"{G}/arch3_event_map.npz"); fo=None; cnt=None
for ch in sorted(A78.chrom.unique()):
    mt=np.load(f"{VARPA[ch]}.meta.npz",allow_pickle=True)
    if fo is None: fo=[str(x) for x in mt["founders"]]; cnt=np.zeros(len(fo),int)
    dl=mt["alt_len"].astype(np.int64)-mt["ref_len"].astype(np.int64)
    VP=sp.load_npz(f"{VARPA[ch]}.var_pa.npz").tocsc(); VC=sp.load_npz(f"{VARPA[ch]}.var_called.npz").tocsc()
    rec2e=pd.Series(EM[f"{ch}_bubble"],index=EM[f"{ch}_rec"])
    for kind,m in (("ins",dl>50),("del",-dl>50)):
        cols=np.where(m)[0]; bycol=pd.Series(cols).groupby(rec2e.reindex(cols).to_numpy()).apply(list)
        for rec in A78.loc[(A78.chrom==ch)&(A78.kind==kind),"rec"]:
            rr=bycol[rec2e[rec]]; car=np.asarray((VP[:,rr]>0).sum(axis=1)).ravel()>0; cal=np.asarray((VC[:,rr]>0).sum(axis=1)).ravel()>0
            cnt+=car if kind=="ins" else (cal&~car)
BB=pd.read_csv(f"{G}/founder_burden_event.csv",dtype={"founder":str})
KK=pd.read_csv(f"{G}/onestage_all/kinship.csv",index_col=0); KK.index=KK.index.astype(str); KK.columns=KK.columns.astype(str)
D78=pd.DataFrame({"founder":fo,"n78":cnt}).merge(BB[["founder","bio1"]],on="founder").dropna(); D78=D78[D78.founder.isin(KK.index)]
y=D78.n78.to_numpy(float); Xd=np.column_stack([np.ones(len(D78)),D78.bio1.to_numpy(float)])
ev,U=np.linalg.eigh(KK.loc[D78.founder,D78.founder].to_numpy()); Uy=U.T@y; UX=U.T@Xd
def _nll(h):
    d=h*ev+(1-h); W=1/d
    Am=UX.T@(UX*W[:,None]); b=np.linalg.solve(Am,UX.T@(Uy*W))
    r=Uy-UX@b; s2=float(r@(r*W))/len(y)
    return 0.5*(np.sum(np.log(d))+len(y)*np.log(s2)),b,Am,s2
h2=optimize.minimize_scalar(lambda h:_nll(min(max(h,1e-6),1-1e-6))[0],bounds=(1e-6,1-1e-6),method="bounded").x
_,bk,Am,s2=_nll(h2); sek=np.sqrt(np.diag(np.linalg.inv(Am))*s2); zk=bk[1]/sek[1]
sl,ic=np.polyfit(D78.bio1,y,1); ro,po=stats.pearsonr(D78.bio1,y)
fig,axs=plt.subplots(1,3,figsize=(13.4,3.7),gridspec_kw=dict(wspace=0.40))
a=axs[0]; style(a,axis="both")
a.hist(BG.top_div.dropna(),bins=60,color="0.75",density=True,label="other TE class"); a.hist(A78.top_div.dropna(),bins=30,color="#B04A00",alpha=0.85,density=True,label="ONSEN")
a.set_xlabel("divergence from consensus (%)",fontsize=8.5); a.set_ylabel("density",fontsize=8.5); a.set_xlim(0,30); a.legend(fontsize=7,frameon=False)
a.annotate("a",xy=(0,1.06),xycoords="axes fraction",fontsize=8.4,color="0.3")
a=axs[1]; style(a,axis="y"); off={"Col-0 orientation":-0.2,"minor-allele presence":0.2}; mk={"Col-0 orientation":"o","minor-allele presence":"D"}
for lab,S78 in SB.items():
    if not len(S78): continue
    x=np.arange(len(S78))+off[lab]
    a.scatter(x,S78.pct78,color="#B04A00",marker=mk[lab],s=40,label=f"ONSEN, {lab}",zorder=3); a.scatter(x,S78.pctrest,color="0.6",marker=mk[lab],s=30,label=f"other TE, {lab}")
a.axhline(50,color="0.4",lw=0.9,ls=(0,(4,2))); st_=max(SB.values(),key=len).stratum
a.set_xticks(range(len(st_))); a.set_xticklabels(st_,fontsize=8); a.set_xlabel("founders carrying the copy",fontsize=8.5)
a.set_ylabel("% carried by cold-origin founders",fontsize=8.5); a.legend(fontsize=6.0,frameon=False)
a.annotate("b",xy=(0,1.06),xycoords="axes fraction",fontsize=8.4,color="0.3")
a=axs[2]; style(a,axis="both")
a.scatter(D78.bio1,D78.n78,s=20,color="#B04A00",alpha=0.7,linewidth=0.3,edgecolor="0.3")
xs=np.linspace(D78.bio1.min(),D78.bio1.max(),20)
a.plot(xs,ic+sl*xs,color="0.25",lw=1.6,label="OLS"); a.plot(xs,bk[0]+bk[1]*xs,color="#1F4E79",lw=1.6,ls=(0,(4,2)),label="kinship-aware")
a.set_xlabel("founder origin bio1 (C)",fontsize=8.5); a.set_ylabel("ONSEN copies carried (pooled)",fontsize=8.5); a.legend(fontsize=7,frameon=False)
a.annotate("c",xy=(0,1.06),xycoords="axes fraction",fontsize=8.4,color="0.3")
save(fig,"cargorm_atcopia78",nb=True); plt.show()
print("\n(b) COLD ENRICHMENT WITHIN CARRIER-COUNT STRATA (% of the events' carriers that are cold-origin)\n")
for lab,S78 in SB.items():
    print(f"  {lab}:"); print(S78.round(1).to_string(index=False) if len(S78) else "    fewer than 10 ONSEN events in every stratum")
    if len(S78): print(f"  ONSEN more cold-carried than other TE in {int((S78.pct78>S78.pctrest).sum())}/{len(S78)} strata\n")
print("(c) ONE LINEAGE, OR THE POPULATION? (ONSEN copies carried per founder, insertions and deletions pooled)\n")
print(f"  founders carrying at least one: {int((D78.n78>0).sum())} of {len(D78)}")
print(f"  copies per founder: median {D78.n78.median():.0f}, mean {D78.n78.mean():.1f}, max {D78.n78.max()}")
print(f"  without kinship:  {sl:+.4f} copies per degree C   r = {ro:+.3f}, p = {po:.3g}")
print(f"  with kinship:     {bk[1]:+.4f} +- {sek[1]:.4f}   z = {zk:+.2f}, p = {2*stats.norm.sf(abs(zk)):.3g}   (kinship variance share {h2:.3f})")
RD.update(on_n=len(A78),on_del=int((A78.kind=="del").sum()),on_div=A78.top_div.median(),bg_div=BG.top_div.median(),
          on_size=A78.size_bp.median(),on_strata={k:((int((v.pct78>v.pctrest).sum()),len(v)) if len(v) else (0,0)) for k,v in SB.items()},
          on_carry=int((D78.n78>0).sum()),on_nf=len(D78),on_ols=sl,on_k=bk[1],on_kse=sek[1],on_kp=2*stats.norm.sf(abs(zk)),on_h2=h2)
'''

md_sfs = """## 7.2 · How common is each family among the founders?

The founder **site frequency spectrum** by TE superfamily (TE class) and for the other classes, **folded**: each SV
counted by its minor-allele count among called founders, whichever allele that is, insertions and deletions pooled.
That needs no reference and no polarization. Young, recently active families should be mostly at low minor-allele
counts; old families have had time to drift to intermediate frequency.

**a** folded spectrum per group (share of its events in each minor-allele-count bin), ONSEN (ATCOPIA78, an LTR/Copia
family) as one more line. **b** per
family with ≥ 30 TE-class events: share with minor-allele count 1 against median divergence from the consensus (young
= low divergence); colour = superfamily, point size = number of events. **c** that share per group, largest first, among all events
and among events called in ≥ 50% of founders: an SV seen only in the 78 long-read founders is called in at most 34%,
so it cannot be common however old it is."""

code_sfs = r"""S=EVT.copy(); S["grp"]=S.tgrp; S["onsen"]=S.fam.eq("ATCOPIA78"); ONC="#4E9A9A"     # ONSEN: one more line, no highlight
S["mac"]=np.minimum(S.presence_n,S.n_called-S.presence_n)                # minor-allele count among called founders
n0_=int((S.mac==0).sum()); S=S[S.mac>=1].copy()                         # every called founder has the same allele
CB=[0,1,2,5,10,25,50,231]; CBL=["1","2","3-5","6-10","11-25","26-50","51+"]
S["cbin"]=pd.cut(S.mac,CB,labels=CBL); OTH=["partial TE","carries a gene","no TE"]
print(f"SVs left out: {n0_} with minor-allele count 0 (all called founders share one allele)")
fig,axs=plt.subplots(1,3,figsize=(15.5,4.1),gridspec_kw=dict(wspace=0.36,width_ratios=[1.25,1.1,1]))
a=axs[0]; style(a,axis="both"); x=np.arange(len(CBL))
for g in GORD+OTH:
    v=S[S.grp==g].cbin.value_counts(normalize=True).reindex(CBL).fillna(0)
    a.plot(x,100*v,color=GC[g],lw=2.2 if g in OTH else 1.5,ls=(0,(4,2)) if g in OTH else "-",marker="o",ms=3,label=f"{g} ({int((S.grp==g).sum()):,})")
v=S[S.onsen].cbin.value_counts(normalize=True).reindex(CBL).fillna(0)
a.plot(x,100*v,color=ONC,lw=1.5,marker="o",ms=3,label=f"ONSEN / ATCOPIA78 ({int(S.onsen.sum())})")
a.set_xticks(x); a.set_xticklabels(CBL,fontsize=7.5); a.set_xlabel("minor-allele count (founders, folded)",fontsize=8.5)
a.set_ylabel("% of that group's SV events",fontsize=8.5); a.legend(fontsize=6.2,frameon=False)
a.annotate("a",xy=(0,1.04),xycoords="axes fraction",fontsize=8.6,color="0.3")
Fm=S[S.cls=="TE"].groupby("fam").agg(n=("key","size"),single=("mac",lambda s:100*(s==1).mean()),med_mac=("mac","median"),
                                     div=("top_div","median"),grp=("grp",lambda s:s.mode().iloc[0]))
Fm=Fm[Fm.n>=30]
a=axs[1]; style(a,axis="both")
for g,d in Fm.groupby("grp"): a.scatter(d["div"],d.single,s=8+d.n**0.75,color=GC.get(g,"#BDBDBD"),alpha=0.75,edgecolor="0.3",lw=0.3)
a.axhline(100*(S[S.cls=="TE"].mac==1).mean(),color="0.5",lw=0.9,ls=(0,(4,2)))
lab=pd.concat([Fm.sort_values("single",ascending=False).head(6),Fm.loc[["ATCOPIA78"]] if "ATCOPIA78" in Fm.index else Fm.head(0)])
for f,r in lab.iterrows():
    a.annotate("ONSEN" if f=="ATCOPIA78" else f,xy=(r["div"],r.single),xytext=(4,3),textcoords="offset points",fontsize=6.2,color="0.25")
a.set_xscale("symlog",linthresh=1); a.set_xlabel("median divergence from consensus (%)  [young -> old]",fontsize=8.5)
a.set_ylabel("% of the family's events with minor-allele count 1",fontsize=8.5)
a.annotate("b",xy=(0,1.04),xycoords="axes fraction",fontsize=8.6,color="0.3")
a=axs[2]; style(a,axis="y"); R2=[]
for g,d in [(g,S[S.grp==g]) for g in GORD+OTH]+[("ONSEN",S[S.onsen])]:
    d2=d[d.n_called>=116]; R2.append(dict(grp=g,all=100*(d.mac==1).mean(),cr50=100*(d2.mac==1).mean(),n=len(d),n_cr50=len(d2)))
R2=pd.DataFrame(R2).sort_values("all",ascending=False).reset_index(drop=True); x=np.arange(len(R2))   # largest share first
a.bar(x-0.19,R2["all"],width=0.36,color=[GC.get(g,ONC) for g in R2.grp])
a.bar(x+0.19,R2["cr50"],width=0.36,color=[GC.get(g,ONC) for g in R2.grp],alpha=0.45,hatch="///",edgecolor="white")
a.set_xticks(x); a.set_xticklabels(R2.grp,fontsize=7,rotation=35,ha="right"); a.set_ylabel("% with minor-allele count 1",fontsize=8.5)
a.legend(handles=[Patch(facecolor="0.45",label="all events"),Patch(facecolor="0.45",alpha=0.45,hatch="///",edgecolor="white",
         label="called in >= 50% of founders")],fontsize=6.8,frameon=False)
a.annotate("c",xy=(0,1.04),xycoords="axes fraction",fontsize=8.6,color="0.3")
save(fig,"cargorm_sfs_family",nb=True); plt.show()
print("SV EVENTS, folded: minor-allele count by group (TE class by superfamily; other classes), insertions and deletions pooled\n")
t=S.groupby("grp").agg(events=("key","size"),pct_mac1=("mac",lambda s:100*(s==1).mean()),pct_mac_le5=("mac",lambda s:100*(s<=5).mean()),
                       median_mac=("mac","median"),median_div=("top_div","median"),pct_deletions=("kind",lambda s:100*(s=="del").mean()))
o=S[S.onsen]; t.loc["ONSEN (ATCOPIA78)"]=[len(o),100*(o.mac==1).mean(),100*(o.mac<=5).mean(),o.mac.median(),o.top_div.median(),100*(o.kind=="del").mean()]
print(t.reindex(GORD+["other TE"]+OTH+["ONSEN (ATCOPIA78)"]).round(1).to_string())
print("\nshare with minor-allele count 1, all events vs events called in >= 50% of founders\n"); print(R2.round(1).to_string(index=False))
rho,p=stats.spearmanr(Fm["div"],Fm.single)
print(f"\nfamilies with >= 30 TE-class events: Spearman(median divergence, % minor-allele count 1) = {rho:+.2f}, p = {p:.2g}")
print("\nMOST PRIVATE FAMILIES (>= 30 events)\n"); print(Fm.sort_values("single",ascending=False).head(10).round(1).to_string())
RD.update(sfs=t,sfs_cr=R2.set_index("grp"),fam_rho=rho,fam_p=p)
"""



md_intro = """# What is in the SV sequence

Every SV event is classified by what it carries: the inserted sequence of an insertion, the removed Col-0 sequence of a
deletion. Two kinds of content are read, **TE sequence** (RepeatMasker with GraffiTE's protocol) and **genes** (the
genome annotation of an assembly that carries the insertion; the Col-0 annotation for a deletion), and together they
define **8 classes** that the whole notebook then uses.

1. **How the classification is built**: the two pipelines, and how their output becomes the 8 classes.
2. **The classes**: every SV event, in number and in base pairs, and their sizes.
3. **TE content, gene content and where they land**: the full TE × gene table, and the classes by landing site.
4. **The genes in insertions**: are they TE genes, what are they, and do the calls replicate across assemblies.
5. **TE content against length.**
6. **TE content and the carriers' climate**: cold vs warm carriers, and the TE mix along the temperature range.
7. **TE families**: which families, how common each is among the founders, and ONSEN.

**Units and pooling.** Truvari **events** (the project's SV unit; one representative record per event) throughout.
An SV is a presence/absence polymorphism of a segment; "insertion" and "deletion" only record which allele Col-0
carries. So wherever the question is what an SV contains or where it sits (sections 1–3 and 5), insertions and
deletions are **pooled**. Section 4 (gene detail read from carrier assemblies) is about segments absent from Col-0.
Sections 6–7: what TE families SVs carry is pooled too, and their frequency spectra are folded (minor-allele counts,
no reference needed). The questions with a direction (is a TE gain more common in cold-origin founders; ONSEN) are
shown both in the Col-0 orientation (insertions) and by minor allele (segment is the minor allele, whichever kind;
frequency only, no ancestral/derived call; `_sv_event_polarity.py`), insertions and deletions pooled.

Three things hold even when pooled:
- gene content is measured differently for the two kinds: from a carrier's assembly for insertions (the share placed
  is printed in 1b), from the Col-0 annotation for deletions;
- deletions are much shorter at the top end than insertions, because the flattened VCF caps them (the largest of
  each kind is printed in section 2);
- the burden models (`burden/`, Burden models 1-3) count each event's minor allele, the same folding as here
  (*Burden* in Definitions).

**No frequency or call-rate filter is applied.** This is a description of all SVs, singletons and poorly-called sites
included; which of them enter the burden model is a separate question (their number is printed in section 2).

**Note: replacement SVs (known limitation, not corrected).** Some SVs are not a clean presence/absence: both alleles
carry sequence of their own at the site, Col-0's segment replaced by a different one in the carrier (`repl`, 1a). For
these the insertion / deletion label only records which allele is longer, and only the longer allele is classified;
what the other allele carries is never read. So the class of a large replacement describes one side of it, and in the
burden model the founders counted (those carrying the minor allele) can be credited with the content of the allele
they do not carry. Size: these *large replacements*, events whose other allele holds its own sequence at ≥ 50% of the
classified allele's length (`replacement` of `sv_event_classes.csv`; a narrower set than the replacement records `repl`
of 1a and section 5), are counted, all and passing, at the end of 1c. Left as is for now;
the full fix would classify both alleles and treat these as a third kind, *replacement*."""

md_p1 = """## 1b · Gene content: the carriers' genome annotations

An insertion is sequence a founder has and Col-0 lacks at that locus. It has no TAIR10 coordinates, so the
TAIR10 annotation cannot say what it contains. But the 1001G+ genome assemblies the pangenome was built
from each come with a gene annotation of their own. So each insertion is located in an assembly that
carries it, and that assembly's annotation is read where the inserted sequence actually sits.
Script `r1_sv_negative_selection/_insertion_asm_genes.py`, run per chromosome by `_submit_asm_genes.sh`.

**Step 0 · Units.** One row per Truvari insertion event (their number is printed below), represented by its first record, as
everywhere in this arm. The sequence used is that record's ALT allele (from `graffite/sv_sites.vcf`, the
same sequence the TE classification in 1a masks).

**Step 1 · Which annotation.** Only the 1001G+ annotations (`pang_1001gplus/20260209_Exposito-Alonso/`):
- *Liftoff* of the TAIR10 protein-coding genes onto each assembly (Liftoff 1.6.3, `-copies -sc 0.90
  -polish -cds`). It gives each gene its TAIR10 identity, finds extra copies at ≥ 90% identity (`<AGI>_<n>`),
  and flags each copy's reading frame (`valid_ORFs`). It excludes TAIR10's `transposable_element_gene` models,
  but not the TE-derived loci TAIR10 annotates as ordinary protein-coding genes (Step 5b).
- *Helixer* v0.3.5 gene models, predicted ab initio on each assembly.

*Decision:* Lian et al. 2024's annotations (EVM, Araport11 Liftoff) cover 53 further assemblies in the
graph but were made differently. Mixing them would make a call depend on which carrier was read, so they
are left out.

**Step 2 · Which carrier.** Carriers are founders that carry the event's record (panel `var_pa`) and were
genotyped straight from an assembly. All 78 such founders are 1001G+ assemblies. Founder ID → assembly ID
is inferred by matching genotype columns of the 78-founder VCF against the 135-assembly graph VCF; every
match is exact, and it reproduces `trueloo_founders.tsv` for the 73 founders listed there. Up to three
carriers per event are read (the first, middle and last in founder order), each independently (section 4.4). The
results shown come from the first carrier, in that order, that places the event. The share of events with at
least one such carrier is printed below; the rest are carried only by short-read founders.

**Step 3 · Place the insertion in the carrier.** Query = 500 bp of TAIR10 left of the record + the ALT +
500 bp of TAIR10 right of the reference allele. Aligned to the carrier's chromosomes with minimap2 `-x
asm20 -c -N 5`. A hit is accepted only if:
- the whole ALT is inside the alignment, and **≥ 200 bp of at least one flank** is aligned with it, so the
  sequence is anchored at its own site and not at another copy of the same TE. One flank is allowed
  because the carrier often has other variation right next to the insertion (the share of placements anchored by one flank is printed below);
- it is on the same chromosome;
- no other hit elsewhere is anchored by as many flanks and has ≥ 98% of its matching bases. Otherwise the
  site is **ambiguous** (a segmental duplicate) and the event is not placed in that carrier.

The ALT's interval in the assembly is projected through the alignment's CIGAR (strand-aware). The
assembly sequence there is compared with the ALT. **If the interval length differs from the ALT by more
than 10%, the placement is rejected**: for short insertions in repeats the aligner can join the two flanks
directly and leave the ALT unaligned, i.e. the carrier does not hold that sequence at that spot.

**Step 4 · What genes are inside.** Judged on **coding sequence (CDS), not gene span**. A gene whose
intron holds the insertion spans it without carrying it.
- *carried gene*: ≥ 50% of the gene's CDS (union over isoforms) inside the interval; *whole copy*: ≥ 90%;
- *host gene*: a gene whose span contains the interval but which is not carried (the insertion sits in its
  intron or UTR in the carrier).

**Step 5 · How each carried TAIR10 gene relates to the insertion site.** From the gene's TAIR10 locus and
its number of copies in the carrier genome (Liftoff copies, genome-wide):
- `allelic`: the reference sequence the record replaces holds ≥ 50% of the Col-0 gene's CDS. The ALT is
  the carrier's version of the same gene at the same place. Not a copy, not a gain. A pure insertion can
  never be allelic, because Col-0's copy is still there;
- `local_dup`: the Col-0 gene lies within 10 kb of the site, or overlaps it without being replaced
  (tandem or array expansion);
- `dispersed_dup`: further away, and the carrier has ≥ 2 copies;
- `relocated`: further away, and this is the carrier's only copy. *Caveat:* Liftoff only counts copies at
  ≥ 90% identity, so a carrier whose original copy has diverged below that reads as "relocated" when it
  is really a dispersed duplicate. The low intact-reading-frame rate of this class (section 4.2) fits that;
- `organellar`: a chloroplast (ATCG) or mitochondrial (ATMG) gene. Liftoff's reference included the
  organelle genomes, so these are organelle DNA integrated into the nucleus (NUPT/NUMT).

**Step 5b · TE-derived TAIR10 genes do not count** (`_te_derived_genes.py`, `tair10_te_derived_genes.csv`). TAIR10
annotates some TE loci as ordinary protein-coding genes (Ta11-like, transposase-like, RNase H, gypsy/copia
fragments), so a TE insertion lifted over by Liftoff would otherwise "carry a gene". One flag, applied to every
gene call in this notebook and in the burden model (rule of 2026-10-19): a TAIR10 protein-coding gene is **TE-derived**
if any of
- *protein*: its protein aligns to a curated TE protein (Borredá et al., below) at ≥ 80% identity over ≥ 50% of its
  length (a copy of a TE ORF; below 80% the hits are domain homology);
- *name*: its TAIR name is a TE-protein name (transposase, reverse transcriptase, gag / pol, Mutator / MuDR, CACTA,
  hAT, Helitron, PIF / Harbinger, Ta11…), not a host gene sharing the word;
- *LTR pair*: it lies between two annotated fragments of the same LTR-retrotransposon family, each ending or starting
  within 100 bp of the gene: the unannotated interior of an element whose LTRs are annotated (e.g. AT2G40955 and
  AT4G15096, between ATGP9B LTRs);
- *remnant*: ≥ 50% of its CDS lies inside annotated TAIR10 TE sequence (`transposable_element` + `transposon_fragment`)
  or its protein matches a TE protein below 80% identity, **and** Araport11 retired the locus or it is anonymous and
  silent in rosettes (lying inside a TE annotation alone does not make a gene a TE: TAIR10 lays TE features over real
  genes such as SUR1 and QQS).

TE-derived host genes are **domesticated** (a known domesticated transposase name, FAR1/FHY3/FRS, DAYSLEEPER, MUG…, or
broad rosette expression) and stay genes. The rest (`te_gene`; how many are flagged, domesticated and `te_gene` is
printed below) do not count: a carried copy of one is not a gene, and they are also removed from the gene models used
to locate SVs (an SV in one is not a coding SV). Organellar (ATCG/ATMG) copies always count.

**Step 6 · Gene models absent from the TAIR10 annotation.** A Helixer gene carried in the insertion whose
CDS overlaps no Liftoff CDS on that chromosome is called a *Helixer-only gene*. This is **not
automatically a new gene**. It can be:
1. a TE's own gene (transposase, reverse transcriptase), which Helixer predicts and the TAIR10 set
   excludes. This is why it is split by whether the insertion carries any TE sequence;
2. a diverged copy of a known gene family, below Liftoff's 90% copy identity;
3. a false ab initio prediction (section 4.4 prints how often they replicate across carriers);
4. a gene genuinely absent from Col-0, lost in Col-0 or gained in the carrier.

**Protein evidence decides which count as genes** (`_helixer_only_protein_check.py`). Each Helixer-only gene's
protein (first transcript, translated from the carrier assembly) is searched with blastp (e ≤ 1e-5, alignment
≥ 30% of the query) against the curated TE-encoded proteins of Borredá, Leduque, Colot & Quadrana (5,244 ORFs
of transcribed Col-0 TEs; Zenodo 10831665) and against every TAIR10 protein-coding gene. Its best hit decides:
- *non-TE paralogue*: best hit a Col-0 protein-coding gene that is not TE-derived → **counts as a gene**
  ("unannotated gene": a diverged copy or version of a known gene);
- *TE-like paralogue*: best hit a TE-derived Col-0 "protein-coding" gene (the Step 5b flag) → not a gene;
- *TE protein*: best hit a curated TE protein → the TE's own gene, not a gene;
- *no hit*: neither → not counted (fragments, false predictions, or genes absent from Col-0; listed separately).

How many of the gene models carried in insertions are TE genes is shown in section 4.1.

**Step 7 · One class per event.** Only genes that pass Steps 5b and 6 count. The first matching class, in order: `dispersed_dup` > `relocated` >
`local_dup` > `organellar` > `allelic` > unannotated gene (a protein-supported Helixer-only gene; split into
insertions with and without TE sequence) > no gene. An event that carries both a TAIR10 gene and an unannotated
gene is counted under the TAIR10 gene.

**Step 8 · TE content.** Taken from 1a (RepeatMasker) for the same record: TE
fraction and simple-repeat fraction of the ALT.

**Polarity.** "Present in the carrier, absent from Col-0" can be a gain in the carrier or a loss in Col-0.
There is no outgroup, so nothing here tells the two apart.

**Outputs.** `asm_genes/insertion_asm_genes_Chr*.csv` in the panel version's SV layer (path printed by the setup cell; one row per event) and
`insertion_asm_genes_long_Chr*.csv` (one row per event × carrier). Placement failures are recorded in
`fail`. How many of the events with a carrier are placed is printed below. Those that are not fail in every
carrier tried, for want of an anchored hit, an ambiguous site, a length mismatch or a hit on another chromosome."""

md_prot = """# 4 · The genes in insertions

## 4.1 · Are they TE genes?

Many insertions appear to carry genes. This asks how many of those genes are the TE's own. Every gene model carried
in a placed insertion is counted: TAIR10 genes (Liftoff copies) and gene models absent from TAIR10 (Helixer-only), each
by what it is (method, Steps 5b and 6).

**a** every carried gene model, split by the TE content of the insertion that carries it. Green and gold are genes:
TAIR10 genes that are not TE-derived, and Helixer-only models whose protein best matches a non-TE Col-0 gene. Rust
and orange are TE genes: TE-derived TAIR10 loci, TE proteins, and paralogues of TE-derived Col-0 genes. Grey has no
protein match. **b** the insertions that carry at least one gene model: does any of their genes count, or do they
carry only TE genes (or unsupported models)? Only insertions with a counting gene are gene-carrying in the classes (1c); the
rest are classified by their TE content alone. Placed insertions only (the gene content of the others was not read)."""

code_prot = r"""ITC=lambda te: np.select([te>=.5,te>0],["insertion >= 50% TE","insertion partly TE"],"insertion with no TE")
IT=["insertion >= 50% TE","insertion partly TE","insertion with no TE"]
A1=GEA.merge(PL[["key","span_te"]],on="key",suffixes=("","_")) if "span_te" not in GEA else GEA.copy()
A1["what"]=np.where(A1.te_derived,"TAIR10 gene, TE-derived","TAIR10 gene, not TE")
A2=HPR.merge(PL[["key","span_te"]],on="key")                          # one row per Helixer-only gene model
A2["what"]=A2.protein_class.map({"non-TE paralogue":"Helixer-only, non-TE paralogue","TE-like paralogue":"Helixer-only, TE-derived paralogue",
                                 "TE protein":"Helixer-only, TE protein","no hit":"Helixer-only, no protein hit"})
GM=pd.concat([A1[["key","what","span_te"]],A2[["key","what","span_te"]]],ignore_index=True); GM["ins_te"]=ITC(GM.span_te)
WH=["TAIR10 gene, not TE","Helixer-only, non-TE paralogue","TAIR10 gene, TE-derived","Helixer-only, TE-derived paralogue",
    "Helixer-only, TE protein","Helixer-only, no protein hit"]
WHC={"TAIR10 gene, not TE":"#2F4A1F","Helixer-only, non-TE paralogue":"#C9A227","TAIR10 gene, TE-derived":"#7A2E00",
     "Helixer-only, TE-derived paralogue":"#D48241","Helixer-only, TE protein":"#B04A00","Helixer-only, no protein hit":"0.72"}
# per insertion carrying any gene model: does a gene count, or are they all TE genes / unsupported?
car=PL[(PL.n_lo>0)|(PL.n_he_novel>0)].copy(); car["ins_te"]=ITC(car.span_te)
tek=set(GM.key[GM.what.isin(WH[2:5])])
car["carries"]=np.select([car.gcls!="no gene",car.key.isin(tek)],["a gene (counts)","only TE genes"],"only unsupported models")
CA=["a gene (counts)","only TE genes","only unsupported models"]; CAC={"a gene (counts)":"#2F4A1F","only TE genes":"#B04A00","only unsupported models":"0.72"}
fig,axs=plt.subplots(1,2,figsize=(15.0,3.6),gridspec_kw=dict(wspace=0.55,width_ratios=[1.25,1]))
for a,(D,col,order,cc,lab,xl) in zip(axs,((GM,"what",WH,WHC,"a","% of gene models"),
                                        (car,"carries",CA,CAC,"b","% of those insertions"))):
    style(a,axis="x"); ct=pd.crosstab(D.ins_te,D[col]).reindex(index=IT,columns=order).fillna(0)
    sh=ct.div(ct.sum(1),axis=0)*100; y=np.arange(len(IT))[::-1]; left=np.zeros(len(IT))
    for c in order:
        a.barh(y,sh[c],left=left,color=cc[c],height=0.62,edgecolor="white",label=c)
        for yi,l,v in zip(y,left,sh[c]):
            if v>=5: a.text(l+v/2,yi,f"{v:.0f}",ha="center",va="center",fontsize=7,color="white" if c not in ("Helixer-only, no protein hit","only unsupported models") else "0.2")
        left+=sh[c].to_numpy()
    a.set_yticks(y); a.set_yticklabels([f"{i}  (n={int(ct.loc[i].sum()):,})" for i in IT],fontsize=7.6); a.set_xlim(0,100)
    a.set_xlabel(xl,fontsize=8.5); a.legend(fontsize=6.6,ncol=2 if col=="what" else 3,loc="upper center",bbox_to_anchor=(0.45,-0.25),frameon=False)
    a.annotate(lab,xy=(0,1.05),xycoords="axes fraction",fontsize=8.6,color="0.3")
save(fig,"cargorm_genes_te_or_not",nb=True); plt.show()
print("EVERY CARRIED GENE MODEL, by what it is and the TE content of its insertion\n")
t_=pd.crosstab(GM.what,GM.ins_te,margins=True,margins_name="all").reindex(index=WH+["all"],columns=IT+["all"]).fillna(0).astype(int)
t_["% of all"]=(100*t_["all"]/t_.loc["all","all"]).round(1); print(t_.to_string())
nte=GM.what.isin(WH[2:5])
print(f"\nTE genes: {int(nte.sum()):,} of {len(GM):,} gene models ({100*nte.mean():.1f}%); in insertions >= 50% TE: "
      f"{100*nte[GM.ins_te==IT[0]].mean():.1f}%, in insertions with no TE: {100*nte[GM.ins_te==IT[2]].mean():.1f}%")
print("\nINSERTIONS CARRYING ANY GENE MODEL, by what they carry\n")
t_=pd.crosstab(car.carries,car.ins_te,margins=True,margins_name="all").reindex(index=CA+["all"],columns=IT+["all"]).fillna(0).astype(int)
t_["% of all"]=(100*t_["all"]/t_.loc["all","all"]).round(1); print(t_.to_string())
print(f"\nof placed insertions: carry any gene model {100*len(car)/len(PL):.1f}%; carry a gene that counts {100*(PL.gcls!='no gene').mean():.1f}%")
print("\nTE-derived TAIR10 genes most often carried (events):")
print(GEA[GEA.te_derived].groupby("gene").key.nunique().sort_values(ascending=False).head(8).rename("events").to_frame()
      .assign(name=lambda d:d.index.map(TD.set_index("gene").name).fillna("").str.slice(0,50)).to_string())
print("\nTE proteins among the Helixer-only models, by superfamily of the matched TE:")
print(HPR[HPR.protein_class=="TE protein"].te_superfamily.value_counts().head(6).to_string())
print("\nHelixer-only non-TE paralogues, most frequent Col-0 genes matched:")
print(HPR[HPR.protein_class=="non-TE paralogue"].groupby("gene_hit").agg(models=("gene","size"),name=("gene_hit_name","first"),
      identity=("gene_pid","median")).sort_values("models",ascending=False).head(8).assign(name=lambda d:d.name.fillna("").str.slice(0,45)).round(1).to_string())
print(f"\nmedian identity to the best hit: non-TE paralogue {HPR[HPR.protein_class=='non-TE paralogue'].gene_pid.median():.0f}%, "
      f"TE protein {HPR[HPR.protein_class=='TE protein'].te_pid.median():.0f}%")
td_=GEA[GEA.te_derived].groupby("gene").key.nunique().sort_values(ascending=False)
ntp_=HPR[HPR.protein_class=="non-TE paralogue"]
RD.update(any_model=100*len(car)/len(PL),counts=100*(PL.gcls!="no gene").mean(),n_models=len(GM),what=100*GM.what.value_counts(normalize=True),
          te_gene=100*nte.mean(),te_gene_te=100*nte[GM.ins_te==IT[0]].mean(),te_gene_none=100*nte[GM.ins_te==IT[2]].mean(),
          only_te=100*pd.crosstab(car.ins_te,car.carries,normalize="index").reindex(IT)["only TE genes"],
          te_prot_sf=HPR[HPR.protein_class=="TE protein"].te_superfamily.mode().iloc[0],
          top_td=td_.index[0],top_td_name=str(TD.set_index("gene").name.fillna("").get(td_.index[0],"")),
          ntp_id=ntp_.gene_pid.median(),ntp_top=list(ntp_.groupby("gene_hit").agg(n=("gene","size"),nm=("gene_hit_name","first"))
                                                   .sort_values("n",ascending=False).nm.fillna("unnamed").head(2)))
"""



md_gene2 = """## 4.2 · The insertions that carry genes

**a** gene-content class, share of all placed insertion events. **b** how
intact the carried TAIR10 copies are, per relation (whole coding sequence carried; Liftoff's own reading
frame check). **c** how many founders carry each event, for the 8 classes. **d** how many genes
each gene-carrying insertion holds (TAIR10 + unannotated), split by whether they are TAIR10 genes only,
unannotated (Helixer-only) genes only, or both. This is descriptive:
the classes differ strongly in length (section 2, d), so a frequency difference between them is not by itself an
effect of their content."""

code_p1 = r"""AG=pd.concat([pd.read_csv(f"{G}/asm_genes/insertion_asm_genes_Chr{i}.csv",dtype={"asm":str}) for i in range(1,6)])
# location, size, carriers and the passing flag come from the catalogue (the one source): the copies inside the asm_genes
# tables were taken when they were written (2026-10-07), before the flanking-base location fix and the minor-allele filter
CAT_=pd.read_csv(f"{G}/sv_event_catalog.csv",usecols=["key","size_bp","n_carriers","passes","context"])
AG=AG.drop(columns=["size_bp","n_carriers","passes","context"]).merge(CAT_,on="key",how="left",validate="1:1"); assert AG.context.notna().all()
print(f"insertion events {len(AG):,}: with a carrier assembly {int(AG.asm.notna().sum()):,} "
      f"({100*AG.asm.notna().mean():.1f}%), placed {int((AG.mapped==True).sum()):,} ({100*(AG.mapped==True).mean():.1f}%)")
PL=AG[AG.mapped==True].copy(); PL["span_te"]=PL.key.map(R.set_index("key").span_te)
print(f"placement check: assembly sequence identical to the ALT {100*PL.exact.mean():.1f}%, length within 5% "
      f"{100*(abs(PL.len_ratio-1)<=.05).mean():.1f}%; one flank anchored {100*(PL.flanks=='one').mean():.1f}%")
TD=pd.read_csv(TE_DERIVED)                                          # one TE-derived-gene flag for every path (Step 5b)
TES=set(TD.gene[TD.te_gene])
print(f"TE-derived TAIR10 genes: {int(TD.te_derived.sum())} of {len(TD):,} flagged, {int((TD.te_derived&TD.domesticated).sum())} of them "
      f"domesticated; te_gene (do not count): {len(TES)}")
HPR=pd.read_csv(f"{G}/helixer_only_proteins.csv")                  # protein evidence per Helixer-only gene (current flag)
def _nte(H): return PL.key.map(H[H.protein_class=="non-TE paralogue"].groupby("key").gene.nunique()).fillna(0).astype(int)
PL["n_he_gene"]=_nte(HPR)
PRI=("dispersed_dup","relocated","local_dup","organellar","allelic")
def lo_rel(r,te_check):                     # relations of the carried TAIR10 genes that count as genes
    if not r.n_lo>0: return []
    return [rel for g_,rel in zip(r.lo_genes.split(";"),r.lo_relation.split(";"))
            if not te_check or rel=="organellar" or g_.startswith(("ATCG","ATMG")) or g_ not in TES]
def gcls(r,te_check=True,he="n_he_gene"):
    # te_check: TE-derived TAIR10 genes do not count; he: which Helixer-only count makes an "unannotated gene"
    rr=lo_rel(r,te_check)
    for k in PRI:
        if k in rr: return k
    if getattr(r,he)>0: return "unannotated gene + TE" if r.span_te>=TE_FLOOR else "unannotated gene, no TE"
    return "no gene"
PL["gcls"]=[gcls(r) for r in PL.itertuples()]
GO_=["dispersed_dup","relocated","local_dup","organellar","allelic","unannotated gene + TE","unannotated gene, no TE"]
GCC={"dispersed_dup":"#2F4A1F","relocated":"#4E6B3A","local_dup":"#7E9B6B","organellar":"#5B7A99","allelic":"#B9B9B9",
     "unannotated gene + TE":"#D48241","unannotated gene, no TE":"#C9A227","no gene":"0.85"}
GE=PL[PL.n_lo>0].assign(gene=lambda d:d.lo_genes.str.split(";"),rel=lambda d:d.lo_relation.str.split(";"),
        cp=lambda d:d.lo_copies_in_asm.astype(str).str.split(";"),orf=lambda d:d.lo_valid_orfs.astype(str).str.split(";"),
        cin=lambda d:d.lo_cds_in.astype(str).str.split(";")).explode(["gene","rel","cp","orf","cin"])
GE["orf_ok"]=pd.to_numeric(GE.orf,errors="coerce").fillna(0)>0; GE["whole"]=pd.to_numeric(GE.cin,errors="coerce")>=.9
gaf=pd.read_csv(f"{GSROOT}/r2_gea_nonsnp/phase1_replication/results/cache/tair.gaf.gz",sep="\t",comment="!",header=None,
                usecols=[1,9],names=["gene","name"],dtype=str).drop_duplicates("gene").set_index("gene").name
GE["name"]=GE.gene.map(gaf)
GE["te_derived"]=GE.gene.isin(TES)&(GE.rel!="organellar")          # TE-derived TAIR10 genes are not genes (Step 5b)
GEA=GE.copy(); GE=GE[~GE.te_derived].copy()                         # GEA: every carried copy; GE: the ones that count
REL=["allelic","local_dup","dispersed_dup","relocated","organellar"]
"""

code_gene = r"""fig,axs=plt.subplots(1,4,figsize=(22.0,4.1),gridspec_kw=dict(wspace=0.45,width_ratios=[1.25,0.9,1.0,1.0]))
a=axs[0]; style(a,axis="x"); y=np.arange(len(GO_))[::-1]
for off,(lab,d,al) in zip((0,),(("all placed events",PL,1.0),)):
    v=d.gcls.value_counts(normalize=True).reindex(GO_).fillna(0)*100
    a.barh(y+off,v,height=0.66,color=[GCC[c] for c in GO_],alpha=al,edgecolor="white",lw=0.8)
    for yi,vv,c in zip(y+off,v,GO_):
        a.annotate(f"{vv:.1f}%  ({int((d.gcls==c).sum()):,})",xy=(vv,yi),xytext=(3,0),textcoords="offset points",va="center",fontsize=6.2,color="0.3")
a.set_yticks(y); a.set_yticklabels(GO_,fontsize=7.6); a.set_xlabel("% of placed insertion events",fontsize=8.5)
a.set_xlim(0,1.35*float(PL.gcls.value_counts(normalize=True).reindex(GO_).max()*100))
from matplotlib.patches import Patch
a.annotate("a",xy=(0,1.04),xycoords="axes fraction",fontsize=8.4,color="0.3")
a=axs[1]; style(a,axis="y"); x=np.arange(len(REL))
t=GE.groupby("rel").agg(orf=("orf_ok","mean"),whole=("whole","mean"),n=("gene","size")).reindex(REL)
a.bar(x-0.19,100*t.whole,width=0.36,color=[GCC[c] for c in REL],label="whole coding sequence carried")
a.bar(x+0.19,100*t.orf,width=0.36,color=[GCC[c] for c in REL],alpha=0.45,label="intact reading frame (Liftoff)")
for i,n in enumerate(t.n): a.annotate(f"{n:,}",xy=(i,2),ha="center",fontsize=6.2,color="white")
a.set_xticks(x); a.set_xticklabels(REL,fontsize=7.2,rotation=25,ha="right"); a.set_ylabel("% of carried gene copies",fontsize=8.5); a.set_ylim(0,128); a.set_yticks(range(0,101,20))
a.legend(handles=[Patch(facecolor="0.4",label="whole coding sequence carried"),Patch(facecolor="0.4",alpha=0.45,label="intact reading frame")],fontsize=6.4,loc="upper center",ncol=2)
a.annotate("b",xy=(0,1.04),xycoords="axes fraction",fontsize=8.4,color="0.3")
a=axs[2]; style(a,axis="y")
PL["ins_class"]=PL.key.map(EVT.set_index("key").cls)
CB=[0,1,2,5,10,25,231]; CBL=["1","2","3-5","6-10","11-25","26+"]
for c in IC:
    d=PL[PL.ins_class==c]; v=pd.cut(d.n_carriers,CB,labels=CBL).value_counts(normalize=True).reindex(CBL)*100
    a.plot(np.arange(len(CBL)),v,color=ICC[c],lw=1.7,marker="o",ms=3.2,label=f"{c} ({len(d):,})")
a.set_xticks(np.arange(len(CBL))); a.set_xticklabels(CBL,fontsize=7.5); a.set_xlabel("founders carrying the event (of 231)",fontsize=8.5)
a.set_ylabel("% of that class's events",fontsize=8.5); a.legend(fontsize=6.2)
a.annotate("c",xy=(0,1.04),xycoords="axes fraction",fontsize=8.4,color="0.3")
a=axs[3]; style(a,axis="y")
PL["n_tair"]=PL.lo_genes.fillna("").map(lambda x:len({g_ for g_ in x.split(";") if g_ and (g_.startswith(("ATCG","ATMG")) or g_ not in TES)}))
PL["n_genes"]=PL.n_tair+PL.n_he_gene
gc=PL[PL.n_genes>0].copy(); NB_=["1","2","3","4","5","6-10","11-20","> 20"]
gc["mix"]=np.select([(gc.n_tair>0)&(gc.n_he_gene>0),gc.n_tair>0],["both","TAIR10 genes only"],"unannotated genes only")
gc["nbin"]=pd.cut(gc.n_genes,[0,1,2,3,4,5,10,20,10**6],labels=NB_)
MX=["TAIR10 genes only","both","unannotated genes only"]; MXC={"TAIR10 genes only":"#2F4A1F","both":"#7E9B6B","unannotated genes only":"#C9A227"}
ct=pd.crosstab(gc.nbin,gc.mix).reindex(index=NB_,columns=MX).fillna(0)
bot=np.zeros(len(NB_))
for m_ in MX:
    a.bar(range(len(NB_)),ct[m_].values,bottom=bot,color=MXC[m_],width=0.7,edgecolor="white",lw=0.6,label=f"{m_} ({int(ct[m_].sum()):,})"); bot+=ct[m_].values
for i_,v in enumerate(bot): a.annotate(f"{int(v):,}",xy=(i_,v),xytext=(0,2),textcoords="offset points",ha="center",fontsize=6.4,color="0.3")
a.set_xticks(range(len(NB_))); a.set_xticklabels(NB_,fontsize=7.5); a.set_xlabel("genes carried per insertion",fontsize=8.3)
a.set_ylabel("gene-carrying insertion events",fontsize=8.3); a.legend(fontsize=6.4,loc="upper right")
a.annotate("d",xy=(0,1.04),xycoords="axes fraction",fontsize=8.4,color="0.3")
save(fig,"cargorm_gene_cargo",nb=True); plt.show()
print(f"INSERTIONS CARRYING MORE THAN ONE GENE: {int((gc.n_genes>1).sum()):,} of {len(gc):,} gene-carrying events "
      f"({100*(gc.n_genes>1).mean():.1f}%); >= 2 distinct TAIR10 genes: {int((gc.n_tair>=2).sum()):,}")
print(f"  median size: one gene {gc[gc.n_genes==1].size_bp.median():,.0f} bp, more than one {gc[gc.n_genes>1].size_bp.median():,.0f} bp; "
      f"> 10 genes: {int((gc.n_genes>10).sum())} events, median {gc[gc.n_genes>10].size_bp.median():,.0f} bp, "
      f"singletons {100*(gc[gc.n_genes>10].n_carriers==1).mean():.0f}%\n")
print("genes carried per gene-carrying insertion, by what kind of genes\n")
t_=ct.copy(); t_["all"]=t_.sum(1); t_.loc["all"]=t_.sum(0); print(t_.astype(int).to_string()); print()
print(gc.sort_values("n_genes",ascending=False).head(8)[["key","size_bp","n_tair","n_he_gene","n_carriers","span_te"]].round(2).to_string(index=False))

print("\nEVENT GENE-CONTENT CLASS (placed events)\n")
tt=pd.DataFrame({"events":PL.gcls.value_counts()}).reindex(GO_+["no gene"]).fillna(0).astype(int)
tt["%"]=(100*tt["events"]/len(PL)).round(2)
tt["median bp"]=PL.groupby("gcls").size_bp.median().reindex(tt.index).round(0); tt["% singleton"]=(100*PL.groupby("gcls").n_carriers.apply(lambda s:(s==1).mean())).reindex(tt.index).round(1)
print(tt.to_string())
print("\nCARRIED TAIR10 GENE COPIES, by relation\n")
gr_=GE.groupby("rel").agg(copies=("gene","size"),events=("key","nunique"),distinct_genes=("gene","nunique"),
      pct_whole=("whole",lambda s:round(100*s.mean(),1)),pct_intact_orf=("orf_ok",lambda s:round(100*s.mean(),1)),
      pct_unnamed=("name",lambda s:round(100*(s.isna()|s.fillna('').str.contains('^Uncharacterized|^Transmembrane protein$|^DUF',regex=True)).mean(),1))).reindex(REL)
print(gr_.to_string())
print("\nHOST GENES: the carrier annotation puts the insertion inside a gene that is not carried (intron / UTR),")
print("share of events by Col-0 landing site\n")
print(PL.groupby("context").agg(n=("key","size"),liftoff_host=("lo_host",lambda s:round(100*s.notna().mean(),1)),
      helixer_host=("he_host",lambda s:round(100*s.notna().mean(),1))).reindex(["CDS","UTR","intron","TE","promoter","intergenic"]).to_string())
print("\nMOST FREQUENT INTACT, WHOLE GAINED COPIES (dispersed_dup / local_dup / relocated) -- distinct events per gene\n")
w=GE[GE.rel.isin(["dispersed_dup","local_dup","relocated"])&GE.orf_ok&GE.whole]
w=w.groupby("gene").agg(name=("name","first"),events=("key","nunique"),relation=("rel",lambda s:s.mode().iloc[0]),
      median_carriers=("n_carriers","median")).sort_values("events",ascending=False)
print(w.head(20).assign(name=lambda d:d.name.fillna("").str.slice(0,45)).to_string())
print("\nUNANNOTATED GENES IN INSERTIONS WITH NO TE SEQUENCE -- diverged copies / versions of known Col-0 genes\n")
h=PL[PL.gcls=="unannotated gene, no TE"]
hp=HPR[HPR.protein_class=="non-TE paralogue"].drop_duplicates("key").set_index("key")
h=h.assign(col0_gene=h.key.map(hp.gene_hit),col0_name=h.key.map(hp.gene_hit_name).fillna("").str.slice(0,40),identity=h.key.map(hp.gene_pid))
print(f"  {len(h):,} events; median {h.size_bp.median():.0f} bp; singletons {100*(h.n_carriers==1).mean():.0f}%")
print(h.sort_values("n_carriers",ascending=False).head(12)[["key","size_bp","n_carriers","context","col0_gene","col0_name","identity"]].round(1).to_string(index=False))
nh=HPR[HPR.protein_class=="no hit"].merge(PL[["key","span_te","n_carriers","size_bp","n_lo"]],on="key")
only_nohit=HPR.groupby("key").protein_class.agg(lambda s:(s=="no hit").all())
nh=nh[(nh.span_te==0)&(nh.n_lo==0)&nh.key.map(only_nohit)]            # TE-free, no TAIR10 gene, ONLY no-hit models
print(f"\nHELIXER MODELS WITH NO PROTEIN HIT, in insertions with no TE sequence and no TAIR10 gene -- the only candidates for"
      f" genes absent from Col-0 (not counted as genes: no protein support)\n  {len(nh):,} models in {nh.key.nunique():,} events; "
      f"median protein {nh.aa.median():.0f} aa; events carried by >= 2 founders: {nh[nh.n_carriers>=2].key.nunique():,}")
print(nh.sort_values(["n_carriers","aa"],ascending=False).drop_duplicates("key").head(10)[["key","gene","aa","size_bp","n_carriers"]].to_string(index=False))
RD.update(gcls=tt["%"],gain=tt.loc[["local_dup","dispersed_dup","relocated"],"%"].sum(),rel=gr_,
          nh_ev=nh.key.nunique(),nh_n=len(nh),nh_aa=nh.aa.median(),nh_ge2=nh[nh.n_carriers>=2].key.nunique())
"""


md_hepos = """## 4.3 · Where the unannotated genes sit relative to the TE

For each Helixer-only gene, by its protein class, the share of its coding sequence lying inside the TE-masked
part of the insertion (RepeatMasker TE hits, 1a). This is an independent check on the protein calls:
TE proteins should sit inside the TE sequence, non-TE paralogues outside it. Mapping assembly → insertion coordinates needs an exact
placement, so this uses the placements whose assembly sequence is identical to the ALT (their share is printed in 1b)."""

code_hepos = r"""import gzip, glob
ASMD="/global/scratch/users/tbellg/pang/pang_1001gplus/20260209_Exposito-Alonso/13_annotation_helixer_v0.3.5"
HP=PL[(PL.n_he_novel>0)&(PL.exact==True)].copy()
PCL=HPR.drop_duplicates("gene").set_index("gene").protein_class
want=set(HP.key.str.replace("|","_",regex=False)); TEH={}
for f in glob.glob(f"{G}/graffite/mask/chunk_*/repeatmasker_dir/indels.fa.out"):
    for line in open(f):
        x=line.split()
        if len(x)<11 or not x[0].isdigit() or x[4] not in want or x[10] in ("Simple_repeat","Low_complexity","Satellite"): continue
        TEH.setdefault(x[4].replace("_","|",1),[]).append((int(x[5]),int(x[6])))
def _u(iv):
    iv=sorted(iv); o=[]
    for a_,b_ in iv:
        if o and a_<=o[-1][1]+1: o[-1][1]=max(o[-1][1],b_)
        else: o.append([a_,b_])
    return o
rows=[]
for asm,g in HP.groupby("asm"):
    mr={}; cds={}
    with gzip.open(f"{ASMD}/{asm}_helixer.gff3.gz","rt") as fh:
        for line in fh:
            if line[0]=="#": continue
            f=line.rstrip().split("\t")
            if len(f)<9: continue
            at=dict(x.split("=",1) for x in f[8].split(";") if "=" in x)
            if f[2]=="mRNA": mr[at["ID"]]=at["Parent"]
            elif f[2]=="CDS": cds.setdefault(mr.get(at["Parent"]),[]).append((int(f[3]),int(f[4])))
    for r in g.itertuples():
        tiv=_u(TEH.get(r.key,[])); A0,A1=int(r.a_start),int(r.a_end)
        for gid in str(r.he_novel).split(";"):
            civ=[]
            for s_,e_ in _u(cds.get(gid,[])):
                s_,e_=max(s_,A0),min(e_,A1)
                if e_<s_: continue
                civ.append((s_-A0+1,e_-A0+1) if r.strand=="+" else (A1-e_+1,A1-s_+1))   # insertion (ALT) coordinates
            tot=sum(e_-s_+1 for s_,e_ in civ)
            if tot and gid in PCL.index:
                rows.append((PCL[gid],sum(max(0,min(e_,b_)-max(s_,a_)+1) for s_,e_ in civ for a_,b_ in tiv)/tot))
HD=pd.DataFrame(rows,columns=["cls","frac_in_te"])
HD["where"]=pd.cut(HD.frac_in_te,[-.01,.1,.5,.9,1.01],labels=["outside the TE (< 10%)","mostly outside","mostly inside","inside the TE (>= 90%)"])
print(f"Helixer-only genes measured: {len(HD):,} (in {HP.key.nunique():,} exactly placed events)\n")
print("share of Helixer-only genes in each PROTEIN class, by how much of their coding sequence lies inside TE sequence (%)\n")
hw_=pd.crosstab(HD.cls,HD["where"],normalize="index")*100
print(hw_.round(1).to_string())
RD.update(te_prot_in=hw_.loc["TE protein","inside the TE (>= 90%)"],ntp_out=hw_.loc["non-TE paralogue","outside the TE (< 10%)"])
"""

md_conc = """## 4.4 · Does the call depend on which assembly it was read from?

Every carrier of an event carries the **same inserted sequence** (one biallelic record), so its gene
content should come out the same whichever carrier's annotation is read. Up to three carriers per event
(first, middle and last carrying founder) were placed and annotated independently. Any disagreement
between them is annotation or placement noise, not biology. This measures it directly.

Computed on the events placed in ≥ 2 carriers. The number that matters is the conditional one: when at
least one carrier finds a gene, how often every carrier finds it. Unconditional agreement is printed first; it is
near complete but uninformative, because most events carry no gene in any carrier. The table by class shows, for each class
read from the first carrier, how often all carriers give that class.

One disagreement is expected biology rather than noise: `dispersed_dup` vs `relocated` differ only in how
many copies of the gene the carrier has *elsewhere* in its genome, which can genuinely differ between
accessions. The Helixer calls are expected to be noisier than Liftoff's, since an ab initio prediction can
differ between two assemblies over identical sequence.

Protein evidence exists for the first carrier only, so here the class uses the TAIR10 genes after the Step 5b
TE check and counts **any** Helixer-only model as an unannotated gene. Agreement on Helixer calls is therefore
measured on all models, not only protein-supported ones."""

code_conc = r"""LG_=pd.concat([pd.read_csv(f"{G}/asm_genes/insertion_asm_genes_long_Chr{i}.csv",dtype={"asm":str}) for i in range(1,6)])
LP=LG_[LG_.mapped==True].copy(); LP["span_te"]=LP.key.map(R.set_index("key").span_te)
LP["gcls"]=[gcls(r,True,"n_he_novel") for r in LP.itertuples()]    # protein calls exist for the first carrier only:
                                                                     # TE-derived TAIR10 genes removed, any Helixer-only model counts
LP["lo_any"]=LP.n_lo>0; LP["he_only"]=LP.n_he_novel>0
LP["lo_set"]=LP.lo_genes.fillna("").map(lambda s:";".join(sorted(set(s.split(";"))-{""})))
multi=LP.groupby("key").filter(lambda d:len(d)>=2)
print(f"event x carrier pairs: {len(LG_):,}; placed {len(LP):,} ({100*len(LP)/len(LG_):.1f}%)")
print(f"events placed in >= 2 carriers: {multi.key.nunique():,} (3 carriers: {int((LP.groupby('key').size()>=3).sum()):,})\n")
def agree(col):
    return multi.groupby("key")[col].nunique().eq(1)
A_=pd.DataFrame({"class":agree("gcls"),"carries TAIR10 gene":agree("lo_any"),"TAIR10 gene set":agree("lo_set"),
                 "carries Helixer-only gene":agree("he_only")})
first=multi.sort_values("carrier_rank").drop_duplicates("key").set_index("key")
A_["first_class"]=first.gcls.reindex(A_.index)
print("UNCONDITIONAL AGREEMENT ACROSS CARRIERS (share of events whose carriers all give the same call;\ndominated by events with no gene in any carrier -- the conditional numbers below are the informative ones)\n")
print((100*A_.drop(columns=["first_class"]).mean()).round(1).to_string())
byc=A_.groupby("first_class").agg(n=("class","size"),same_class=("class","mean"),same_gene_set=("TAIR10 gene set","mean")).reindex(GO_+["no gene"])
byc[["same_class","same_gene_set"]]*=100
print("\nby the class read from the first carrier\n"); print(byc.round(1).to_string())
# among events that some carrier calls gene-carrying: how many carriers agree
pos=multi.groupby("key").agg(k=("lo_any","sum"),n=("lo_any","size"))
pos=pos[pos.k>0]
print(f"\nevents where >= 1 carrier finds a TAIR10 gene: {len(pos):,}; found by every carrier: {100*(pos.k==pos.n).mean():.1f}%")
hp=multi.groupby("key").agg(k=("he_only","sum"),n=("he_only","size")); hp=hp[hp.k>0]
print(f"events where >= 1 carrier finds a Helixer-only gene: {len(hp):,}; found by every carrier: {100*(hp.k==hp.n).mean():.1f}%")
g_=multi.groupby("key").filter(lambda x:x.lo_any.all())
print(f"of events where every carrier finds a TAIR10 gene ({g_.key.nunique():,}), carriers agree on exactly which genes: "
      f"{100*g_.groupby('key').lo_set.nunique().eq(1).mean():.1f}%")
print("\nEVENTS WHOSE CARRIERS DISAGREE ON THE CLASS: which classes they split between\n")
dis=multi.groupby("key").gcls.agg(lambda s:" | ".join(sorted(set(s))))
dis=dis[dis.str.contains("\\|")]
print(dis.value_counts().head(12).to_string())
print("\n  dispersed_dup vs relocated differ only in the carrier's copy count ELSEWHERE in its genome, which")
print("  can genuinely differ between accessions; the other splits are annotation or placement noise.")
RD.update(conc_lo=100*(pos.k==pos.n).mean(),conc_set=100*g_.groupby("key").lo_set.nunique().eq(1).mean(),conc_he=100*(hp.k==hp.n).mean())
"""

code_read = r'''# "Reading it": the prose of the notebook, every number taken from the tables printed above (RD, filled by each section)
ic,dc,L,LG,LK=RD["ins_cls"],RD["del_cls"],RD["land"],RD["land_gene"],RD["land_gene_kind"]
W,G4,REL_,SZ,RP=RD["what"],RD["gcls"],RD["rel"],RD["size_cls"],RD["size_repl"]
oth=[c for c in L.index if c!="CDS"]; nl=[c for c in L.index if L.loc[c].idxmax()=="nothing identified"]
gain=["local_dup","dispersed_dup","relocated"]; mid=["300-1k","1k-3k","3k-10k"]; ot=RD["only_te"]
P_=[f"""# Reading it

Every number below is computed from the tables printed in the sections above (panel {PANEL}).

### The classes (sections 1–3)

**The classes.** Of {RD['n_ins']:,} insertion events, {ic.get('TE',0):.1f}% are TE
(≥ 50% TE, no gene), {ic.get('partial TE',0):.1f}% partial TE (10–50%), {ic.get('simple repeat',0):.1f}% simple repeat (≥ 50% simple
repeat) and {ic.get('nothing identified',0):.1f}% have nothing identified (short: median {RD['ins_nothing_med']:.0f} bp).
{RD['ins_gene']:.1f}% carry a gene: a known gene (TAIR10 copy, allelic version or organellar) in {RD['ins_known']:.1f}%, an
unannotated one in {RD['ins_unann']:.1f}%. Of {RD['n_del']:,} deletions, {dc.get('TE',0):.1f}% are TE and
{dc.get('nothing identified',0):.1f}% nothing identified, and {RD['del_gene']:.1f}% remove a Col-0 gene. {RD['unread_pct']:.1f}% of
insertions ({RD['unread_n']:,}) could not be placed in a carrier assembly, so their gene content was not read; they are
classified by TE content alone.

**By sequence.** Gene-carrying SVs are {RD['gene_ev']:.1f}% of events but
{RD['gene_bp']:.1f}% of the SV sequence (median length {RD['gene_med']/1e3:.1f} kb against {RD['rest_med']:.0f} bp).
{RD['gene_te']:.1f}% of their sequence is TE. By kind: gene-carrying insertions are
{RD['ins_gene']:.1f}% of insertions and {RD['ins_gene_bp']:.1f}% of inserted sequence; deletions that remove a Col-0 gene are
{RD['del_gene']:.1f}% of deletions and {RD['del_gene_bp']:.1f}% of deleted sequence.

**Where they land (section 3).** Insertions and deletions pooled, located at the catalogue's two flanking bases next
to the variable segment. The TE class is {L.loc['TE','TE']:.0f}% of SVs landing in annotated TEs, {L.loc['promoter','TE']:.0f}% of those
landing in promoters, {L.loc['intergenic','TE']:.0f}% of those in intergenic sequence and {L.loc['CDS','TE']:.0f}% of those in CDS. The
gene classes are {LG['CDS']:.1f}% of SVs landing in CDS (insertions {LK.loc['CDS','ins']:.1f}%, deletions {LK.loc['CDS','del']:.1f}%),
against {LG[oth].min():.1f}–{LG[oth].max():.1f}% elsewhere. Nothing identified is the largest class at {len(nl)} of the {len(L)} landing
sites ({', '.join(nl)}).

### The genes in insertions (section 4)

**TE genes among the gene models in insertions.** {RD['any_model']:.1f}% of placed insertions carry some gene model, but only
{RD['counts']:.1f}% carry a gene that is not the TE's own. Of the {RD['n_models']:,} gene models carried, {RD['te_gene']:.0f}% are TE
genes: TE proteins ({W['Helixer-only, TE protein']:.0f}%, most often matching {RD['te_prot_sf']} proteins), TE-derived TAIR10 loci
({W['TAIR10 gene, TE-derived']:.0f}%; the commonest {RD['top_td']}, {RD['top_td_name'] or 'unnamed'}) and paralogues of TE-derived
Col-0 genes ({W['Helixer-only, TE-derived paralogue']:.0f}%). They are {RD['te_gene_te']:.0f}% of the gene
models in insertions that are at least half TE, {RD['te_gene_none']:.0f}% in insertions with no TE. Per insertion, of the
insertions carrying any gene model, {ot[IT[0]]:.0f}% of those at least half TE carry only TE genes, against {ot[IT[1]]:.0f}% of
partly-TE and {ot[IT[2]]:.0f}% of TE-free ones. The gene models that count as genes: TAIR10 genes ({W['TAIR10 gene, not TE']:.0f}% of models)
and diverged copies of non-TE Col-0 genes ({W['Helixer-only, non-TE paralogue']:.0f}%; median {RD['ntp_id']:.0f}% identity, the
commonest {' and '.join(RD['ntp_top'])}). The protein calls agree with where the coding sequence sits:
{RD['te_prot_in']:.0f}% of TE proteins lie inside TE sequence (≥ 90% of their coding sequence), {RD['ntp_out']:.0f}% of non-TE
paralogues outside it (< 10%). The other {W.get('Helixer-only, no protein hit',0):.0f}% of models have no protein match.

**What the known genes are.** Among placed insertions, {RD['gain']:.1f}% carry a TAIR10 gene copy that is a gain in the
carrier: a tandem copy at or within 10 kb of the site ({G4['local_dup']:.1f}%), a dispersed extra copy
({G4['dispersed_dup']:.1f}%), or the carrier's only copy sitting elsewhere than in Col-0 ({G4['relocated']:.1f}%).
{REL_.loc[gain,'pct_whole'].min():.0f}–{REL_.loc[gain,'pct_whole'].max():.0f}% of these copies are whole coding sequences. Tandem copies
have an intact reading frame {REL_.loc['local_dup','pct_intact_orf']:.0f}% of the time and dispersed ones
{REL_.loc['dispersed_dup','pct_intact_orf']:.0f}%, "relocated" ones {REL_.loc['relocated','pct_intact_orf']:.0f}% ({REL_.loc['relocated','pct_unnamed']:.0f}%
of them unnamed). Another {G4['allelic']:.1f}% hold the carrier's divergent version of the same gene at the same place
(replacement records, not gains), and {G4['organellar']:.1f}% carry chloroplast or mitochondrial genes.

**Candidates for genes absent from Col-0.** {RD['nh_ev']} TE-free insertions with no TAIR10 gene carry only Helixer
models with no protein hit ({RD['nh_n']} models, median {RD['nh_aa']:.0f} aa). {RD['nh_ge2']} are carried by ≥ 2 founders, so they
are not just singleton noise, but short proteins with no homologue are also what false ab initio predictions look like.
They are not counted as genes.

**Do the calls hinge on one assembly?** (section 4.4) When one carrier finds a TAIR10 gene in the insertion, every
other carrier finds it in {RD['conc_lo']:.0f}% of events, and when they all find one they agree on exactly which genes in
{RD['conc_set']:.0f}%. Helixer-only genes replicate in {RD['conc_he']:.0f}%. Which classes the disagreeing events split between is
printed in 4.4; `dispersed_dup` vs `relocated` can be real (the carriers differ in copy number elsewhere in the genome).

### TE content (sections 5–7)

**TE content and length** (section 5; insertions and deletions pooled). The TE class is {SZ.loc['<100','TE']:.0f}% of SVs
under 100 bp and {SZ.loc['3k-10k','TE']:.0f}% at 3–10 kb; below 100 bp, {SZ.loc['<100','nothing identified']:.0f}% have nothing
identified. Above 10 kb the TE class is {SZ.loc['>10k','TE']:.0f}%, and {SZ.loc['>10k',GENEC].sum():.0f}% of those SVs carry a gene. TE
content and length are related for a biological and a methodological reason (detection power); the graded TE fraction
lets an analysis stratify on size instead of deciding which. Replacement records are in the TE class in {RP.loc[mid,'% TE replacement'].min():.0f}–{RP.loc[mid,'% TE replacement'].max():.0f}%
of SVs from 300 bp to 10 kb against {RP.loc[mid,'% TE clean'].min():.0f}–{RP.loc[mid,'% TE clean'].max():.0f}% of clean records, and
{RP.loc['>10k','% TE replacement']:.0f}% against {RP.loc['>10k','% TE clean']:.0f}% above 10 kb."""+(
" Above 300 bp they reach the TE class less often than clean records, so they are better analysed as their own group."
if (RP.loc[mid+['>10k'],'% TE replacement']<RP.loc[mid+['>10k'],'% TE clean']).all() else "")]
if "cw" in RD:
    (P1,_,_),(P2,_,_)=RD["cw"].values(); w1=P1.cold>P1.warm; tr=next(iter(RD.get("trend",{}).values()),None)
    P_.append(f"""**Cold-origin carriers** (section 6.1). Within carrier-count strata, insertions carried by cold-origin founders
are in the TE class more often in {int(w1.sum())} of {len(P1)} strata (by {(P1.cold-P1.warm)[w1].min():.1f}–{(P1.cold-P1.warm)[w1].max():.1f}
points there); among singletons, where `carrier_bio1` is cleanest, {P1.loc['1','cold']:.1f}% vs {P1.loc['1','warm']:.1f}%. Counting
minor-allele presence (insertions and deletions pooled) gives {int((P2.cold>P2.warm).sum())} of {len(P2)}."""+("" if tr is None else f"""
Along the temperature range (section 6.2), among singleton insertions from the coldest to the warmest well-populated
bin, Helitrons change by {tr['Helitron']:+.1f} points and Copia by {tr['LTR/Copia']:+.1f}, within a composition that must sum to 100%;
the warmest bins rest on few founders."""))
F=RD["fam_land"]; o_=[c for c in F.index if c!="CDS"]
P_.append(f"""**TE in coding sequence** (section 7.1). Of TE-class SVs landing in CDS, {F.loc['CDS','LTR/Copia']:.0f}% are Copia and
{F.loc['CDS','LTR/Gypsy']:.0f}% Gypsy; Copia is {F.loc[o_,'LTR/Copia'].min():.0f}–{F.loc[o_,'LTR/Copia'].max():.0f}% elsewhere. Helitrons are
{F.loc[o_,'Helitron'].min():.0f}–{F.loc[o_,'Helitron'].max():.0f}% of TE-class SVs elsewhere and {F.loc['CDS','Helitron']:.0f}% in CDS.""")
if "sfs" in RD:
    T_,C_=RD["sfs"],RD["sfs_cr"]; sf_=[g for g in GORD if g!="LTR/Copia"]; d_=C_["all"]-C_["cr50"]
    P_.append(f"""**How private the families are** (section 7.2; folded, minor-allele counts). {T_.loc['ONSEN (ATCOPIA78)','pct_mac1']:.1f}%
of ONSEN events have a minor-allele count of 1, against {T_.loc['LTR/Copia','pct_mac1']:.0f}% for LTR/Copia,
{T_.loc[sf_,'pct_mac1'].min():.0f}–{T_.loc[sf_,'pct_mac1'].max():.0f}% for the other TE superfamilies, {T_.loc['carries a gene','pct_mac1']:.0f}% for
gene-carrying SVs and {T_.loc['no TE','pct_mac1']:.0f}% for SVs with no TE. Across families with ≥ 30 TE-class events, Spearman ρ
between median divergence from the consensus and the singleton share is {RD['fam_rho']:+.2f} (p = {RD['fam_p']:.1g}). Restricting
to events called in ≥ 50% of founders changes the shares by {-d_.max():+.1f} to {-d_.min():+.1f} points (ONSEN {C_.loc['ONSEN','cr50']:.1f}%); the
gene-carrying SVs go from {C_.loc['carries a gene','all']:.0f}% to {C_.loc['carries a gene','cr50']:.0f}%"""+(
", the largest drop: part of their privacy is long-read-only calls." if d_.idxmax()=="carries a gene" else "."))
if "on_n" in RD:
    s_=list(RD["on_strata"].values())
    P_.append(f"""**ONSEN** (section 7.3). {RD['on_n']} TE-class events ({RD['on_del']} of them deletions), median {RD['on_div']:.1f}%
from the consensus (other TE class {RD['bg_div']:.1f}%) and median {RD['on_size']/1e3:.1f} kb. Cold-origin carriers are enriched
in {s_[0][0]}/{s_[0][1]} carrier-count strata in the Col-0 orientation and {s_[1][0]}/{s_[1][1]} by minor-allele presence.
{RD['on_carry']} of {RD['on_nf']} founders carry at least one copy. Climate association: {RD['on_ols']:+.2f} copies per °C without
kinship, {RD['on_k']:+.2f} ± {RD['on_kse']:.2f} with it (p = {RD['on_kp']:.2g}), kinship variance share {RD['on_h2']:.2f}
{'(at its boundary, where the standard error is not trustworthy)' if RD['on_h2']>0.99 else ''}. Origin climate and ancestry
are deeply confounded in this species.""")
if "cw" not in RD:
    P_.append(f"""Sections 6, 7.2 and 7.3 are not built for panel {PANEL} (see the note in place of section 6).""")
P_.append("""### What is still open
- **Target site duplications are not used here.** A TSD is library-independent evidence that an insertion arose by
  transposition. They are in the classification table (`tsd_status`, within GraffiTE's single-copy scope); the counts
  and their caveats are in `TE_CLASSIFICATION_PIPELINE.md` §6, not printed here.
- **Gene content in the burden model** is Burden model 3 (TE sequence / carries a gene / other × location;
  `burden/`, *The three burden models* in `notebooks/paper_figures/README.md`).""")
display(Markdown("\n\n".join(P_)))
'''

md_methods = """## As run

Tables are read from the panel version's SV layer (`results/sv_adaptive` for arch3, `results/sv_adaptive_arch3v2` for
arch3v2; the setup cell prints it), the TE-derived gene list from `results/sv_adaptive` (panel-independent).

- **TE classification**: `graffite/sv_repeat_class_records.csv` and `sv_repeat_class_events.csv`
  (`_te_mask_prep.py` → `_submit_te_mask.sh` → `_te_classify.py`; TSDs from `_submit_graffite.sh`); the full route
  is in `r1_sv_negative_selection/TE_CLASSIFICATION_PIPELINE.md`. RepeatMasker 4.2, `-s`, low-complexity masking on,
  in the GraffiTE container (`f37674b`), library `telib/repbase_athrep.rm.lib` (RepBase 31.09 `athrep.ref`).
- **Events**: `sv_event_catalog.csv` (Truvari events: carrier count, `carrier_bio1`, landing site = the burden
  model's cascade, `context`); TE content per event from its representative record; gene content per event from
  `sv_event_gcargo.csv` (`_sv_gcargo_classes.py`) and, for the gene detail of section 4, `asm_genes/`.
- **Gene content**: carrier-assembly gene calls from `_insertion_asm_genes.py` via `_submit_asm_genes.sh`
  (`asm_genes/insertion_asm_genes_Chr*.csv`, one call per event; `insertion_asm_genes_long_Chr*.csv`, up to 3
  carriers per event for section 4.4; 1001G+ Liftoff-TAIR10 + Helixer annotations only).
- **Gene rules**: `_te_derived_genes.py` (TE-derived TAIR10 genes, `tair10_te_derived_genes.csv`) and
  `_helixer_only_protein_check.py` (blastp of every Helixer-only protein against the Borredá et al. TE proteins and
  TAIR10 proteins, `helixer_only_proteins.csv`)."""

md_build = """# 1 · How the classification is built

Two pipelines read the content of every SV, one for TE sequence and one for genes. Their output is two axes (TE content
× gene content), whose cells are then collapsed into 8 classes (1c)."""

md_cls = """## 1c · From TE content and gene content to 8 classes

Every event sits in one cell of a table: its **TE content** (1a) on one axis, its **gene content** (1b) on the other.

- TE content: *mostly TE* (≥ 50% of the sequence masked as TE), *partly TE* (≥ 10%, < 50%), *simple repeat* (< 10% TE,
  ≥ 50% simple repeat / low complexity), *no repeat identified* (the rest). The 10% and 50% floors are `TE_FLOOR` and
  `SIMPLE_MIN` of `_sv_gcargo_classes.py` (set 2026-10-08; before, any masked base counted).
- Gene content, insertions: a *TAIR10 gene copy* (`local_dup`, `dispersed_dup`, `relocated`), *organellar genes*,
  the *allelic gene version* (all three "known genes"), an *unannotated gene* (Helixer-only, protein-supported), *no
  gene*, or *not read*: no carrier assembly placed the insertion (no 1001G+ carrier, or placement failed), so it is
  classified by its TE content alone.
- Gene content, deletions: a *Col-0 gene* (a protein-coding gene with ≥ 50% of its CDS deleted) or *no gene*.

The TE's own genes do not count on any path (1b, Steps 5b and 6). The cells collapse into **8 classes**:

| class | cells |
|---|---|
| TE | ≥ 50% TE, no gene |
| partial TE | < 50% TE, no gene |
| known gene + TE | a known gene (TAIR10 copy, allelic version, organellar; for a deletion, a Col-0 gene) in a sequence with TE (mostly or partly TE) |
| unannotated gene + TE | a protein-supported Helixer-only gene in an insertion with TE |
| known gene, no TE | a known gene in a sequence with no TE (simple repeat only, or no repeat) |
| unannotated gene, no TE | a protein-supported Helixer-only gene in an insertion with no TE |
| simple repeat | only simple repeat / low complexity, no gene |
| nothing identified | no repeat and no gene |

Both gene classes are split by the same rule: does the sequence carry at least 10% TE or not. An event that carries both a
known and an unannotated gene counts as known. Deletions have no unannotated class (Col-0 is fully annotated).

The class of every event is written once, by `_sv_gcargo_classes.py` (`sv_event_gcargo.csv`, column `cls`), and read
from there by this notebook, the burden models and the GEA cargo layer (`gea_sv_cargo_data.py`); the gene content of every
event (`gene_kind`, and `gene_called` False for an insertion no carrier placed) too. The cell below only lays the events
out on the two axes and checks that every cell maps to one class.

The figure pools insertions and deletions on one gene axis: *known gene* (a TAIR10 copy, allelic version or organellar
gene in an insertion; a Col-0 gene removed by a deletion), *unannotated gene*, *no gene*, *not read*. It shows how
each cell becomes a class (cells with few events drawn at a minimum height so their labels stay legible); the table
under it splits every cell into insertions and deletions. These classes are used in every section below."""

code_cls = r"""# ---- every SV event, insertions and deletions, with its TE content, gene content and class ----
# location, size, carriers and passes: the catalogue; class and gene content: sv_event_gcargo.csv (_sv_gcargo_classes.py,
# the one source the burden models and the GEA cargo layer also read); TE content: the representative record's class
CE=pd.read_csv(f"{G}/sv_event_catalog.csv",usecols=["key","kind","size_bp","n_carriers","n_called","carrier_bio1","context","passes"])
EVR=pd.read_csv(f"{G}/graffite/sv_repeat_class_events.csv",usecols=["rep_key","span_te","span_simple","top_family",
                "top_superfamily","top_div"]).rename(columns={"rep_key":"key"})
EVT=CE.merge(EVR,on="key",validate="1:1").merge(R[["key","seq_len","te_bp","hprc_type","unshared_bp"]],on="key",validate="1:1")
EVT=EVT.merge(pd.read_csv(f"{G}/sv_event_gcargo.csv",usecols=["key","cls","gene_kind","gene_called"],keep_default_na=False),
              on="key",validate="1:1"); assert len(EVT)==len(CE)
EVT["repl"]=(EVT.hprc_type=="COMPLEX")|(EVT.unshared_bp>0)
# the two axes of the figure: TE content at the class thresholds, and gene content pooled over insertions and deletions
TEA=["mostly TE (>= 50%)","partly TE (10-50%)","simple repeat (>= 50%)","no repeat identified"]
EVT["te_ax"]=np.select([EVT.span_te>=.5,EVT.span_te>=TE_FLOOR,EVT.span_simple>=SIMPLE_MIN],TEA[:3],TEA[3])
GNP=["known gene","unannotated gene","no gene","not read (not placed)"]
EVT["gene_p"]=np.select([EVT.gene_kind=="known",EVT.gene_kind=="unannotated",~EVT.gene_called],[GNP[0],GNP[1],GNP[3]],GNP[2])
EVT["cell"]=EVT.te_ax.str.replace(r" \(.*\)","",regex=True)+" + "+EVT.gene_p
assert (EVT.groupby("cell").cls.nunique()==1).all()                    # every cell maps to one class, insertions and deletions alike
# section 4 splits the known genes of placed insertions by relation (gcls, from asm_genes): same gene calls as gcargo
k_=EVT.set_index("key").gene_kind.reindex(PL.key).to_numpy()
assert (np.select([PL.gcls.isin(PRI),PL.gcls=="no gene"],["known",""],"unannotated")==k_).all(), "gene calls differ from sv_event_gcargo.csv"
IC=["TE","partial TE","known gene + TE","unannotated gene + TE",            # every class with TE first, then genes
    "known gene, no TE","unannotated gene, no TE","simple repeat","nothing identified"]   # without TE, then no TE
ICC={"known gene + TE":"#5E7F46","known gene, no TE":"#1F3315","unannotated gene + TE":"#D48241","unannotated gene, no TE":"#C9A227",
     "TE":"#B04A00","partial TE":"#E8BE97","simple repeat":"#8C8C8C","nothing identified":"#BDBDBD"}
GENEC=["known gene + TE","unannotated gene + TE","known gene, no TE","unannotated gene, no TE"]   # gene-carrying
EI=EVT[EVT.kind=="ins"].copy(); ED=EVT[EVT.kind=="del"].copy()
assert set(PL.key)==set(EI.key[EI.gene_called]), "placed insertions (asm_genes) differ from gcargo gene_called"
# shared TE superfamily groups, used in sections 6-7
SFG={"RC/Helitron":"Helitron","LTR/Copia":"LTR/Copia","LTR/Gypsy":"LTR/Gypsy","LINE/L1":"LINE/L1",
     "DNA/MULE-MuDR":"MuDR","DNA/MuDR":"MuDR","DNA/PIF-Harbinger":"PIF-Harbinger","DNA/Harbinger":"PIF-Harbinger",
     "DNA/hAT":"hAT","DNA/HAT":"hAT","DNA/CMC-EnSpm":"CACTA","DNA/En-Spm":"CACTA"}
GORD=["Helitron","LTR/Copia","LTR/Gypsy","LINE/L1","MuDR","PIF-Harbinger","hAT","CACTA"]
GC={"Helitron":"#B04A00","LTR/Copia":"#1F4E79","LTR/Gypsy":"#4E81BD","LINE/L1":"#2F6B3A","MuDR":"#8B6BA8",
    "PIF-Harbinger":"#C9A227","hAT":"#8C564B","CACTA":"#D17FB0","other TE":"#BDBDBD","partial TE":"#E8BE97",
    "carries a gene":"#5E7F46","no TE":"0.45"}
def tegroup(d):                                                       # TE-class events by superfamily; the rest by class
    return np.where(d.cls=="TE",d.top_superfamily.map(SFG).fillna("other TE"),
                    np.where(d.cls.isin(GENEC),"carries a gene",np.where(d.cls=="partial TE","partial TE","no TE")))
EVT["tgrp"]=tegroup(EVT)
def sankey_cells(D,fname,lab,figh):
    MAP=D.groupby("cell").agg(n=("key","size"),cls=("cls","first"))
    MAP["order"]=MAP.cls.map({c:i for i,c in enumerate(IC)}); MAP=MAP.sort_values(["order","n"],ascending=[True,False])
    N=MAP.n.sum(); MINH=0.017*N; GAP=0.006*N; XL,XR,Wd=0.0,1.0,0.045
    MAP["h"]=np.maximum(MAP.n,MINH)                                    # tiny cells drawn at a minimum height
    used=[c for c in IC if c in set(MAP.cls)]; rh=MAP.groupby("cls").h.sum().reindex(used)
    def stack(hs,gap):
        y=hs.sum()+gap*(len(hs)-1); out={}
        for k,h in hs.items(): out[k]=(y-h,y); y-=h+gap
        return out
    LP=stack(MAP.h,GAP); RP=stack(rh,GAP*3)
    off=(MAP.h.sum()+GAP*(len(MAP)-1)-(rh.sum()+GAP*3*(len(rh)-1)))/2; RP={k:(a+off,b+off) for k,(a,b) in RP.items()}
    fig,a=plt.subplots(figsize=(11.5,figh)); a.set_axis_off(); rcur={c:RP[c][1] for c in used}
    for k,r in MAP.iterrows():
        l0,l1=LP[k]; c=r.cls
        a.add_patch(mpl.patches.Rectangle((XL,l0),Wd,l1-l0,color="0.55",lw=0))
        a.annotate(f"{k}  ({int(r.n):,})",xy=(XL-0.012,(l0+l1)/2),ha="right",va="center",fontsize=6.8)
        r1,r0=rcur[c],rcur[c]-r.h; rcur[c]-=r.h
        t=np.linspace(0,1,80); sm=t*t*(3-2*t); xs=XL+Wd+(XR-Wd-XL-Wd)*t
        a.fill_between(xs,l0+(r0-l0)*sm,l1+(r1-l1)*sm,color=ICC[c],alpha=0.45,lw=0)
    for c in used:
        r0,r1=RP[c]; nn=int(MAP[MAP.cls==c].n.sum())
        a.add_patch(mpl.patches.Rectangle((XR-Wd,r0),Wd,r1-r0,color=ICC[c],lw=0))
        a.annotate(f"{c}  ({nn:,}; {100*nn/N:.1f}%)",xy=(XR+0.012,(r0+r1)/2),ha="left",va="center",fontsize=8.2,color=ICC[c])
    top=max(MAP.h.sum()+GAP*(len(MAP)-1),rh.sum())
    a.set_xlim(-0.55,1.42); a.set_ylim(-GAP,top+GAP*4)
    a.annotate(lab,xy=(-0.55,top+GAP*2.5),fontsize=9,color="0.3")
    save(fig,fname,nb=True); plt.show()
    return MAP
MAP=sankey_cells(EVT,"cargorm_cells_to_classes","",8.6)
print(f"SV events: {len(EVT):,} ({len(EI):,} with the segment absent from Col-0, i.e. insertions; {len(ED):,} present in Col-0, "
      f"i.e. deletions)")
print(f"gene content not read (an insertion no carrier assembly placed): {int((EVT.gene_p=='not read (not placed)').sum()):,} "
      f"({100*(EVT.gene_p=='not read (not placed)').mean():.1f}% of SVs); classified by TE content alone\n")
print("every cell and its class (SV events, pooled; ins / del = which allele Col-0 carries)\n")
t=MAP[["cls","n"]].rename(columns={"n":"events"})
t["% of SVs"]=(100*t.events/t.events.sum()).round(2)
t["ins"]=EVT[EVT.kind=="ins"].groupby("cell").size().reindex(t.index).fillna(0).astype(int)
t["del"]=EVT[EVT.kind=="del"].groupby("cell").size().reindex(t.index).fillna(0).astype(int)
print(t.to_string())
RP_=pd.read_csv(f"{G}/sv_event_classes.csv",usecols=["key","replacement"]).set_index("key").replacement.reindex(EVT.key)
assert RP_.notna().all()
print(f"\nlarge replacements (other allele >= 50% of the classified one; sv_event_classes.csv `replacement`; not the `repl` records of 1a): {int(RP_.sum()):,} of {len(EVT):,} "
      f"events ({100*RP_.mean():.1f}%), {int(RP_[EVT.passes.to_numpy()].sum())} of {int(EVT.passes.sum()):,} passing")
nr_=EI.gene_p=="not read (not placed)"
RD.update(n_ins=len(EI),n_del=len(ED),unread_n=int(nr_.sum()),unread_pct=100*nr_.mean())
"""

# ---- paper figures (not exported yet): the classification Sankey, and the class composition (events, bp, size) ----
md_paper = """## Paper figures

The three supplementary figures planned for the paper, in the paper style (`paper_style.py`,
`paper_figures/CONVENTIONS.md`), exported to `paper_figures/sv_classes/` (1, 2) and `paper_figures/sv_insertion_genes/`
(3) when the notebook is built on the paper's panel (arch3v2); on another panel they go to its working-plot folder
(`notebooks/plots/paper_figures/` for arch3; the setup cell prints where). They use the classes built in 1c just above;
everything else in the notebook is the working analysis.

1. **How each SV event is classified**: TE content × gene content (left) → the 8 classes (right), every SV event,
   insertions and deletions pooled. "Gene content unknown" = an insertion no carrier assembly placed, classified by its
   TE content alone.
2. **The classes**: **A** number of SV events and **B** Mb of SV sequence by class, for all SV events and for those the
   analyses keep (the catalogue's `passes`: minor allele carried by ≥ 2 founders, called in ≥ 90% of founders; the
   burden and spectrum set); **C** size of every SV event, stacked by class.
3. **Genes in TE insertions are mostly TE genes**: every gene model carried by a placed insertion, by what it is
   (a non-TE gene, which counts; a TE gene; no protein match) and the TE content of the insertion (simplified 4.1a)."""

code_paper_sankey = r"""
RN = lambda k: k.replace("not read (not placed)", "gene content unknown")
with PS.style():
    D_ = EVT; M_ = D_.groupby("cell").agg(n=("key", "size"), cls=("cls", "first"))
    M_["order"] = M_.cls.map({c: i for i, c in enumerate(IC)}); M_ = M_.sort_values(["order", "n"], ascending=[True, False])
    N_ = M_.n.sum(); MINH = 0.03 * N_; GAP = 0.008 * N_; XL, XR, Wd = 0.0, 1.0, 0.035
    M_["h"] = np.maximum(M_.n, MINH)
    used = [c for c in IC if c in set(M_.cls)]; rh = M_.groupby("cls").h.sum().reindex(used)
    def stack(hs, gap):
        y = hs.sum() + gap * (len(hs) - 1); out = {}
        for k, h in hs.items(): out[k] = (y - h, y); y -= h + gap
        return out
    LP = stack(M_.h, GAP); RP = stack(rh, GAP * 3)
    off = (M_.h.sum() + GAP * (len(M_) - 1) - (rh.sum() + GAP * 3 * (len(rh) - 1))) / 2; RP = {k: (a + off, b + off) for k, (a, b) in RP.items()}
    fig, a = plt.subplots(figsize=(PS.FULL_W, 5.0)); a.set_axis_off(); a.grid(False); rcur = {c: RP[c][1] for c in used}
    t = np.linspace(0, 1, 80); sm = t * t * (3 - 2 * t); xs = XL + Wd + (XR - Wd - XL - Wd) * t
    for k, r in M_.iterrows():
        l0, l1 = LP[k]; c = r.cls
        a.add_patch(mpl.patches.Rectangle((XL, l0), Wd, l1 - l0, color="0.55", lw=0))
        a.annotate(f"{RN(k)}  ({int(r.n):,})", xy=(XL - 0.012, (l0 + l1) / 2), ha="right", va="center", fontsize=PS.LEGEND)
        r1, r0 = rcur[c], rcur[c] - r.h; rcur[c] -= r.h
        a.fill_between(xs, l0 + (r0 - l0) * sm, l1 + (r1 - l1) * sm, color=ICC[c], alpha=0.45, lw=0)
    for c in used:
        r0, r1 = RP[c]; nn = int(M_[M_.cls == c].n.sum())
        a.add_patch(mpl.patches.Rectangle((XR - Wd, r0), Wd, r1 - r0, color=ICC[c], lw=0))
        a.annotate(f"{c}  ({nn:,}; {100 * nn / N_:.0f}%)", xy=(XR + 0.012, (r0 + r1) / 2), ha="left", va="center",
                   fontsize=PS.SIZE, color=ICC[c] if c not in ("partial TE", "nothing identified") else "0.35")
    top = max(M_.h.sum() + GAP * (len(M_) - 1), rh.sum())
    a.set_xlim(-0.62, 1.45); a.set_ylim(-GAP, top + GAP)
    PS.save(fig, "sv_classes", "sv_classification"); plt.show()
"""

code_paper_classes = r"""
from matplotlib.patches import Patch
PASS = EVT[EVT.passes.astype(bool)]                                    # the catalogue's one filter (sv_event_catalog.csv)
SETS = [(1.0, "all SV events", EVT), (0.0, "passing events\n(burden, spectra)", PASS)]   # no ≥: the PDF core font has no such glyph (CONVENTIONS)
with PS.style():
    fig = plt.figure(figsize=(PS.FULL_W, 4.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.35], hspace=0.55, wspace=0.12)
    axA, axB, axC = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])
    for a, w, xl in ((axA, None, "SV events (thousands)"), (axB, "seq_len", "Mb of SV sequence")):
        sc = 1e3 if w is None else 1e6
        for y, _, D in SETS:
            v = (D.groupby("cls").size() if w is None else D.groupby("cls")[w].sum()).reindex(IC).fillna(0) / sc; left = 0
            for k, x in v.items():
                a.barh(y, x, left=left, color=ICC[k], height=0.62, edgecolor="white", lw=0.4); left += x
        a.set_yticks([s_[0] for s_ in SETS]); a.set_yticklabels([s_[1] for s_ in SETS] if w is None else [""] * len(SETS))
        a.set_ylim(-0.55, 1.55); a.set_xlabel(xl); TH.grid_only(a, "x")
    bins = np.logspace(np.log10(51), 5.5, 46)
    hn_ = axC.hist([EVT.loc[EVT.cls == c, "size_bp"].clip(lower=51) for c in IC], bins=bins, stacked=True,
                   color=[ICC[c] for c in IC], edgecolor="white", lw=0.25)[0]
    ytop = 1000 * np.ceil(1.4 * hn_[-1].max() / 1000)                  # headroom for the legend (arch3: 12,000)
    axC.set_xscale("log"); axC.set_xlim(50, 10 ** 5.5); axC.set_ylim(0, ytop); axC.set_xlabel("SV length (bp)"); axC.set_ylabel("SV events")
    TH.grid_only(axC, "y")
    axC.legend(handles=[Patch(color=ICC[k], label=k) for k in IC], loc="upper right", ncol=2)
    for a, l in zip((axA, axB, axC), "ABC"): PS.panel(a, l)
    PS.save(fig, "sv_classes", "sv_class_composition"); plt.show()
rows = []
for _, lab, D in SETS:
    rows.append(pd.DataFrame({"set": lab.replace("\n", " "), "events": D.groupby("cls").size(),
                              "% events": 100 * D.groupby("cls").size() / len(D),
                              "Mb": D.groupby("cls").seq_len.sum() / 1e6,
                              "% bp": 100 * D.groupby("cls").seq_len.sum() / D.seq_len.sum()}).reindex(IC))
print(f"all SV events: {len(EVT):,} ({EVT.seq_len.sum() / 1e6:.1f} Mb); passing: {len(PASS):,} "
      f"({PASS.seq_len.sum() / 1e6:.1f} Mb)")
print(pd.concat(rows).round(1).to_string())
print(f"largest SV: insertion {EI.size_bp.max():,} bp, deletion {ED.size_bp.max():,} bp")
"""

code_paper_tegenes = r"""
# every gene model carried by a placed insertion (as in 4.1), collapsed to: counts as a gene / TE gene / no protein match
ITC_ = lambda te: np.select([te >= .5, te > 0], ["50% TE or more", "under 50% TE"], "no TE")   # no ≥ / <: WinAnsi labels (CONVENTIONS)
IT_ = ["50% TE or more", "under 50% TE", "no TE"]
B1 = GEA.merge(PL[["key", "span_te"]], on="key", suffixes=("", "_")) if "span_te" not in GEA else GEA.copy()
B1["grp"] = np.where(B1.te_derived, "TE gene", "non-TE gene")
B2 = HPR.merge(PL[["key", "span_te"]], on="key")
B2["grp"] = B2.protein_class.map({"non-TE paralogue": "non-TE gene", "TE-like paralogue": "TE gene", "TE protein": "TE gene",
                                  "no hit": "no protein match"})
GM_ = pd.concat([B1[["key", "grp", "span_te"]], B2[["key", "grp", "span_te"]]], ignore_index=True); GM_["ins_te"] = ITC_(GM_.span_te)
GRP_ = ["non-TE gene", "TE gene", "no protein match"]; GRC_ = {"non-TE gene": "#2F4A1F", "TE gene": "#B04A00", "no protein match": "0.75"}
ct = pd.crosstab(GM_.ins_te, GM_.grp).reindex(index=IT_, columns=GRP_).fillna(0); sh = ct.div(ct.sum(1), axis=0)
with PS.style():
    fig, a = plt.subplots(figsize=(PS.HALF_W, 1.9))
    y = np.arange(len(IT_))[::-1]; left = np.zeros(len(IT_))
    for g in GRP_:
        a.barh(y, sh[g], left=left, color=GRC_[g], height=0.62, edgecolor="white", lw=0.4, label=g); left += sh[g].to_numpy()
    a.set_yticks(y); a.set_yticklabels([f"insertions, {i}" for i in IT_]); a.set_xlim(0, 1)
    a.xaxis.set_major_formatter(mpl.ticker.PercentFormatter(1.0)); a.set_xlabel("Gene models carried"); TH.grid_only(a, "x")
    a.legend(loc="upper center", bbox_to_anchor=(0.4, -0.38), ncol=3, handlelength=1.0, columnspacing=1.0)
    PS.save(fig, "sv_insertion_genes", "te_genes_in_insertions"); plt.show()
print("gene models carried by placed insertions, by what they are and the insertion's TE content (% of row; n)")
print(pd.concat([(100 * sh).round(1), ct.sum(1).astype(int).rename("n gene models")], axis=1).to_string())
print(f"all: {len(GM_):,} gene models; TE genes {100 * (GM_.grp == 'TE gene').mean():.1f}%")
"""

md_tot = """# 2 · The classes

Every SV event by class, insertions and deletions pooled: an SV is a presence/absence polymorphism of a segment, and
the insertion/deletion label only records which allele Col-0 carries. **a** number of events, **b** base pairs of
classified sequence (the segment itself: the inserted ALT of an insertion, the deleted REF of a deletion), for all SVs
and for those in the burden model (called in ≥ 90% of founders, ≥ 2 carriers of the minor allele). **c** the size of every
SV, as one stacked count histogram split by class.

SVs whose segment is present in Col-0 (deletions) stop well short of the longest insertions, because the flattened
VCF caps them (the largest of each kind and the count above 100 kb are printed below). The tail above 100 kb is
therefore insertions only by construction, not by biology."""

code_tot = r"""from matplotlib.patches import Patch
DARK={"known gene + TE","known gene, no TE","unannotated gene + TE","TE","simple repeat"}
def bars(spec,fname,h):
    fig,axs=plt.subplots(1,2,figsize=(14,h),gridspec_kw=dict(wspace=0.12))
    for a,(w,xl,fmt,lab) in zip(axs,((None,"SV events",lambda v:f"{v:,.0f}","a"),
                                     ("seq_len","Mb of SV sequence",lambda v:f"{v/1e6:,.1f} Mb","b"))):
        style(a); xmax=max(len(D) if w is None else D[w].sum() for _,_,D in spec)
        for y,_,D in spec:
            tot=len(D) if w is None else D[w].sum()
            v=(D.groupby("cls").size() if w is None else D.groupby("cls")[w].sum()).reindex(IC).fillna(0); left=0
            for k,x in v.items():
                a.barh(y,x,left=left,color=ICC[k],height=0.62,edgecolor="white",lw=0.6)
                if x/xmax>=0.06: a.text(left+x/2,y,f"{fmt(x)}\n{100*x/tot:.0f}%",ha="center",va="center",fontsize=6.6,
                                        color="white" if k in DARK else "0.15")
                left+=x
            a.annotate(fmt(tot),xy=(tot,y),xytext=(4,0),textcoords="offset points",va="center",fontsize=7,color="0.35")
        a.set_yticks([s_[0] for s_ in spec]); a.set_yticklabels([s_[1] for s_ in spec] if w is None else [""]*len(spec),fontsize=8.5)
        a.set_xlim(0,xmax*1.12); a.set_xlabel(xl,fontsize=8.3)
        a.xaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda x,_,f=fmt: f(x).replace(" Mb","")))
        a.annotate(lab,xy=(0,1.03),xycoords="axes fraction",fontsize=8.6,color="0.3")
    fig.legend(handles=[Patch(color=ICC[k],label=k) for k in IC],loc="lower center",bbox_to_anchor=(0.5,-0.2),ncol=4,fontsize=7.4)
    save(fig,fname,nb=True); plt.show()
bars([(1.0,"all SVs",EVT),(0.0,"in the burden model",EVT[EVT.passes])],"cargorm_class_totals",2.9)
fig,a=plt.subplots(figsize=(11,3.6)); style(a,axis="y")
bins=np.linspace(np.log10(51),5.5,46)
a.hist([np.log10(EVT.loc[EVT.cls==c,"size_bp"].clip(lower=51)) for c in IC],bins=bins,stacked=True,color=[ICC[c] for c in IC],
       edgecolor="white",lw=0.3,label=IC)
dmax=ED.size_bp.max(); a.axvline(np.log10(dmax),color="0.4",lw=0.9,ls=(0,(4,2)))
a.annotate(f"largest deletion ({dmax/1e3:.0f} kb)",xy=(np.log10(dmax),0.97),xycoords=("data","axes fraction"),ha="right",va="top",
           fontsize=7,color="0.35",xytext=(-3,0),textcoords="offset points")
a.set_xlabel("size (log10 bp)",fontsize=8.5); a.set_ylabel("SV events",fontsize=8.5); a.legend(fontsize=6.6,loc="upper right")
a.annotate("c",xy=(0,1.04),xycoords="axes fraction",fontsize=8.6,color="0.3")
save(fig,"cargorm_class_size_stacked",nb=True); plt.show()
t=EVT.groupby("cls").agg(events=("key","size"),median_bp=("size_bp","median"),Mb=("seq_len",lambda x:x.sum()/1e6),
                         pct_singleton=("n_carriers",lambda x:100*(x==1).mean()),
                         pct_absent_from_Col0=("kind",lambda x:100*(x=="ins").mean())).reindex(IC)
t.insert(1,"%",(100*t.events/len(EVT)).round(1)); t["% of bp"]=(100*t.Mb/t.Mb.sum()).round(1)
print(f"SV EVENTS BY CLASS (n={len(EVT):,}; Mb of classified sequence; pct_absent_from_Col0 = share that are insertions)\n")
print(t.round(2).to_string()); print()
P_=EVT[EVT.passes]
print(f"in the burden model (n={len(P_):,}): % by class\n"); print((100*P_.cls.value_counts(normalize=True)).reindex(IC).round(1).to_string()); print()
g=EVT.cls.isin(GENEC)
print(f"gene-carrying SVs: {100*g.mean():.1f}% of events, {100*EVT[g].seq_len.sum()/EVT.seq_len.sum():.1f}% of SV sequence; "
      f"median {EVT[g].size_bp.median():,.0f} bp vs {EVT[~g].size_bp.median():,.0f} bp for the rest; "
      f"{100*EVT[g].te_bp.sum()/EVT[g].seq_len.sum():.1f}% of their sequence is TE")
print(f"  by which allele Col-0 has: insertions {100*EI.cls.isin(GENEC).mean():.1f}%, deletions {100*ED.cls.isin(GENEC).mean():.1f}% "
      f"(gene calls differ by kind: carrier assemblies for insertions, the Col-0 annotation for deletions)")
print(f"largest SV: insertion {EI.size_bp.max():,} bp, deletion {ED.size_bp.max():,} bp; SVs > 100 kb: "
      f"{int((EI.size_bp>1e5).sum())} insertions, {int((ED.size_bp>1e5).sum())} deletions")
gi_,gd_=EI.cls.isin(GENEC),ED.cls.isin(GENEC)
RD.update(ins_cls=100*EI.cls.value_counts(normalize=True),del_cls=100*ED.cls.value_counts(normalize=True),
          ins_nothing_med=EI[EI.cls=="nothing identified"].size_bp.median(),ins_gene=100*gi_.mean(),
          ins_known=100*EI.cls.str.startswith("known").mean(),ins_unann=100*EI.cls.str.startswith("unannotated").mean(),
          del_gene=100*gd_.mean(),gene_ev=100*g.mean(),gene_bp=100*EVT[g].seq_len.sum()/EVT.seq_len.sum(),
          gene_med=EVT[g].size_bp.median(),rest_med=EVT[~g].size_bp.median(),gene_te=100*EVT[g].te_bp.sum()/EVT[g].seq_len.sum(),
          ins_gene_bp=100*EI[gi_].seq_len.sum()/EI.seq_len.sum(),del_gene_bp=100*ED[gd_].seq_len.sum()/ED.seq_len.sum())
"""

md_heat = """# 3 · TE content, gene content, and where they land

Insertions and deletions pooled. **a**, **b** every SV event on the two axes of 1c at once, in share of events and of
SV sequence. The axes are not exclusive: an SV can be a TE that carries a gene, or a gene flanked by TE fragments.
**c** the classes by landing site (the burden model's cascade at the SV's two flanking bases: CDS > UTR > intron >
TE > promoter ≤ 1 kb > intergenic, first match wins).

⚠ The gene axis is measured differently for the two kinds: for a segment absent from Col-0 (insertion) it is read
from a carrier's genome assembly (the share of insertions placed is printed in 1b; the rest are *not read*), for a segment present in Col-0
(deletion) from the Col-0 annotation. Landing site is read at the catalogue's two flanking bases next to the SV's
variable segment (anchor base trimmed, `_sv_sfs_context.flanks`), so a deletion that removes a
whole gene lands where its breakpoints fall, not in the gene it removes."""

code_heat = r"""def heat(a,D,GN,w,lab,xl,ylab=True):
    ct=(D.groupby(["te_ax","gene_p"]).size() if w is None else D.groupby(["te_ax","gene_p"])[w].sum()).unstack().reindex(index=TEA,columns=GN).fillna(0)
    sh=100*ct/ct.values.sum()
    a.imshow(np.sqrt(sh.values),cmap="Greens",aspect="auto",vmin=0,vmax=np.sqrt(sh.values.max())*1.05)
    for i in range(len(TEA)):
        for j in range(len(GN)):
            v=sh.values[i,j]; n=ct.values[i,j]
            a.text(j,i,f"{v:.1f}%\n"+(f"{int(n):,}" if w is None else f"{n/1e6:.1f} Mb"),ha="center",va="center",fontsize=6.8,
                   color="white" if v>sh.values.max()*.45 else "0.2")
    a.set_xticks(range(len(GN))); a.set_xticklabels(GN,fontsize=7.4,rotation=20,ha="right")
    a.set_yticks(range(len(TEA))); a.set_yticklabels(TEA if ylab else [""]*len(TEA),fontsize=7.6)
    for s_ in a.spines.values(): s_.set_visible(False)
    a.set_xlabel(xl,fontsize=8.2)
    if ylab: a.set_ylabel("TE content (RepeatMasker)",fontsize=8.2)
    a.annotate(lab,xy=(0,1.04),xycoords="axes fraction",fontsize=8.6,color="0.3")
fig=plt.figure(figsize=(14,8.0)); gs=fig.add_gridspec(2,2,wspace=0.12,hspace=0.6,height_ratios=[1,0.9])
heat(fig.add_subplot(gs[0,0]),EVT,GNP,None,"a","gene content")
heat(fig.add_subplot(gs[0,1]),EVT,GNP,"seq_len","b","gene content",False)
CX=["CDS","UTR","intron","TE","promoter","intergenic"]
a=fig.add_subplot(gs[1,:]); style(a,axis="x")
ct=pd.crosstab(EVT.context,EVT.cls).reindex(index=CX,columns=IC).fillna(0); sh=ct.div(ct.sum(1),axis=0)*100
y=np.arange(len(CX))[::-1]; left=np.zeros(len(CX))
for c in IC:
    a.barh(y,sh[c],left=left,color=ICC[c],height=0.66,edgecolor="white",lw=0.4,label=c)
    for yi,l,v in zip(y,left,sh[c]):
        if v>=5: a.text(l+v/2,yi,f"{v:.0f}",ha="center",va="center",fontsize=6.6,color="white" if c in DARK else "0.15")
    left+=sh[c].to_numpy()
a.set_yticks(y); a.set_yticklabels([f"{c}  ({int(ct.loc[c].sum()):,})" for c in CX],fontsize=7.6); a.set_xlim(0,100)
a.set_xlabel("% of SV events landing there",fontsize=8.2)
a.annotate("c",xy=(0,1.04),xycoords="axes fraction",fontsize=8.6,color="0.3")
fig.legend(handles=[Patch(color=ICC[k],label=k) for k in IC],loc="lower center",bbox_to_anchor=(0.5,-0.04),ncol=8,fontsize=7)
save(fig,"cargorm_te_x_gene",nb=True); plt.show()
print(f"SV EVENTS (n={len(EVT):,}): % by TE axis x gene axis\n")
t=pd.crosstab(EVT.te_ax,EVT.gene_p,normalize="all").reindex(index=TEA,columns=GNP).fillna(0)*100
t["all"]=t.sum(1); t.loc["all"]=t.sum(0); print(t.round(2).to_string()); print()
m=EVT.te_ax=="no repeat identified"
print(f"SVs with no repeat identified: {int(m.sum()):,} ({100*m.mean():.1f}%), median {EVT[m].size_bp.median():.0f} bp; "
      f"carrying a gene {100*EVT[m].cls.isin(GENEC).mean():.1f}%\n")
print("% of each class by landing site (SV events)\n")
t=pd.crosstab(EVT.context,EVT.cls,normalize="index").reindex(index=CX,columns=IC).fillna(0)*100
t["n"]=EVT.context.value_counts().reindex(CX); print(t.round(1).to_string()); print()
print("the same, insertions vs deletions, for the gene classes only (gene calls are measured differently by kind)\n")
gk_=(pd.crosstab([EVT.context,EVT.kind],EVT.cls.isin(GENEC),normalize="index")[True]*100).unstack().reindex(CX)
print(gk_.round(1).to_string())
RD.update(land=t[IC],land_gene=t[GENEC].sum(1),land_gene_kind=gk_)
"""


_ci = ", ".join(f"`{f}`" for f in CLIMATE_INPUTS)
md_noclim = f"""# 6 · TE content and the carriers' climate; 7.2, 7.3 · how common each family is, ONSEN

Not built for panel {lib.PANEL}: these sections read {_ci}, which do not exist in
its SV layer yet (their producers are not panel-aware). The builder adds them back as soon as they do."""

if __name__ == "__main__":
    md = lambda t: new_markdown_cell(t)
    cc = lambda t: new_code_cell(t)
    climate = [md(md_cold), cc(code_cold), md(md_clim), cc(code_clim), md(md_fcomp), cc(code_fcomp)]
    family = [md(md_sfs), cc(code_sfs), md(md_onsen), cc(code_onsen)]
    build(f"sv_insertion_cargo_repeatmasker{lib.VSUF}.ipynb", [
        md(md_intro), md(definitions("frame", "unit", "pa", "region", "content", "freq", "filter")), cc(code_setup),
        md(md_build), md(md_p2), cc(code_load), md(md_p1), cc(code_p1), md(md_cls), cc(code_cls),
        md(md_paper), cc(code_paper_sankey), cc(code_paper_classes), cc(code_paper_tegenes),
        md(md_tot), cc(code_tot), md(md_heat), cc(code_heat),
        md(md_prot), cc(code_prot), md(md_gene2), cc(code_gene), md(md_hepos), cc(code_hepos), md(md_conc), cc(code_conc),
        md(md_size), cc(code_size),
        *(climate if HAS_CLIMATE else [md(md_noclim)]),
        md(md_fam), cc(code_fam),
        *(family if HAS_CLIMATE else []),
        cc(code_read), md(md_methods),
    ])
