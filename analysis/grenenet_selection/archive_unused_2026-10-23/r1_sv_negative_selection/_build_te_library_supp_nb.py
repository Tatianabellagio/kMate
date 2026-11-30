#!/usr/bin/env python
"""Build+execute `te_library_choice.ipynb`: which TE library to classify the SVs with -- the supplementary record.

Everything is recomputed from files in the project:
  libraries        telib/bench/*.lib (`_bench_te_libs_prep.py`), RepBase 31.09 FASTA, SPLITREADER files, TAIR10 TE bed
  benchmark        results/sv_adaptive/te_lib_bench/<library>/<chunk>/*.out (`_submit_bench_te_libs.sh`; RepeatMasker -s,
                   GraffiTE protocol) scored with `_bench_te_libs_eval.py`
  provenance       results/sv_adaptive/te_lib_bench/provenance/ (`_te_lib_provenance.sh`): dc-megablast of every RepBase
                   A. thaliana entry and of the SPLITREADER family sequences against the TAIR10 genome
`basic` env.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _main_fig_common import build, new_markdown_cell, new_code_cell, code_setup_burden as code_setup

md_title = """# Which TE library? The choice behind the SV TE classification

## Details of this notebook

**Purpose.** A supplementary record of how the transposable element (TE) library used to classify SV sequences
(`sv_insertion_cargo_repeatmasker.ipynb`, section 1a; `TE_CLASSIFICATION_PIPELINE.md`) was chosen, and of every
alternative that was checked. It answers "why this library?" with numbers.

**The library used:** RepBase *A. thaliana* (release 31.09), alone. RepeatMasker 4.2 `-s`, low-complexity masking
on, inside the GraffiTE container: GraffiTE's own masking settings. Until 2026-10-07 the classification used the TAIR10
families + RepBase. RepBase alone replaced it because the TAIR10 families add only 1.1 points of masked SV sequence
but double the masking of TE-free coding sequence (§4), and a burden refit with RepBase alone gave the same
conclusions.

**The candidates**

| library | entries | what it is | source |
|---|---|---|---|
| TAIR10 families (our version) | 320 | the **longest annotated Col-0 copy** of each TAIR10 TE family, not a consensus | TAIR10 TE annotation (Quesneville / Colot, REPET) |
| TAIR10 all copies | 31,189 | every annotated TE copy in Col-0 (the per-copy FASTA) | same annotation |
| RepBase *A. thaliana* (used) | 1,136 | curated consensus sequences | RepBase 31.09 (GIRI), `athrep.ref` |
| RepBase appendix | +75 | the *A. thaliana* appendix (`athapp.ref`), not identical to a main entry: alternative versions and 32 families found only there (ATHILA, SADHU, ATSINE…) | RepBase 31.09 |
| combined (used until 2026-10-07) | 1,456 | TAIR10 families + RepBase | — |
| combined + appendix | 1,531 | the above + the RepBase appendix | — |
| Kang 2023 panEDTA | 780 | pangenome library from 32 assemblies, seeded with RepBase | Kang et al. 2023, Nat Commun (Figshare 21673895) |
| Kang 2023 de novo | 276 | its EDTA de novo families only | same |
| SPLITREADER families | 269 | family sequences used for TE-insertion discovery in the 1001 Genomes | Baduel et al. 2021 / Quadrana et al. 2016 (github baduelp/public) |

Not candidates: **Dfam** holds 0 *A. thaliana* families. **Lian et al. 2024** released per-genome TE annotations but no
library. **Borredá, Leduque, Colot & Quadrana** (Zenodo 10831665) is an atlas of TE transcripts and TE-encoded
proteins, not a DNA consensus library; it is used elsewhere, to tell TE genes from host genes
(`_helixer_only_protein_check.py`).

**Who maintains RepBase.** The Genetic Information Research Institute (GIRI), founded by Jerzy Jurka; curated since
2014 by Weidong Bao and Kenji Kojima (Bao, Kojima & Kohany 2015, *Mobile DNA* 6:11). Releases are monthly; 31.09 is
September 2026. In June 2026 RepBase was released into the public domain (CC0) and its curation team joined Dfam, to
be merged over several releases (Kojima, Smit et al. 2026, *Mobile DNA*). Its *A. thaliana* entries are therefore
expected to become Dfam's Arabidopsis library.

**How the libraries were compared** (§4): every library run with the same protocol on the same sequences, the
18,418 SV events entering the burden model (insertions: inserted sequence; deletions: deleted sequence), plus a
negative control of 3,000 Col-0 protein-coding coding sequences away from any annotated TE."""

code_load = r"""
import sys, re
sys.path.insert(0,os.path.abspath(os.path.join(GSROOT, "r1_sv_negative_selection")))
import _bench_te_libs_eval as BE
TL="/global/scratch/projects/fc_moilab/tbellg/kmate/telib"; BD=f"{G}/te_lib_bench"; PRV=f"{BD}/provenance"
def fasta(p,key=lambda h:h):
    D={};cur=None
    for l in open(p):
        if l[0]==">": cur=key(l[1:].rstrip("\n")); D[cur]=[]
        else: D[cur].append(l.strip().upper())
    return {k:"".join(v) for k,v in D.items()}
RB=fasta(f"{TL}/repbase/RepBase31.09.fasta/athrep.ref",lambda h:h.split("\t")[0])
RBA=fasta(f"{TL}/repbase/RepBase31.09.fasta/appendix/athapp.ref",lambda h:h.split("\t")[0])
T10=fasta(f"{TL}/bench/tair10_longest.lib",lambda h:h.split("#")[0])
SR=fasta(f"{PRV}/splitreader_fam.fa")
LIBN={"tair10_longest":"TAIR10 families (longest copy)","tair10_copies":"TAIR10 all copies","repbase":"RepBase (used)","repbase_app":"RepBase + appendix",
      "combined":"TAIR10 + RepBase","combined_app":"TAIR10 + RepBase + appendix","kang_full":"Kang 2023 panEDTA",
      "kang_denovo":"Kang 2023 de novo","splitreader":"SPLITREADER families"}
for k in BE.LIBS: print(f"  {LIBN[k]:32s} {sum(1 for l in open(f'{TL}/bench/{k}.lib') if l[0]=='>'):6,d} sequences")
"""

md_total = """## 0 · What every SV was classified as

Every SV of the arch3 panel (|ALT − REF| ≥ 50 bp, all classified; none dropped), as Truvari events (the project's SV
unit, each classified by its representative record), in number and in bp of classified sequence (the inserted ALT or
the deleted REF).
First all SVs together, then insertions and deletions separately (percentages within each), since what is classified
differs: the inserted sequence for an insertion, the removed Col-0 sequence for a deletion.
- **TE content:** RepeatMasker with the GraffiTE protocol (`TE_CLASSIFICATION_PIPELINE.md`): the share of the
  sequence masked as TE (`span_te`). Events with no TE are split by whether simple repeats cover most of them or
  nothing in the library matched.
- **+ gene content:** the same events, with those that carry a gene taken out of their TE class
  (`_sv_gcargo_classes.py`, as in `sv_insertion_cargo_repeatmasker.ipynb` (1b–1c) and the gene-aware burden check):
  - *insertions:* a gene carried in the inserted sequence, read from the annotation of a carrier's 1001G+ assembly:
    a TAIR10 gene copy (Liftoff, ≥ 50% of its CDS inside the insertion), or a Helixer-only gene model whose protein
    best matches a non-TE Col-0 protein-coding gene;
  - *deletions:* a Col-0 protein-coding gene with ≥ 50% of its CDS deleted.

  A TE's own genes do not count: Helixer models that are TE proteins and TE-derived
  TAIR10 "protein-coding" genes (`_te_derived_genes.py`) are excluded on every path, so an intact TE with its own
  transposase stays a TE, and "gene + TE" means a TE region carrying a host gene.
  "gene + TE" carries a gene and some TE sequence, "gene" carries a gene and no TE sequence. Insertions that no carrier
  assembly placed have no gene call and keep their TE class (counted below the figure)."""

code_total = r"""
RC=pd.read_csv(f"{G}/graffite/sv_repeat_class_records.csv",usecols=["key","seq_len"])
EV=pd.read_csv(f"{G}/graffite/sv_repeat_class_events.csv",usecols=["rep_key","kind","cargo","dominant"])
EV=EV.merge(RC.rename(columns={"key":"rep_key"}),on="rep_key")
GC=pd.read_csv(f"{G}/sv_event_gcargo.csv",usecols=["key","gene","gene_called","span_te"]).rename(columns={"key":"rep_key"})
EV=EV.merge(GC,on="rep_key"); assert len(EV)==len(GC)
PNL="/global/scratch/projects/fc_moilab/tbellg/kmate/panel/arch3"; n_rec=n_sv=0
for i in range(1,6):
    m=np.load(f"{PNL}/chr{i}/var_pa_231_arch3_chr{i}.meta.npz",allow_pickle=True)
    d=m["alt_len"].astype(int)-m["ref_len"].astype(int); n_rec+=len(d); n_sv+=int((abs(d)>=50).sum())
CLS={"te_full":"whole TE (≥ 80%)","te_most":"mostly TE (50–80%)","te_partial":"partly TE (20–50%)","te_trace":"trace of TE (< 20%)"}
EV["te_cls"]=np.where(EV.cargo=="non_te",np.where(EV.dominant=="simple","no TE: simple repeat","no TE: nothing found"),EV.cargo.map(CLS))
import sys; sys.path.insert(0,os.path.abspath(os.path.join(GSROOT, "r1_sv_negative_selection"))); from _sv_gcargo_classes import TE_FLOOR, SIMPLE_MIN   # the class thresholds: one source
EV["final"]=np.where(EV.gene,np.where(EV.span_te>=TE_FLOOR,"gene + TE","gene (no TE)"),EV.te_cls)
CO_=["gene + TE","gene (no TE)"]+list(CLS.values())+["no TE: simple repeat","no TE: nothing found"]
COLC=dict(zip(CO_,["#5E7F46","#1F3315","#7A2E00","#B04A00","#E39A5C","#F2C79E","#8C8C8C","#D9D9D9"]))
DARK=("#5E7F46","#1F3315","#7A2E00","#B04A00","#8C8C8C")
from matplotlib.patches import Patch
def bars(spec,fname,h):
    # spec: list of (y, ylabel, subset of EV, column)
    fig,axs=plt.subplots(1,2,figsize=(14,h),gridspec_kw=dict(wspace=0.12))
    for a,(w,xl,fmt) in zip(axs,((None,"SV events",lambda v:f"{v:,.0f}"),("seq_len","Mb of SV sequence",lambda v:f"{v/1e6:,.1f} Mb"))):
        style(a); xmax=max(len(D) if w is None else D[w].sum() for _,_,D,_ in spec)
        for y,_,D,col in spec:
            tot=len(D) if w is None else D[w].sum()
            v=(D.groupby(col).size() if w is None else D.groupby(col)[w].sum()).reindex(CO_).fillna(0); left=0
            for k,x in v.items():
                a.barh(y,x,left=left,color=COLC[k],height=0.62,edgecolor="white",lw=0.6)
                if x/xmax>=0.07: a.text(left+x/2,y,f"{fmt(x)}\n{100*x/tot:.0f}%",ha="center",va="center",fontsize=6.6,
                                        color="white" if COLC[k] in DARK else "0.15")
                left+=x
            a.annotate(fmt(tot),xy=(tot,y),xytext=(4,0),textcoords="offset points",va="center",fontsize=7,color="0.35")
        a.set_yticks([s[0] for s in spec]); a.set_yticklabels([s[1] for s in spec] if w is None else [""]*len(spec),fontsize=8)
        a.set_xlim(0,xmax*1.1); a.set_xlabel(f"{xl}  (all SVs: {fmt(len(EV) if w is None else EV[w].sum())})",fontsize=8.3)
        a.xaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda x,_,f=fmt: f(x).replace(" Mb","")))
        a.annotate("a   number of SV events" if w is None else "b   bp of classified sequence",xy=(0,1.03),xycoords="axes fraction",fontsize=8.6,fontweight="bold",color="0.3")
    fig.legend(handles=[Patch(color=COLC[k],label=k) for k in CO_],loc="lower center",bbox_to_anchor=(0.5,-0.24 if len(spec)<3 else -0.12),ncol=4,fontsize=7.4)
    save(fig,fname,nb=True); plt.show()
# all SVs together
bars([(1,"all SVs\nTE content\n(RepeatMasker)",EV,"te_cls"),(0,"all SVs\n+ gene content\n(assembly annotation)",EV,"final")],"telib_pipeline_totals",2.9)
# insertions and deletions separately
I_,D_=EV[EV.kind=="ins"],EV[EV.kind=="del"]
bars([(3.4,"insertions\nTE content",I_,"te_cls"),(2.6,"insertions\n+ gene content",I_,"final"),
      (1.6,"deletions\nTE content",D_,"te_cls"),(0.8,"deletions\n+ gene content",D_,"final")],"telib_pipeline_totals_by_kind",4.0)
nc=EV[~EV.gene_called]
print(f"panel: {n_rec:,} records, of which {n_sv:,} SV records (|ALT-REF| >= 50 bp): all classified, none dropped -> {len(EV):,} SV events")
print(f"gene content not read: {len(nc):,} events ({100*len(nc)/len(EV):.1f}%; {nc.seq_len.sum()/1e6:.1f} Mb), all insertions "
      f"that no carrier assembly placed; they keep their TE class\n")
for col,lab in (("te_cls","TE CONTENT"),("final","+ GENE CONTENT")):
    t=pd.DataFrame({"ins":EV[EV.kind=="ins"].groupby(col).size(),"del":EV[EV.kind=="del"].groupby(col).size()}).reindex(CO_).fillna(0).astype(int)
    t["all"]=t.sum(1); t["%"]=(100*t["all"]/len(EV)).round(1)
    t["Mb"]=(EV.groupby(col).seq_len.sum().reindex(CO_).fillna(0)/1e6).round(1); t["% bp"]=(100*t.Mb/t.Mb.sum()).round(1)
    print(f"EVENTS by {lab}"); print(t[t["all"]>0].to_string()); print()
print("where the gene-carrying events came from (TE class before gene content):")
print(pd.crosstab(EV.te_cls,EV.final).reindex(index=CO_[2:],columns=CO_[:2]).fillna(0).astype(int).to_string())
"""

md_what = """## 1 · What the libraries actually are

Three checks on what the entries are, because the names hide it:
- **our TAIR10 library**: is each entry a consensus, or a Col-0 copy?
- **SPLITREADER**: are its family sequences new, or taken from RepBase / Col-0?
- **the RepBase appendix**: how much of it is not already in the main library?"""

code_what = r"""
B=pd.read_csv("/global/scratch/projects/fc_moilab/tbellg/kmate/tmp_annot/tair10_te.bed",sep="\t",header=None,usecols=[0,1,2,3],names=["c","s","e","n"])
B["len"]=B.e-B.s; B["fam"]=B.n.str.split("_AT").str[0]; B["cp"]=B.n.str.split("#").str[0]
lib=pd.DataFrame({"cp":list(T10)}); lib["fam"]=lib.cp.str.split("_AT").str[0]
lib=lib.merge(B[["cp","len"]],on="cp",how="left"); lib["longest"]=lib.len==lib.fam.map(B.groupby("fam").len.max())
print(f"TAIR10 library: {len(lib)} entries for {B.fam.nunique()} families ({len(B):,} annotated Col-0 copies); "
      f"entry = the family's longest annotated copy: {int(lib.longest.sum())} of {len(lib)}")
rc=lambda s:s[::-1].translate(str.maketrans("ACGTN","TGCAN"))
rbs=set(RB.values())|{rc(v) for v in RB.values()}; rbas=set(RBA.values())|{rc(v) for v in RBA.values()}
H=pd.read_csv(f"{PRV}/sr_vs_col0.tsv",sep="\t",header=None,names=["q","qlen","s","qs","qe","ss","se","pid","alen","bits"])
b=H.sort_values("bits",ascending=False).drop_duplicates("q").set_index("q"); b["cov"]=(b.qe-b.qs+1)/b.qlen
col0=((b["cov"]>=.98)&(b.pid>=99.5)).reindex(list(SR)).fillna(False)
src=pd.Series({k:("RepBase main" if v in rbs else "RepBase appendix" if v in rbas else "identical Col-0 copy" if col0[k] else "other")
               for k,v in SR.items()})
print(f"\nSPLITREADER family sequences: {len(SR)}; identical to ..."); print(src.value_counts().to_string())
same=[k for k in RBA if k in RB]; ident=[k for k in same if RBA[k]==RB[k]]
print(f"\nRepBase appendix: {len(RBA)} entries; same name as a main entry {len(same)} (identical sequence {len(ident)}); "
      f"names found only in the appendix {len([k for k in RBA if k not in RB])}: "
      f"{', '.join(sorted(k for k in RBA if k not in RB)[:16])} ...")
"""

md_rbsr = """## 1b · RepBase and SPLITREADER compared as libraries

The two libraries side by side as sequence collections, independent of our SVs. Each SPLITREADER family sequence is
aligned to every RepBase *A. thaliana* entry (main + appendix), and each RepBase entry to the SPLITREADER set
(dc-megablast, no low-complexity filter; `_te_lib_provenance.sh`). Coverage = union of aligned query bases over the
query length.

- **a** where each SPLITREADER family sequence comes from: identical to a RepBase entry (exact sequence), nearly
  identical to one (≥ 80% covered at ≥ 90% identity), identical to a Col-0 copy instead, or neither.
- **b** the reverse: how much of RepBase SPLITREADER contains, per RepBase superfamily (a RepBase entry counts as
  represented when ≥ 80% of it aligns to a SPLITREADER sequence at ≥ 80% identity)."""

code_rbsr = r"""
cols=["q","qlen","s","slen","qs","qe","ss","se","pid","alen","bits"]
A_=pd.read_csv(f"{PRV}/sr_vs_repbase.tsv",sep="\t",header=None,names=cols); B_=pd.read_csv(f"{PRV}/repbase_vs_sr.tsv",sep="\t",header=None,names=cols)
def qcov(H):
    out=[]
    for (q,s_),d in H.groupby(["q","s"]):
        out.append((q,s_,BE.ulen(list(zip(d.qs,d.qe)))/d.qlen.iloc[0],(d.pid*d.alen).sum()/d.alen.sum()))
    return pd.DataFrame(out,columns=["q","s","cov","pid"]).sort_values(["cov","pid"],ascending=False).drop_duplicates("q").set_index("q")
CA_=qcov(A_); CB_=qcov(B_)
rbm=set(RB.values())|{rc(v) for v in RB.values()}; rba=set(RBA.values())|{rc(v) for v in RBA.values()}
def origin(k):
    v=SR[k]
    if v in rbm: return "identical to a RepBase entry"
    if v in rba: return "identical to a RepBase appendix entry"
    if k in CA_.index and CA_.loc[k,"cov"]>=.8 and CA_.loc[k,"pid"]>=90: return "nearly identical to a RepBase entry"
    if col0.get(k,False): return "identical to a Col-0 copy (not in RepBase)"
    return "other (partial or no RepBase match)"
O=pd.DataFrame({"origin":[origin(k) for k in SR]},index=list(SR))
O["best_repbase"]=CA_.s.reindex(O.index); O["cov"]=CA_["cov"].reindex(O.index); O["pid"]=CA_.pid.reindex(O.index)
O["same_name"]=[str(b).replace("APP_","").upper().startswith(k.upper()[:6]) if isinstance(b,str) else False for k,b in zip(O.index,O.best_repbase)]
RBC={l[1:].split("\t")[0]:l.rstrip("\n").split("\t")[1] for l in open(f"{TL}/repbase/RepBase31.09.fasta/athrep.ref") if l[0]==">"}
RR=pd.DataFrame(index=list(RB)); RR["cov"]=CB_["cov"].reindex(RR.index); RR["pid"]=CB_.pid.reindex(RR.index)
RR["class"]=pd.Series(RBC); RR["in_SR"]=(RR["cov"]>=.8)&(RR.pid>=80)
OR_=["identical to a RepBase entry","identical to a RepBase appendix entry","nearly identical to a RepBase entry",
     "identical to a Col-0 copy (not in RepBase)","other (partial or no RepBase match)"]
fig,axs=plt.subplots(1,2,figsize=(15,3.9),gridspec_kw=dict(wspace=0.9,width_ratios=[1,1.15]))
a=axs[0]; style(a,axis="x"); v=O.origin.value_counts().reindex(OR_).fillna(0); y=np.arange(len(OR_))[::-1]
a.barh(y,v.values,color=["#2F4A1F","#5E7F46","#9DB58C","#5B7A99","0.7"],height=0.62)
for yi,n in zip(y,v.values): a.annotate(f"{int(n)} ({100*n/len(O):.0f}%)",xy=(n,yi),xytext=(3,0),textcoords="offset points",va="center",fontsize=7.5,color="0.3")
a.set_yticks(y); a.set_yticklabels(OR_,fontsize=7.6); a.set_xlabel("SPLITREADER family sequences",fontsize=8.3); a.set_xlim(0,v.max()*1.3)
a.annotate(f"a   SPLITREADER ({len(SR)} sequences): where they come from",xy=(0,1.05),xycoords="axes fraction",fontsize=8.6,fontweight="bold",color="0.3")
a=axs[1]; style(a,axis="x")
t=RR.groupby("class").agg(n=("in_SR","size"),inSR=("in_SR","sum")).sort_values("n",ascending=False); t=t[t.n>=7]
y=np.arange(len(t))[::-1]
a.barh(y,t.n,color="0.82",height=0.62,label="RepBase entries"); a.barh(y,t.inSR,color="#5E7F46",height=0.62,label="represented in SPLITREADER")
for yi,(n,k) in zip(y,zip(t.n,t.inSR)): a.annotate(f"{int(k)}/{int(n)}",xy=(n,yi),xytext=(3,0),textcoords="offset points",va="center",fontsize=7,color="0.3")
a.set_yticks(y); a.set_yticklabels(t.index,fontsize=7.6); a.set_xlabel("RepBase A. thaliana entries",fontsize=8.3); a.legend(fontsize=7,loc="lower right")
a.annotate("b   how much of RepBase SPLITREADER contains",xy=(0,1.05),xycoords="axes fraction",fontsize=8.6,fontweight="bold",color="0.3")
save(fig,"telib_repbase_vs_splitreader",nb=True); plt.show()
L_=lambda D: (len(D),sum(map(len,D.values()))/1e6,int(np.median([len(x) for x in D.values()])))
print("SIZE                      entries      Mb   median bp")
for nm,D in (("RepBase main",RB),("RepBase appendix",RBA),("SPLITREADER families",SR)):
    n,mb,md=L_(D); print(f"  {nm:22s} {n:7,d} {mb:7.2f} {md:9,d}")
print("\nSPLITREADER family sequences by origin:"); print(O.origin.value_counts().reindex(OR_).fillna(0).astype(int).to_string())
print(f"\nRepBase main entries represented in SPLITREADER: {int(RR.in_SR.sum())} of {len(RR)} ({100*RR.in_SR.mean():.0f}%); "
      f"RepBase sequence NOT represented: {sum(len(RB[k]) for k in RR.index[~RR.in_SR])/1e6:.2f} of {sum(map(len,RB.values()))/1e6:.2f} Mb")
print("RepBase superfamilies absent from SPLITREADER altogether:",", ".join(t.index[t.inSR==0]))
oth=O[O.origin.str.startswith("other")]
print(f"\nthe {len(oth)} SPLITREADER sequences without a close RepBase or Col-0-copy match (best RepBase hit, coverage, identity):")
print(oth[["best_repbase","cov","pid"]].round(2).to_string())
"""

md_col0 = """## 2 · RepBase's *A. thaliana* consensus sequences come from Col-0

Every RepBase *A. thaliana* entry aligned to the TAIR10 (Col-0) genome (dc-megablast, e ≤ 1e-10). If RepBase drew
on other accessions, many entries would have no good copy in Col-0."""

code_col0 = r"""
H=pd.read_csv(f"{PRV}/repbase_vs_col0.tsv",sep="\t",header=None,names=["q","qlen","s","qs","qe","ss","se","pid","alen","bits"])
H["cov"]=(H.qe-H.qs+1)/H.qlen
best=H.sort_values("bits",ascending=False).drop_duplicates("q").set_index("q")
E=pd.DataFrame(index=list(RB)); E["cov"]=best["cov"]; E["pid"]=best.pid
E["near_full"]=E.index.isin(H[(H["cov"]>=.8)&(H.pid>=80)].q)
E["state"]=np.select([(E["cov"]>=.98)&(E.pid>=99.5),E.near_full,E["cov"].notna()],
                     ["identical full-length copy in Col-0","near-full copy (>= 80% cov, >= 80% id)","only partial / diverged hits"],"no hit in Col-0")
ORD=["identical full-length copy in Col-0","near-full copy (>= 80% cov, >= 80% id)","only partial / diverged hits","no hit in Col-0"]
v=E.state.value_counts().reindex(ORD).fillna(0)
fig,a=plt.subplots(figsize=(8.5,2.6)); style(a,axis="x"); y=np.arange(len(ORD))[::-1]
a.barh(y,v.values,color=["#1F3315","#5E7F46","#B5C9A3","0.75"],height=0.62)
for yi,n in zip(y,v.values): a.annotate(f"{int(n):,} ({100*n/len(E):.0f}%)",xy=(n,yi),xytext=(3,0),textcoords="offset points",va="center",fontsize=7.5,color="0.3")
a.set_yticks(y); a.set_yticklabels(ORD,fontsize=7.8); a.set_xlabel("RepBase A. thaliana entries",fontsize=8.5); a.set_xlim(0,v.max()*1.25)
save(fig,"telib_repbase_in_col0",nb=True); plt.show()
print(f"RepBase A. thaliana entries: {len(E):,}"); print(v.astype(int).to_string())
print(f"\nwith at least a near-full copy in Col-0: {int((E.near_full|E.state.str.startswith('identical')).sum()):,} ({100*(E.near_full|E.state.str.startswith('identical')).mean():.1f}%)")
"""

md_gain = """## 3 · Why RepBase masks more than the TAIR10 families

On the 18,418 SV sequences, the bases RepBase masks as TE and the TAIR10 library does not, attributed to the RepBase
entry that covers them (the least diverged hit, where hits overlap). Each contributing entry is then asked: does its family name exist in
TAIR10, does it have a near-full copy in Col-0, and does TAIR10 annotate a TE where its best Col-0 copy sits?"""

code_gain = r"""
OT=pd.concat([BE.read_out(f"{BD}/tair10_longest/{c}/{c}.fa.out") for c in BE.CHR]); OR=pd.concat([BE.read_out(f"{BD}/repbase/{c}/{c}.fa.out") for c in BE.CHR])
tcov={i:[tuple(x) for x in BE.union(list(zip(d.qs,d.qe)))] for i,d in OT.groupby("id")}
def subtract(a,b,iv):                                                   # bases of [a,b] not in the sorted interval list iv
    out=b-a+1
    for s_,e_ in iv:
        out-=max(0,min(b,e_)-max(a,s_)+1)
    return out
extra={}
for i,d in OR.groupby("id"):                                            # each extra base -> the least diverged RepBase hit over it
    taken=list(tcov.get(i,[]))
    for r in d.sort_values("div").itertuples():
        n_=subtract(r.qs,r.qe,BE.union(taken))
        if n_>0: extra[r.fam]=extra.get(r.fam,0)+n_
        taken.append((r.qs,r.qe))
X=pd.Series(extra).sort_values(ascending=False); tot=X.sum()
def norm(f):
    f=re.sub(r"_AT\dTE\d+$","",f); return re.sub(r"(_I|-I|_LTR|-LTR|LTR|_INT|I)$","",f).upper()
tfam={norm(k) for k in T10}
F=pd.DataFrame({"bp":X}); F["name_in_tair10"]=F.index.map(lambda f:norm(f) in tfam); F=F.join(E[["state"]])
Hb=H.sort_values("bits",ascending=False).drop_duplicates("q").set_index("q"); Hb["lo"]=Hb[["ss","se"]].min(1); Hb["hi"]=Hb[["ss","se"]].max(1)
BB=B.assign(fam=B.n.str.split("_AT").str[0])
def tair_at(q):
    if q not in Hb.index: return False
    r=Hb.loc[q]; d=BB[(BB.c==r.s)&(BB.s<r.hi)&(BB.e>r.lo)]
    return bool(len(d)) and float((np.minimum(d.e,r.hi)-np.maximum(d.s,r.lo)).max())>=0.5*(r.hi-r.lo)
F["tair10_te_at_col0_copy"]=[tair_at(q) for q in F.index]
F["why"]=np.select([F.name_in_tair10, F.tair10_te_at_col0_copy],
                   ["same family name in TAIR10 (consensus vs single copy, sub-variants)",
                    "Col-0 copy annotated by TAIR10 under another name (lumped family)"],
                   "Col-0 copy not annotated as a TE by TAIR10 (family missing)")
F.loc[F.state=="no hit in Col-0","why"]="no copy in Col-0"
W_=F.groupby("why").bp.sum().sort_values(ascending=False)/tot*100
S_=F.groupby("state").bp.sum().reindex(ORD).fillna(0)/tot*100
fig,axs=plt.subplots(1,2,figsize=(13.5,2.8),gridspec_kw=dict(wspace=1.0))
for a,(v,lab) in zip(axs,((W_,"a   why TAIR10 misses it"),(S_,"b   is the RepBase family in Col-0?"))):
    style(a,axis="x"); y=np.arange(len(v))[::-1]; a.barh(y,v.values,color="#5E7F46",height=0.6)
    for yi,n in zip(y,v.values): a.annotate(f"{n:.1f}%",xy=(n,yi),xytext=(3,0),textcoords="offset points",va="center",fontsize=7.5,color="0.3")
    a.set_yticks(y); a.set_yticklabels(v.index,fontsize=7.4); a.set_xlabel("% of the bases RepBase adds over TAIR10",fontsize=8.2); a.set_xlim(0,v.max()*1.25)
    a.annotate(lab,xy=(0,1.06),xycoords="axes fraction",fontsize=8.6,fontweight="bold",color="0.3")
save(fig,"telib_repbase_gain",nb=True); plt.show()
print(f"bases masked by RepBase but not by the TAIR10 library: {tot/1e6:.2f} Mb\n"); print(W_.round(1).to_string()); print(); print(S_.round(1).to_string())
print("\nthe 15 RepBase entries adding most:"); print(F.head(15).assign(pct=lambda d:(100*d.bp/tot).round(1)).to_string())
"""

md_bench = """## 4 · Head-to-head benchmark

Each library alone, same protocol, same sequences (`_bench_te_libs_eval.py`):

| column | meaning | better |
|---|---|---|
| pct_bp | % of SV sequence masked as TE | higher |
| pct_ge50 | % of SV events at least half TE | higher |
| added_vs_comb | TE bases it masks that TAIR10 + RepBase does not, as % of what TAIR10 + RepBase leaves unmasked | higher = adds more |
| recall_rep | % called ≥ half TE among insertions with ≥ 5 near-full copies in Col-0 (repeats by copy number, no library involved) | higher |
| cds_pct_bp | % of TE-free Col-0 coding sequence masked as TE (negative control) | lower |
| pct_whole | of events ≥ 80% TE, % where one entry covers ≥ 80% of the event (an element called whole) | higher |
| div_median | median divergence of hits from the library sequence | lower |
| pct_unknown | % of TE-masked bases with no superfamily | lower |"""

code_bench = r"""
R=pd.read_csv(f"{BD}/benchmark.csv",index_col=0); R.index=[LIBN[i] for i in R.index]
print(R.round(2).to_string())
o=R.sort_values("pct_bp").index
fig,axs=plt.subplots(1,4,figsize=(19,3.6),gridspec_kw=dict(wspace=0.9))
for a,(col,lab) in zip(axs,(("pct_bp","a   % of SV sequence masked as TE"),("recall_rep","b   recall on Col-0 multi-copy repeats (%)"),
                            ("added_vs_comb","c   adds over TAIR10 + RepBase (% of its unmasked)"),("cds_pct_bp","d   coding sequence masked (false positives, %)"))):
    style(a,axis="x"); y=np.arange(len(o)); v=R.loc[o,col]
    a.barh(y,v.values,color=["#B04A00" if "used" in i else "0.6" for i in o],height=0.65)
    for yi,n in zip(y,v.values): a.annotate(f"{n:.2f}" if n<10 else f"{n:.1f}",xy=(n,yi),xytext=(3,0),textcoords="offset points",va="center",fontsize=7,color="0.3")
    a.set_yticks(y); a.set_yticklabels(o,fontsize=7.4); a.set_xlim(0,max(v.max()*1.3,0.1))
    a.annotate(lab,xy=(0,1.05),xycoords="axes fraction",fontsize=8.4,fontweight="bold",color="0.3")
save(fig,"telib_benchmark",nb=True); plt.show()
"""

md_copies = """## 4b · The copy-level TAIR10 file masks the most: what it adds

The library built from all 31,189 annotated Col-0 TE copies masks more SV sequence than any consensus library and has
the best recall on Col-0 multi-copy repeats, but also masks the most gene coding sequence (§4). What does it add on
top of TAIR10 + RepBase, and what does it over-call?"""

code_copies = r"""
OCP=pd.concat([BE.read_out(f"{BD}/tair10_copies/{c}/{c}.fa.out") for c in BE.CHR])
OCB=pd.concat([BE.read_out(f"{BD}/combined/{c}/{c}.fa.out") for c in BE.CHR])
CB_={i:[tuple(x) for x in BE.union(list(zip(d.qs,d.qe)))] for i,d in OCB.groupby("id")}
fam_add,ev_add={},{}
for i,d in OCP.groupby("id"):
    taken=list(CB_.get(i,[]))
    for r in d.sort_values("div").itertuples():
        n_=r.qe-r.qs+1-sum(max(0,min(r.qe,e_)-max(r.qs,s_)+1) for s_,e_ in BE.union(taken))
        if n_>0:
            f=r.fam.split("_AT")[0]; fam_add[(f,r.cls.split("/")[0])]=fam_add.get((f,r.cls.split("/")[0]),0)+n_; ev_add[i]=ev_add.get(i,0)+n_
        taken.append((r.qs,r.qe))
A_=pd.Series(fam_add).sort_values(ascending=False); E_=pd.Series(ev_add)
print(f"bases the copy library masks beyond TAIR10 + RepBase: {A_.sum()/1e6:.2f} Mb in {len(E_):,} events")
cls_=A_.groupby(level=1).sum().sort_values(ascending=False)/A_.sum()*100
print("\nby class of the copy:"); print(cls_.round(1).head(6).to_string())
print("\ntop families:"); print((A_.droplevel(1).groupby(level=0).sum().sort_values(ascending=False).head(12)/A_.sum()*100).round(1).to_string())
GG=pd.read_csv(f"{G}/sv_event_gcargo.csv",usecols=["key","cls"]); GG.index=GG.key.str.replace("|","_",regex=False)
e_=pd.DataFrame({"bp":E_}).join(GG[["cls"]])
print("\nwhere the added bases sit, by the event's class (sv_event_gcargo.csv):")
print((e_.groupby("cls").bp.sum()/e_.bp.sum()*100).round(1).sort_values(ascending=False).to_string())
rows=[]
for lb in ("repbase","tair10_longest","combined","tair10_copies"):
    C=BE.read_out(f"{BD}/{lb}/cds/cds.fa.out"); C["bp"]=C.qe-C.qs+1
    rc_=C.groupby(C.cls.str.split("/").str[0]).bp.sum()
    rows.append(dict(library=LIBN[lb],cds_bp_masked=int(C.bp.sum()),pct_by_Helitron=round(100*rc_.get("RC",0)/C.bp.sum(),1)))
print("\nNEGATIVE CONTROL: gene coding sequence masked as TE, and the share by Helitron (RC) entries\n"); print(pd.DataFrame(rows).to_string(index=False))
"""

md_add = """## 5 · What each extra library adds, family by family

For the libraries that add anything on top of TAIR10 + RepBase, the entries responsible for the added bases."""

code_add = r"""
OC=pd.concat([BE.read_out(f"{BD}/combined/{c}/{c}.fa.out") for c in BE.CHR]); CC={i:[tuple(x) for x in BE.union(list(zip(d.qs,d.qe)))] for i,d in OC.groupby("id")}
for lbn in ("repbase_app","kang_denovo","splitreader","kang_full","tair10_copies"):
    O=pd.concat([BE.read_out(f"{BD}/{lbn}/{c}/{c}.fa.out") for c in BE.CHR]); add={}
    for f,d in O.groupby("fam"):
        n_=0
        for i,g in d.groupby("id"):
            n_+=BE.ulen(CC.get(i,[])+list(zip(g.qs,g.qe)))-BE.ulen(CC.get(i,[]))
        if n_>0: add[f]=n_
    A_=pd.Series(add).sort_values(ascending=False)
    print(f"{LIBN[lbn]}: {len(A_)} entries add bases beyond TAIR10 + RepBase (counted per entry, overlaps between entries counted in each); top 8:")
    print("  "+"; ".join(f"{k} {v:,}" for k,v in A_.head(8).items())+"\n")
"""

md_read = """## 6 · Conclusion

**RepBase alone is the library used: among consensus libraries it does nearly all the work, and the newer resources
add almost nothing.**
- **RepBase is the curated consensus source.** Actively maintained (release 31.09, September 2026; merging into
  Dfam under CC0), and its *A. thaliana* consensus sequences were built from Col-0 (§2). Alone it masks 73.4% of the
  SV sequence against 59.2% for the TAIR10 families; adding the TAIR10 families gives 74.5% (§4), but doubles the
  masking of TE-free gene coding sequence (0.57% → 1.14%), so RepBase is used alone. It was the classification's
  library together with the TAIR10 families until 2026-10-07; a burden refit with RepBase alone gave the same result.
- **RepBase's gain over TAIR10 is not about other accessions.** The bases RepBase adds come from families with a
  copy in Col-0 that the TAIR10 family set lacks or lumps under another name (§3).
- **SPLITREADER is a subset of RepBase, not a different library (§1b).** Of its 269 family sequences, 161 are
  identical to a RepBase entry (main or appendix), 90 nearly identical, 10 are Col-0 copies, and the remaining 8 are
  whole LTR elements that RepBase stores as separate LTR and internal parts; none is new. It holds only 34% of RepBase's
  entries and leaves out 2.1 of RepBase's 3.3 Mb (all SINEs, most Gypsy and L1).
- **The other curated or pangenome libraries add little on top:** the RepBase appendix +0.1%, the SPLITREADER family
  sequences +0.4%, the Kang 2023 pangenome de novo families +2.8% of the sequence TAIR10 + RepBase leaves unmasked
  (`added_vs_comb`, measured against the combined library).

**The one library that adds materially is not a consensus library: all 31,189 TAIR10 copies** (+24% of the unmasked
sequence; recall on Col-0 multi-copy repeats 96% vs 90%). Most of what it adds is degraded Helitron sequence, which
consensus sequences match poorly (§4b). The cost is specificity: it masks 1.9% of TE-free gene coding sequence
against 1.1% for TAIR10 + RepBase and 0.6% for RepBase alone, mostly through Helitron copies that carry captured fragments of host genes. Which
of the two is "better" depends on the use:
- for the **TE fraction of an SV** and its TE family, the consensus library is the conservative choice and is what
  GraffiTE expects;
- the copy library would raise the share of insertions called TE (≥ half TE: 47% vs 40%), mainly by calling more
  Helitron-derived sequence TE, some of which is captured gene sequence.

The gene content of insertions is read from genome annotations (`sv_insertion_cargo_repeatmasker.ipynb`, 1b),
not from TE masking, so it does not depend on this choice.

**Methods text**

> SV sequences were annotated with RepeatMasker 4.2 (`-s`, low-complexity masking on) as run by GraffiTE, using the
> *A. thaliana* consensus library of RepBase (release 31.09; Bao et al. 2015). Alternative libraries (the TAIR10 TE
> families, the RepBase appendix, the panEDTA pangenome library of Kang et al. 2023, the SPLITREADER family sequences
> of Baduel et al. 2021, and all annotated TAIR10 TE copies) were benchmarked on the same sequences; adding the TAIR10
> families masked 1.1% more SV sequence but doubled the masking of TE-free coding sequence, other consensus libraries
> added at most 3% of the unmasked sequence, and the copy-level library added mainly degraded Helitron sequence at the
> cost of masking more gene coding sequence (Supplementary note)."""

if __name__ == "__main__":
    build("te_library_choice.ipynb", [
        new_markdown_cell(md_title), new_code_cell(code_setup), new_code_cell(code_load),
        new_markdown_cell(md_total), new_code_cell(code_total),
        new_markdown_cell(md_what), new_code_cell(code_what),
        new_markdown_cell(md_rbsr), new_code_cell(code_rbsr),
        new_markdown_cell(md_col0), new_code_cell(code_col0),
        new_markdown_cell(md_gain), new_code_cell(code_gain),
        new_markdown_cell(md_bench), new_code_cell(code_bench),
        new_markdown_cell(md_copies), new_code_cell(code_copies),
        new_markdown_cell(md_add), new_code_cell(code_add),
        new_markdown_cell(md_read),
    ])
