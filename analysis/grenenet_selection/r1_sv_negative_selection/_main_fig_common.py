#!/usr/bin/env python
"""Shared pieces of the three main-figure builders (`_build_main_fig{1,2,3}_nb.py`): the setup cell,
the GrENE-Net allele-frequency data block (kMate pool frequencies, matching, load statistic, cached
matched-SNP null) and the build/execute helper. `basic` env.

`code_setup` takes its panel-dependent paths from lib.py (KMATE_PANEL): the builder writes the panel version's SV layer
(lib.SV_ADAPTIVE; arch3: results/sv_adaptive) and the panel-independent folder (lib.SV_ADAPTIVE_SHARED) into the
notebook as G and G_SHARED. `code_setup_burden` still hard-codes the arch3 layer; its builders are not panel-aware."""
import os, sys
import nbformat as nbf
from nbformat.v4 import new_notebook, new_markdown_cell, new_code_cell
from nbconvert.preprocessors import ExecutePreprocessor
HERE = os.path.dirname(os.path.abspath(__file__))
NBDIR = os.path.join(os.path.dirname(HERE), "notebooks")
sys.path.insert(0, os.path.dirname(HERE))
import lib                                      # noqa: E402  (KMATE_PANEL guard: refuses builders not in lib.PANEL_AWARE)

code_setup = r"""
import os
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from scipy import stats
import statsmodels.api as sm
from matplotlib.ticker import PercentFormatter
plt.rcParams.update({'figure.dpi':120,'font.size':8,'axes.linewidth':0.6,'savefig.bbox':'tight'})
_d=os.getcwd()                                  # the tree root, found from wherever the notebook runs (notebooks/ or a
while not os.path.isdir(os.path.join(_d,"r1_sv_negative_selection")):   # topic subfolder): getcwd()/.. broke when the
    if os.path.dirname(_d)==_d: raise RuntimeError("no grenenet_selection root above "+os.getcwd())  # notebooks moved
    _d=os.path.dirname(_d)                      # into burden_rate/, burden_count/, lfmm/ ... (2026-10-14)
GSROOT=_d
@@PANEL_PATHS@@
CTX=["CDS","UTR","intron","TE","promoter","intergenic"]
KC={"snp":"0.15","indel":"0.62","ins":"#D95F02","del":"#1B9E77"}; KL={"snp":"SNPs","indel":"short indels","ins":"insertions","del":"deletions"}
OC={"cold-specific":"#2166AC","shared":"0.45","warm-specific":"#B2182B"}
def style(ax,axis="both"):
    ax.set_axisbelow(True); ax.grid(color="0.9",lw=0.6,axis=axis)
    for sp in ax.spines.values(): sp.set_visible(False)
def panel(ax,letter): ax.annotate(letter,xy=(-0.12,1.04),xycoords="axes fraction",fontsize=11,fontweight="bold")
rng=np.random.default_rng(0)
D=pd.read_csv(f"{G}/sv_event_catalog.csv"); PALL=np.load(f"{G}/sv_event_catalog_p_poolaf.npy")   # kMate pool allele frequencies (seed mix + each garden)
GC_=pd.read_csv(f"{G}/sv_event_gcargo.csv",usecols=["key","cls","cls5"]).set_index("key")   # what each event carries (_sv_gcargo_classes.py)
D["cls"]=D.key.map(GC_.cls); D["cls5"]=D.key.map(GC_.cls5)
ok=D.passes.to_numpy(); E=D[ok].reset_index(drop=True); PE=PALL[ok]
CS=np.load(f"{G}/classic_sfs.npz"); M=int(CS["M"])
def maf(name): c=CS[f"{name}_c"].astype(float); k=CS[f"{name}_k"].astype(float); f=c/k; return np.minimum(f,1-f)
def tajD(names):
    # Tajima's D of a class, directly from its variants (no projection): per variant, c carriers among k called founders
    names=[names] if isinstance(names,str) else names
    c=np.concatenate([CS[f"{n}_c"] for n in names]).astype(float); k=np.concatenate([CS[f"{n}_k"] for n in names]).astype(float)
    h=2*c*(k-c)/(k*(k-1)); n=int(np.median(k)); j=np.arange(1,n); a1=(1/j).sum(); a2=(1/j**2).sum()
    b1=(n+1)/(3*(n-1)); b2=2*(n*n+n+3)/(9*n*(n-1)); c1=b1-1/a1; c2=b2-(n+2)/(a1*n)+a2/a1**2; e1=c1/a1; e2=c2/(a1**2+a2)
    D=lambda hh:(hh.sum()-hh.size/a1)/np.sqrt(e1*hh.size+e2*hh.size*(hh.size-1))
    return D(h),h,D


def _match_pick(snp_name,sv_name,per=50,seed=0):
    # Draw SNPs of `snp_name` reproducing `sv_name`'s call-rate (k) distribution: for every value of k among the
    # SV variants, take up to per x (number of SV variants with that k) SNPs having EXACTLY that k, without
    # replacement. Returns the chosen SNP indices, the still-live rng (so callers keep one RNG stream), and a
    # match-quality report: SV variants whose k has no SNP at all (unmatchable), and those whose k stratum was
    # capped by availability (under-drawn, so that k is under-weighted relative to the SV distribution).
    r=np.random.default_rng(seed); ks=CS[f"{snp_name}_k"].astype(int); kv=CS[f"{sv_name}_k"].astype(int)
    pick=[]; n_unmatched=0; n_capped=0
    for kk,n in zip(*np.unique(kv,return_counts=True)):
        pool=np.where(ks==kk)[0]
        if pool.size:
            if pool.size<per*n: n_capped+=int(n)
            pick.append(r.choice(pool,min(per*n,pool.size),replace=False))
        else: n_unmatched+=int(n)
    rep=dict(n_sv=int(kv.size),unmatched=n_unmatched,frac_unmatched=n_unmatched/kv.size,
             capped=n_capped,frac_capped=n_capped/kv.size)
    return np.concatenate(pick),r,rep

def maf_matched(snp_name,sv_name,per=50,seed=0):
    # Folded MAF of that same matched SNP draw -- the SFS counterpart of tajD_matched, using the IDENTICAL sample.
    pick,_,rep=_match_pick(snp_name,sv_name,per,seed)
    c=CS[f"{snp_name}_c"].astype(float)[pick]; k=CS[f"{snp_name}_k"].astype(float)[pick]
    f=c/k; return np.minimum(f,1-f),rep

def tajD_matched(snp_name,sv_name,per=50,seed=0):
    # Tajima's D of SNPs re-weighted to the SV class's call-rate distribution (sampling in `_match_pick`).
    # Bootstrap CI over the drawn SNPs.
    pick,r,_=_match_pick(snp_name,sv_name,per,seed)
    cs=CS[f"{snp_name}_c"].astype(int); ks=CS[f"{snp_name}_k"].astype(int)
    c=cs[pick].astype(float); k=ks[pick].astype(float)
    h=2*c*(k-c)/(k*(k-1)); n=int(np.median(k)); j=np.arange(1,n); a1=(1/j).sum(); a2=(1/j**2).sum()
    b1=(n+1)/(3*(n-1)); b2=2*(n*n+n+3)/(9*n*(n-1)); c1=b1-1/a1; c2=b2-(n+2)/(a1*n)+a2/a1**2; e1=c1/a1; e2=c2/(a1**2+a2)
    D=lambda hh:(hh.sum()-hh.size/a1)/np.sqrt(e1*hh.size+e2*hh.size*(hh.size-1)); bs=[D(r.choice(h,h.size)) for _ in range(100)]
    return D(h),np.percentile(bs,2.5),np.percentile(bs,97.5)

def tajD_ci(names,B=300):
    d,h,D=tajD(names)
    if h.size>20000:                                  # large SNP classes: CI is negligible, fewer draws
        bs=[D(rng.choice(h,h.size)) for _ in range(40)]
    else: bs=[D(rng.choice(h,h.size)) for _ in range(B)]
    return d,np.percentile(bs,2.5),np.percentile(bs,97.5)
print(f"events passing: {len(E):,} ({(E.kind=='ins').sum():,} insertions, {(E.kind=='del').sum():,} deletions)")
pfmt=lambda p: "p < 0.001" if p<=0.001 else f"p = {p:.2g}"
"""
_PANEL_PATHS = (f"PANEL={lib.PANEL!r}   # written by _main_fig_common.py from lib.py (KMATE_PANEL)\n"
                f"G={lib.SV_ADAPTIVE!r}   # the panel version's SV layer\n"
                f"G_SHARED={lib.SV_ADAPTIVE_SHARED!r}   # panel-independent tables (context_genome_share.csv)")
code_setup = code_setup.replace("@@PANEL_PATHS@@", _PANEL_PATHS)

code_grenenet = r"""
GS=np.load(f"{G}/garden_af_event.npz"); PV=GS["p"].astype(np.float64); KD=GS["kind"].astype(str); CX=GS["ctx"]; ZN=GS["zone"].astype(str); ORG=GS["origin"].astype(str); BIO=GS["bio1"]
NCAR=GS["n"].astype(int); B1V=GS["b1"]; NCV,NWV=GS["nc"],GS["nw"]
# POLARITY="minor" (set before this cell): every variant -- SNP, indel, SV -- by its MINOR allele among its called founders
# (`_sv_garden_af.py` minor fields): frequency p where the non-Col-0 allele is minor, else 1 - p; carrier count, climate and
# origin class of the minor allele's carriers; insertions and deletions pooled as kind "sv" (KD0 keeps ins / del); variants
# whose minor allele is carried by < 2 founders are dropped (kind "drop"). Default: the non-Col-0 allele, as before.
POL_=globals().get("POLARITY","nonref"); KD0=KD.copy()
if POL_=="minor":
    PV=np.where(GS["minor_nonref"][:,None],PV,1-PV); NCAR=GS["mn"].astype(int); B1V=GS["b1m"]; NCV,NWV=GS["nc_m"],GS["nw_m"]
    ORG=GS["origin_m"].astype(str); KD=np.where(np.isin(KD,["ins","del"]),"sv",KD); KD=np.where(NCAR>=2,KD,"drop")
BQ=np.quantile(B1V[KD=="snp"],[0.2,0.4,0.6,0.8]); QCL=np.digitize(B1V,BQ)          # carrier-climate quintile (edges from SNPs)
CB=np.array([2,3,4,5,6,8,11,16,26,51,1000])
CELLX=NCAR*10+QCL                                   # exact match: same number of carrier founders x same carrier-climate quintile
CELLB=np.digitize(NCAR,CB)*10+QCL                   # fallback: carrier-count bin x quintile, used only when the exact cell holds no SNP
SH=(NCV>0)&(NWV>0); zc=np.where(ZN=="cold","#2166AC",np.where(ZN=="hot","#B2182B","0.6"))
CATZ=np.full(int(GS["cat_row"].max())+1,-1); CATZ[GS["cat_row"][GS["cat_row"]>=0]]=np.where(GS["cat_row"]>=0)[0]   # catalog row -> row here
def matched_snps(ms,mn,cx=None,cb=None):
    # every event is compared with ALL SNPs of the comparison set in its cell (default: carrier count x climate quintile, CELLX;
    # fallback CELLB when the exact cell holds no SNP); the SNP set is weighted so its composition equals the events'
    cx=CELLX if cx is None else cx; cb=CELLB if cb is None else cb
    si=np.where(mn)[0]; w=np.zeros(si.size); ex=cx[si]; cbs=cb[si]
    cnt_ex=pd.Series(ex).value_counts(); cnt_cb=pd.Series(cbs).value_counts(); nfall=0
    for c,k in pd.Series(cx[ms]).value_counts().items():
        if c in cnt_ex.index: w[ex==c]+=k/cnt_ex[c]
        else:
            b=cb[ms][cx[ms]==c][0]; nfall+=k
            if b in cnt_cb.index: w[cbs==b]+=k/cnt_cb[b]
    return si,w,nfall
def load_diff(ms,mn,cx=None,cb=None):
    # per garden: relative change of the class's summed frequency (its load) minus the same for the matched SNPs
    si,w,_=matched_snps(ms,mn,cx,cb); Ls=np.nansum(PV[ms],0); Ln=np.nansum(PV[si]*w[:,None],0)
    return (Ls[1:]/Ls[0]-1)-(Ln[1:]/Ln[0]-1)
def rel_change(ms):
    # per garden: relative change of the class's summed frequency from the seed mix, no matching
    Ls=np.nansum(PV[ms],0); return Ls[1:]/Ls[0]-1
CELLF=NCAR*10; CELLFB=np.digitize(NCAR,CB)*10            # frequency-only matching: carrier count, no climate
def _matched_null_compute(ms,mn,ndraw,seed):
    # random SNP sets with the class's composition: one SNP per event drawn from the event's exact cell (fallback: its bin cell), same statistic
    r=np.random.default_rng(seed); si,w,_=matched_snps(ms,mn); Ln=np.nansum(PV[si]*w[:,None],0); base=Ln[1:]/Ln[0]-1
    ex=CELLX[si]; cb=CELLB[si]; pools=[]
    for c,k in pd.Series(CELLX[ms]).value_counts().items():
        pool=si[ex==c]
        if pool.size==0: pool=si[cb==CELLB[ms][CELLX[ms]==c][0]]
        if pool.size: pools.append((pool,int(k)))
    out=np.empty(ndraw)
    for t in range(ndraw):
        pick=np.concatenate([r.choice(pool,k) for pool,k in pools]); Ls=np.nansum(PV[pick],0); out[t]=(Ls[1:]/Ls[0]-1-base).mean()
    return out
def null_p(obs,null,two_sided=False):
    return (np.abs(null-null.mean())>=abs(obs-null.mean())).mean() if two_sided else (null<=obs).mean()
import hashlib
def matched_null(ms,mn,ndraw=1000,seed=1):
    key=hashlib.md5(np.packbits(np.asarray(ms)).tobytes()+np.packbits(np.asarray(mn)).tobytes()+f"exact_{ndraw}_{seed}_{PV.shape}_{POL_}_{os.path.getmtime(f'{G}/garden_af_event.npz')}".encode()).hexdigest()[:16]
    os.makedirs(f"{G}/cache",exist_ok=True); f=f"{G}/cache/null_{key}.npy"
    if os.path.exists(f): return np.load(f)
    out=_matched_null_compute(ms,mn,ndraw,seed); np.save(f,out); return out
"""


# where each notebook lives now that notebooks/ is split into topic folders (2026-10-14). Builders passing a bare name
# used to write it to notebooks/ itself, beside the live copy in its folder; count notebooks go to burden_count/.
NB_HOME = {"sv_main_fig1.ipynb": "panel_description", "gea_te_cargo.ipynb": "lfmm", "sv_allele_change_te.ipynb": "TE_cds"}


def nb_path(name):
    if "/" not in name:
        if name.endswith("_count.ipynb"): name = f"burden_count/{name}"
        elif name in NB_HOME: name = f"{NB_HOME[name]}/{name}"
    return os.path.join(NBDIR, name)


def build(name, cells):
    nb = new_notebook(cells=cells)
    out = nb_path(name)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    ep = ExecutePreprocessor(timeout=1800, kernel_name="basic", startup_timeout=180)
    ep.preprocess(nb, {"metadata": {"path": os.path.dirname(out)}})    # run where it lives, as Jupyter would
    with open(out, "w") as f:
        nbf.write(nb, f)
    print(f"[built+executed] {out}")


# Setup cell shared by the founder-burden notebooks (palette, style helpers, save).
# Lifted here from `_build_sv_burden_final_nb.py` on 2026-09-29 so that builder could be archived
# without breaking the notebooks that import it.
code_setup_burden = r"""
import os, glob
import numpy as np, pandas as pd, matplotlib as mpl, matplotlib.pyplot as plt
from scipy import stats
plt.rcParams.update({"figure.dpi":120,"font.size":8,"axes.linewidth":0.6,"savefig.bbox":"tight","legend.frameon":False})
_d=os.getcwd()                                  # the tree root, found from wherever the notebook runs (notebooks/ or a
while not os.path.isdir(os.path.join(_d,"r1_sv_negative_selection")):   # topic subfolder): getcwd()/.. broke when the
    if os.path.dirname(_d)==_d: raise RuntimeError("no grenenet_selection root above "+os.getcwd())  # notebooks moved
    _d=os.path.dirname(_d)                      # into burden_rate/, burden_count/, lfmm/ ... (2026-10-14)
GSROOT=_d
G=f"{GSROOT}/r1_sv_negative_selection/results/sv_adaptive"; os.makedirs(f"{G}/plots",exist_ok=True)
# colours: insertions forest green, deletions orange, SNPs grey; dark -> light = coding -> promoter -> intergenic
# (no blue or red: those are the garden-temperature scale)
PAL={"snp_CDS":"0.25","snp_promoter":"0.45","snp_intergenic":"0.65",
     "ins_CDS":"#2F4A1F","ins_promoter":"#4E6B3A","ins_intergenic":"#9DB58C",
     "del_CDS":"#B04A00","del_promoter":"#F07A2E","del_intergenic":"#F8BE91"}; PC=lambda t: PAL[t.split(":")[0]]         # colour of a term (interactions take their term's colour)
def style(a,axis="x"):
    a.set_axisbelow(True); a.grid(color="0.9",lw=0.6,axis=axis)
    for s_ in a.spines.values(): s_.set_visible(False)
def panel(a,letter,x=-0.08,y=1.04): a.annotate(letter,xy=(x,y),xycoords="axes fraction",fontsize=11,fontweight="bold",ha="right")
M="\u2212"
def pct(v,d=3): return f"{v:+.{d}g}%".replace("-",M)
NBPLOTS=f"{GSROOT}/notebooks/plots"; os.makedirs(NBPLOTS,exist_ok=True)          # notebooks/plots/, for the figures kept with the notebook
def save(fig,name,nb=False):
    for d in ([f"{G}/plots"]+([NBPLOTS] if nb else [])):
        fig.savefig(f"{d}/{name}.png",dpi=200,bbox_inches="tight"); fig.savefig(f"{d}/{name}.pdf",bbox_inches="tight")
"""
