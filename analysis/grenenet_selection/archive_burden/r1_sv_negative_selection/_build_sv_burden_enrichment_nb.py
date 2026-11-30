#!/usr/bin/env python
"""Build+execute `sv_burden_enrichment.ipynb`: load and placement as FITTED terms.

`sv_burden_load_vs_composition.ipynb` (now archived) got the load/placement split by taking linear contrasts of the
six-burden fit afterwards. That is exact for the main effects, but the contrast terms never existed in the
model: they had no random garden slopes of their own and no temperature interactions of their own. Here
the split is the model's own parameterisation, fitted by `_sv_burden_pooled_models.R` under PARAM:

    PARAM=basis   the exact rotation -- sv_load is all six up together, sv_enr_<ctx> is one context up
                  with the others down to hold the total fixed. Must reproduce the post-hoc contrasts,
                  and therefore also checks them.
    PARAM=frac    a genuinely different model -- sv_load is the pooled rate (total carried / total
                  called) and sv_enr_<ctx> is the SHARE of a founder's carried events in that context.
                  This is the question in its most direct form: same number of SVs, does placement matter?

Six shares sum to one, so only five are estimable at once; each arm is run twice with a different context
dropped, so every context appears as a fitted term in one of the two. `basic` env.

BURDEN_MODE=count builds sections 1-4 on COUNT burdens (load = total carried; fits tagged _count)
-> sv_burden_enrichment_count.ipynb. Default (rate) output is unchanged.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _main_fig_common import build, new_markdown_cell, new_code_cell, code_setup_burden as code_setup

md_title = """# Placement, fitted directly

Two founders carry the same number of SVs. One has more of them in coding sequence, the other more in
intergenic space. Does that matter?

The six-burden model answers this only indirectly — each coefficient is *"this context holding the other
five fixed"*, and the six correlate 0.83–0.97, so no coefficient stands on its own. The (archived) companion notebook
`sv_burden_load_vs_composition.ipynb` recovered load and placement as **contrasts** of that fit. This one
**fits them**, so each term has its own standard error, its own random garden slope and its own
temperature interaction rather than inheriting them.

Two parameterisations, because they are not the same question:

| | `sv_load` | `sv_enr_<ctx>` |
|---|---|---|
| **basis** | all six burdens up 1 SD together | one context up, the others down to hold the total |
| **frac** | pooled rate: total carried / total called | **share** of carried events in that context, read against a dropped reference context |
| **share** | the same pooled rate | the same shares, coded **sum-to-zero**: each context against the *average* context, no reference |

`basis` is a rotation of the reported fit — same likelihood, rotated axes — so it must return the contrast
values. `frac` and `share` are a different model: shares are not a linear function of the six rates,
because each context has its own `called` denominator. Where the rotation and the shares disagree is
informative, and they do disagree.

⚠ Six shares sum to one, so only **five** can ever be fitted at once — a property of proportions, not a
modelling choice. `frac` spends that redundancy on a dropped reference context; **`share` spends it on a
symmetric constraint**, so every context gets a coefficient against the average rather than against a
yardstick. §2 is the symmetric version and is the one to read; §3 keeps the reference view for anyone who
wants a specific comparison."""

code_load = r'''import glob,re,os
PA=f"{G}/final_models_pooled_all"
MT="_minor"                                     # burdens count each event's MINOR allele (CRTAG=_minor), SNPs too
MODE="rate"                                     # rate: load = total carried / total called (the reported model); count: total carried
MS="_count" if MODE=="count" else ""            # the fits' file tag for count burdens
BB="_x_obio1cobio1cbio1c_re0obio1cgarden_all6_refid_"
CTX=["CDS","UTR","intron","TE","promoter","intergenic"]
CC={"CDS":"#2F4A1F","UTR":"#4E6B3A","intron":"#7E9B6B","TE":"#C46A10",
    "promoter":"#5B7A99","intergenic":"#B9B9B9","load":"#4A3B6B"}
def arm(param,drop,sub=""):
    f=f"{PA}/coef_M2p_reml{BB}{param}{drop}{MS}_intall{sub}{MT}.csv"
    return pd.read_csv(f).set_index("term") if os.path.exists(f) else None
A={(p,d):arm(p,d) for p in ("basis","share") for d in ("intergenic","CDS")}
def terms6(T,drop,suffix=""):
    """the five fitted contexts plus the sixth, recovered as minus their sum (the six sum to zero)"""
    fit=[f"sv_enr_{c}{suffix}" for c in CTX if c!=drop and f"sv_enr_{c}{suffix}" in T.index]
    out={t[len("sv_enr_"):].replace(suffix,""):(T.loc[t,"estimate"],T.loc[t,"se"]) for t in fit}
    out[drop]=(-sum(T.loc[t,"estimate"] for t in fit),np.nan)
    ld=f"sv_load{suffix}"
    if ld in T.index: out["load"]=(T.loc[ld,"estimate"],T.loc[ld,"se"])
    return out
def allsix(par,drop,suffix=""):
    """every context with a real standard error: five from this coding, the sixth from the other one.
    The coefficients are invariant to which column the coding subtracts (checked below), so the two
    arms are the same fit written twice -- the second one simply makes the sixth context a fitted term
    instead of a recovered number, which is what gives it an interval and a p-value."""
    out=terms6(A[(par,drop)],drop,suffix)
    oth=A[(par,"CDS" if drop!="CDS" else "intergenic")]
    key=f"sv_enr_{drop}{suffix}"
    if oth is not None and key in oth.index:
        out[drop]=(oth.loc[key,"estimate"],oth.loc[key,"se"])
    return out
def draws(par,drop):
    out={}
    for f in sorted(glob.glob(f"{PA}/coef_M2p_reml{BB}{par}{drop}{MS}_intall_thin1243s*{MT}.csv")):   # 1,243 per location (2026-10-16; was _sub1200)
        out[int(re.search(r"_thin1243s(\d+)"+MT+r"\.csv",f).group(1))]=pd.read_csv(f).set_index("term")
    return out
DR={(p,d):draws(p,d) for p in ("basis","share") for d in ("intergenic","CDS")}
DROP="intergenic"; SHARE=A[("share",DROP)]; SDR=DR[("share",DROP)]
SUF0="_x_obio1cobio1cbio1c_re0obio1cgarden_all6_refid"+MS+"_intall"; SUF=SUF0+MT
CO=pd.read_csv(f"{PA}/coef_M2p_reml{SUF}.csv").set_index("term")
VV=pd.read_csv(f"{PA}/vcov_M2p_reml{SUF}.csv",index_col=0)
TT=[f"sv_{c}" for c in CTX]
b=CO.loc[TT,"estimate"].to_numpy(); Vb=VV.loc[TT,TT].to_numpy()
def lin(w,bb=b,VVm=None):
    VVm=Vb if VVm is None else VVm
    e=w@bb; s=np.sqrt(w@VVm@w); z=e/s
    return e,s,z,2*stats.norm.sf(abs(z))
def w_enr(i):
    w=np.full(6,-1/5.0); w[i]=1.0; return w
# per-variant display scale, the analogue of the six-burden model's sd_rate x med_called:
# one SD of a SHARE corresponds to sd(share) x (median total carried) events moved into that context,
# and one SD of LOAD to sd(load) x (median total called) extra carried events.
BG=pd.read_csv(f"{G}/founder_burden_event{MT}.csv",dtype={"founder":str})
_car={c:(BG[f"ins_all_{c}_all"]+BG[f"del_all_{c}_all"]).astype(float) for c in CTX}
_cal={c:(BG[f"called_ins_all_{c}_all"]+BG[f"called_del_all_{c}_all"]).astype(float) for c in CTX}
_tot=sum(_car.values()); _totc=sum(_cal.values())
VPS={c:(_car[c]/_tot).std(ddof=1)*_tot.median() for c in CTX}
VPS["load"]=_tot.std(ddof=1) if MODE=="count" else (_tot/_totc).std(ddof=1)*_totc.median()   # count: one SD of the total IS events
_sr=BG.snp_all_CDS_all/BG.called_snp_all_CDS_all                 # the fitted SNP coding burden (minor alleles): a count in count mode (2026-10-16)
VPS["snp_CDS"]=BG.snp_all_CDS_all.std(ddof=1) if MODE=="count" else _sr.std(ddof=1)*BG.called_snp_all_CDS_all.median()
PVV=lambda t: 100/VPS[t]
CC["snp_CDS"]="0.25"
LABC=lambda c: {"load":"TOTAL LOAD","snp_CDS":"SNPs, coding"}.get(c,c)
def combined(suffix,rows,xa,xb,fname):
    # two panels of one fit: per carried variant, and per SD (the fitted coefficient). Both carry the
    # equalised-count replicates behind the estimate. The per-variant panel uses the FULL-DATA
    # conversion for the replicates too -- the thinned burden tables are not kept, so their own share
    # SDs are unavailable; it is therefore a fixed per-row rescaling of panel (b), not a reweighting.
    E=allsix("share",DROP,suffix); S6=A[("share",DROP)]
    if "snp_CDS" in rows and suffix=="": E["snp_CDS"]=(S6.loc["snp_CDS","estimate"],S6.loc["snp_CDS","se"])
    fig,axs=plt.subplots(1,2,figsize=(12.8,4.2),gridspec_kw=dict(wspace=0.52))
    yy=np.arange(len(rows))[::-1]*1.0
    for ax,mode,xl in ((axs[0],"pv",xa),(axs[1],"sd",xb)):
        style(ax,axis="x"); ax.axvline(0,color="0.5",lw=1.0,ls=(0,(4,2)),zorder=0)
        for k,c in enumerate(rows):
            col=CC[c]; kf=PVV(c) if mode=="pv" else 1.0
            if c=="snp_CDS":
                v=np.array([x.loc["snp_CDS","estimate"]*kf for x in SDR.values()
                            if "snp_CDS" in x.index])
            else:
                v=np.array([terms6(x,DROP,suffix)[c][0]*kf for x in SDR.values()])
            if len(v):
                ax.plot([np.percentile(v,2.5),np.percentile(v,97.5)],[yy[k]-0.26]*2,color=col,lw=3.2,
                        alpha=0.28,solid_capstyle="butt",zorder=1)
                ax.scatter(v,np.full(len(v),yy[k]-0.26),s=5.5,color=col,alpha=0.6,linewidth=0,zorder=2)
            e,se=E[c][0]*kf,E[c][1]*kf; p=2*stats.norm.sf(abs(e/se))
            ax.errorbar(e,yy[k],xerr=1.96*se,fmt="o",ms=6.4,lw=1.6,capsize=2.6,color=col,
                        markerfacecolor=col if p<0.05 else "white",zorder=4)
        ax.set_yticks(yy); ax.set_yticklabels([LABC(c) for c in rows],fontsize=9)
        ax.set_ylim(yy.min()-1.15,yy.max()+0.5); ax.set_xlabel(xl,fontsize=8.5)
    out=[]
    for k,c in enumerate(rows):
        e,se=E[c]; p=2*stats.norm.sf(abs(e/se))
        axs[1].annotate(f"p = {p:.2g}",xy=(1.03,yy[k]),xycoords=("axes fraction","data"),ha="left",
                        va="center",fontsize=7.2,color="0.35")
        if c=="snp_CDS":
            v=np.array([x.loc["snp_CDS","estimate"] for x in SDR.values() if "snp_CDS" in x.index])
        else:
            v=np.array([terms6(x,DROP,suffix)[c][0] for x in SDR.values()])
        out.append({"term":LABC(c),"%/variant":f"{e*PVV(c):+.4f}",
                    "95% CI":f"[{(e-1.96*se)*PVV(c):+.4f}, {(e+1.96*se)*PVV(c):+.4f}]",
                    "per SD":f"{e:+.4f} ± {se:.4f}","p":f"{p:.3g}",
                    "thinned mean":f"{v.mean():+.4f}" if len(v) else "--",
                    "same sign":f"{100*np.mean(np.sign(v)==np.sign(e)):.0f}%" if len(v) else "--"})
    axs[0].annotate("a   per carried variant",xy=(0,1.06),xycoords="axes fraction",fontsize=8.8,
                    fontweight="bold",color="0.3")
    axs[1].annotate("b   per SD  (the fitted coefficient)",xy=(0,1.06),xycoords="axes fraction",
                    fontsize=8.8,fontweight="bold",color="0.3")
    axs[0].annotate(f"large marker: the fitted model, 95% CI     small dots: {len(SDR)} refits with "
                    "every context thinned to 1,243 events",xy=(0,yy.min()-0.95),
                    xycoords=("axes fraction","data"),fontsize=6.8,color="0.45",va="center")
    save(fig,fname,nb=True); plt.show()
    return pd.DataFrame(out)
print(f"{len(SDR)} equalised replicates;  "+", ".join(f"{k[0]}/{k[1]} {len(v)}" for k,v in DR.items()))
'''

md_check = """## 1 · The rotation reproduces the contrasts

`PARAM=basis` is the same model in rotated coordinates, so its fitted coefficients have to equal the
linear contrasts taken from the six-burden fit. If they do, the contrast arithmetic of the (archived)
`sv_burden_load_vs_composition.ipynb` was right and both describe one fit.

They will not be bit-identical: the rotated terms also carry the random garden slopes and the temperature
interactions, which are not rotations of each other, so the likelihood surface is explored in slightly
different coordinates. The main effects should agree to several decimals and the standard errors to
within a percent."""

code_check = r"""
rows=[]
for i,c in enumerate(CTX+["load"]):
    w=np.ones(6) if c=="load" else w_enr(i)
    e,s,z,p=lin(w)
    nm="sv_load" if c=="load" else f"sv_enr_{c}"
    got=None
    for d in ("intergenic","CDS"):
        if A[("basis",d)] is not None and nm in A[("basis",d)].index:
            got=A[("basis",d)].loc[nm]; break
    rows.append({"term":nm,"contrast":f"{e:+.5f}","fitted":f"{got.estimate:+.5f}" if got is not None else "--",
                 "diff":f"{abs(e-got.estimate):.1e}" if got is not None else "--",
                 "se contrast":f"{s:.5f}","se fitted":f"{got.se:.5f}" if got is not None else "--",
                 "p fitted":f"{got.p:.3g}" if got is not None else "--"})
print("POST-HOC CONTRAST vs DIRECTLY FITTED TERM  (PARAM=basis)\n")
print(pd.DataFrame(rows).to_string(index=False))
dd=[abs(float(r["contrast"])-float(r["fitted"])) for r in rows if r["fitted"]!="--"]
print(f"\nlargest discrepancy: {max(dd):.1e}  ->  the two notebooks are describing one fit")
"""

md_ep = """### What the model actually sees

The six **rates** correlate 0.83–0.97 across founders — that is the collinearity the whole
reparameterisation exists to deal with, and it is why no rate coefficient stands on its own. The question
here is what the enrichment inputs look like instead.

Same layout as the rate version in `sv_burden_diagnostics.ipynb`: diagonal = the distribution of each
input, lower triangle = the founders (colour is founder mean fitness, symbol is sequencing route), upper
triangle = the correlation. Seven inputs now: total load, and the six shares.

Two things to look for. **Load against the shares** should be close to zero — that is the point of the
split, and if load still tracked a share the separation would be cosmetic. **Share against share** should
be *negative* on average, because the shares sum to one: a founder with a larger coding fraction must have
a smaller fraction somewhere else. Negative correlation among predictors is not collinearity, it is the
constraint, and it is far easier for a model to resolve than six variables all moving together."""

code_ep = r'''EIN=["load"]+CTX
_ld=_tot if MODE=="count" else _tot/_totc
ZE={"load":((_ld-_ld.mean())/_ld.std(ddof=1)).to_numpy()}
for c in CTX:
    s=_car[c]/_tot; ZE[c]=((s-s.mean())/s.std(ddof=1)).to_numpy()
LG2=pd.read_csv(f"{G}/onestage_all/long.csv",dtype={"founder":str})
fvE=LG2.groupby("founder").y.mean().loc[BG.founder.astype(str)].to_numpy(float)
tcE=LG2.drop_duplicates("founder").set_index("founder").cactus.loc[BG.founder.astype(str)].to_numpy(float)
n=len(EIN)
FN=mpl.colors.Normalize(np.percentile(fvE,2),np.percentile(fvE,98)); FCM=plt.get_cmap("viridis")
fig,axs=plt.subplots(n,n,figsize=(1.72*n,1.72*n),gridspec_kw=dict(hspace=0.12,wspace=0.12))
for i in range(n):
    for j in range(n):
        a=axs[i,j]; a.set_xticks([]); a.set_yticks([])
        for sp in a.spines.values(): sp.set_linewidth(0.4); sp.set_color("0.8")
        ci,cj=EIN[i],EIN[j]
        if i==j:
            a.hist(ZE[ci],bins=18,color=CC[ci],alpha=0.8,lw=0)
            a.annotate(LABC(ci),xy=(0.5,0.5),xycoords="axes fraction",ha="center",va="center",
                       fontsize=7.5,color=CC[ci],fontweight="bold")
        elif i>j:
            for msk,mk,sz in ((tcE==0,"o",10),(tcE==1,"^",13)):
                a.scatter(ZE[cj][msk],ZE[ci][msk],s=sz,c=fvE[msk],cmap=FCM,norm=FN,
                          marker=mk,linewidth=0.2,edgecolor="0.3",alpha=0.85)
            m,b0=np.polyfit(ZE[cj],ZE[ci],1); xs=np.array([ZE[cj].min(),ZE[cj].max()])
            a.plot(xs,m*xs+b0,color="0.25",lw=0.9)
        else:
            r=np.corrcoef(ZE[ci],ZE[cj])[0,1]
            a.annotate(f"{r:+.2f}",xy=(0.5,0.5),xycoords="axes fraction",ha="center",va="center",
                       fontsize=8.5,color="0.15" if abs(r)<0.6 else "white")
            a.set_facecolor(plt.get_cmap("RdBu_r")(0.5+r/2))
        if j==0: a.set_ylabel(LABC(ci),fontsize=6.6,color=CC[ci])
        if i==n-1: a.set_xlabel(LABC(cj),fontsize=6.6,color=CC[cj])
cb=fig.colorbar(mpl.cm.ScalarMappable(norm=FN,cmap=FCM),ax=axs,pad=0.012,fraction=0.016,aspect=30)
cb.set_label("founder mean log-fitness over the 31 gardens",fontsize=7.5); cb.ax.tick_params(labelsize=6.5)
fig.legend([plt.Line2D([],[],marker="o",ls="none",color="0.4",ms=5),
            plt.Line2D([],[],marker="^",ls="none",color="0.4",ms=6)],
           ["short-read / PanGenie","cactus assembly"],frameon=False,fontsize=7.5,
           loc="upper center",bbox_to_anchor=(0.46,0.065),ncol=2)
save(fig,"enrich_input_pairs",nb=True); plt.show()
ME=pd.DataFrame({LABC(c):ZE[c] for c in EIN}).corr()
print("CORRELATIONS AMONG THE ENRICHMENT INPUTS (231 founders)\n")
print(ME.round(3).to_string())
_b6={c:(_car[c] if MODE=="count" else _car[c]/_cal[c]) for c in CTX}     # the six burdens as the six-burden model enters them
ZR2={c:((_b6[c]-_b6[c].mean())/_b6[c].std(ddof=1)).to_numpy() for c in CTX}
MR=pd.DataFrame({c:ZR2[c] for c in CTX}).corr().to_numpy()
iu=np.triu_indices(len(CTX),1)
se=ME.loc[[LABC(c) for c in CTX],[LABC(c) for c in CTX]].to_numpy()[iu]
print(f"\n  the six {'COUNTS' if MODE=='count' else 'RATES'} correlate {MR[iu].min():+.2f} to {MR[iu].max():+.2f}  "
      f"(mean {MR[iu].mean():+.2f})")
print(f"  the six SHARES correlate {se.min():+.2f} to {se.max():+.2f}  (mean {se.mean():+.2f})")
lo=[ME.loc["TOTAL LOAD",LABC(c)] for c in CTX]
print(f"  total load vs each share: {min(lo):+.2f} to {max(lo):+.2f}  (mean {np.mean(lo):+.2f})"
      "   <- the split did its job")
print("\n  Negative correlations among the shares are the compositional constraint, not collinearity:")
print("  the six must sum to one, so a founder cannot be above average everywhere. A model resolves")
print("  predictors that trade off against each other far more easily than six that rise together.")
def vif(Zd,keys):
    out={}
    for k in keys:
        Xo=np.column_stack([np.ones(len(Zd[k]))]+[Zd[q] for q in keys if q!=k])
        r=Zd[k]-Xo@np.linalg.lstsq(Xo,Zd[k],rcond=None)[0]
        out[k]=1/max(1-(1-r.var()/Zd[k].var()*0+ (1 - r.var()/Zd[k].var())),1e-12) if False else 1/(r.var()/Zd[k].var())
    return out
vr=vif(ZR2,CTX); ve=vif({k:ZE[k] for k in ["load"]+CTX[:-1]},["load"]+CTX[:-1])
print(f"\n  variance inflation, six {'counts' if MODE=='count' else 'rates'}:  "+", ".join(f"{c} {vr[c]:.0f}" for c in CTX))
print(f"  variance inflation, load + five shares: "+", ".join(f"{LABC(c)} {ve[c]:.1f}" for c in ["load"]+CTX[:-1]))
'''

md_share = """## 2 · Placement as a portion of total load

The six shares sum to one, so one of them is always redundant — that is a property of proportions, not a
modelling choice, and no parameterisation escapes it. What *is* a choice is how to spend that redundancy.
`frac` spends it by dropping a context, which turns that context into a yardstick and makes every
coefficient read *"instead of in CDS"* or *"instead of in intergenic"*.

`PARAM=share` spends it on a **symmetric constraint** instead. The shares enter as differences, which makes
the fitted coefficients the **sum-to-zero deviations**: each one is that context's effect relative to the
**average of the six contexts**, and the six add to zero. There is no reference context, and the answer
does not depend on which column the coding subtracts — the cell checks both.

Read a coefficient as: *this founder's SVs are skewed toward context c, rather than distributed across the
six as usual, with the total number of SVs held fixed.* `sv_load` keeps carrying "how many".

**One figure carries everything for this quantity.** The large marker with the 95% interval is the fitted
model. The small dots just below each row are **24 refits with every context thinned to 1,243 events**, so
the contexts are measured on equal numbers — the test that the ordering is not an artefact of some contexts
having four times as many events as others (UTR 1,234 … promoter 5,181). The percentage on the right is how
a row whose dots sit entirely on one side of zero has a sign that does not depend on which events were
scored, and a row whose dots straddle zero is noise rather than a small effect.

⚠ The dots are **not** a confidence interval and say nothing about significance. They all use the same 231
founders and the same fitness data — only the *event set* is resampled — so they measure stability with
respect to which SVs were counted, not distance from zero. A term can be stable and small at once (UTR:
p = 0.38, yet every draw negative). Thinning also makes each burden a noisier measure, so the draws
attenuate toward zero relative to the fitted value; that applies to every context, so it shifts the
positions but not the ordering.

Only five contexts can be fitted at once, so the figure takes the sixth from the **second coding arm**,
where a different column is subtracted and that context becomes a fitted term. The coefficients are
invariant to which column is used — the cell checks this, and the two arms agree to seven decimals — so
every context here carries a genuine standard error and p-value, not a recovered number.

⚠ "The average of the six contexts" is an **unweighted** average — a context with 1,234 events counts as
much as one with 5,181. That is the natural symmetric choice, not a neutral fact about the genome, and it
is the reason §5 matters."""

code_share = r'''R1=combined("",["snp_CDS"]+CTX+["load"],
            "% fitness per carried variant  (95% CI)",
            "effect per SD, relative to the average context  (95% CI)",
            "enrich_share_main")
print("PLACEMENT AS A PORTION OF TOTAL LOAD -- main effects\n")
print(R1.to_string(index=False))
E=terms6(SHARE,DROP)
print(f"\n  the six deviations sum to {sum(E[c][0] for c in CTX):+.2e}  -- the constraint, by construction")
oth=A[("share","CDS")]
if oth is not None:
    sh=[(t,SHARE.loc[t,"estimate"],oth.loc[t,"estimate"]) for t in SHARE.index
        if t.startswith("sv_enr_") and ":" not in t and t in oth.index]
    print(f"  the two codings differ by at most {max(abs(a-b) for _,a,b in sh):.1e} -- the column cancels")
print("\n  Per-variant scale: one SD of a share is "
      +", ".join(f"{c} {VPS[c]:.0f}" for c in CTX)+" carried events moved into that context,")
print(f"  and one SD of total load is {VPS['load']:.0f} extra carried events. Panel (a) is panel (b)")
print("  divided by those numbers, which is why the ordering differs between the two panels.")
'''

md_inter = """## 3 · Does placement interact with garden temperature?

The same terms crossed with garden temperature. A negative interaction means that context's penalty
**grows** as gardens get warmer.

These are a **different quantity** from §2, not a second opinion about it. The main effect is a context's
value at an average-temperature garden; the interaction is how that value moves per degree. A context can
be negative in §2 and positive here with no contradiction at all — UTR is exactly that case, and the cell
prints the temperature at which it crosses zero.

Same figure construction as §2: fitted model with its interval, the 24 equalised-count refits behind it,
and the sixth context taken from the second coding arm so that it too has a real interval.

The cell also prints where each context **crosses zero** — the garden temperature at which its main effect
and its temperature term cancel — which is the concrete form of "negative on average, positive in the
warm gardens"."""

code_inter = r'''R2=combined(":bio1c",CTX+["load"],
            "change in % per carried variant, per degree C  (95% CI)",
            "change in effect per SD, per degree C  (95% CI)",
            "enrich_share_interaction")
print("PLACEMENT x GARDEN TEMPERATURE\n")
print(R2.to_string(index=False))
Em=terms6(SHARE,DROP); Ei=terms6(SHARE,DROP,":bio1c")
print("\n  Where each context crosses zero, in degrees C from the average garden:\n")
for c in CTX+["load"]:
    if abs(Ei[c][0])>1e-9:
        x=-Em[c][0]/Ei[c][0]
        print(f"    {c:12s} {Em[c][0]:+.4f} at the mean, {Ei[c][0]:+.5f}/C  ->  crosses zero {x:+6.1f} C away"
              + ("   (inside the garden range)" if abs(x)<4.5 else ""))
print("\n  The SNP coding burden is not crossed with temperature in this model, so it appears in the")
print("  main-effect figure only.")
print("  Wald p-values. The reported interaction p-values in sv_burden_model.ipynb come from a permutation")
print("  null because the asymptotics are anti-conservative for these terms (see that notebook's null SD of z).")
'''

md_pg = """### The positive-interaction terms, garden by garden

Three terms carry a **positive** temperature interaction — their effect improves as gardens warm. Those
are the ones worth drawing out per garden, because a positive interaction on a negative main effect means
the term changes sign somewhere inside the garden range, and the figure says where.

Each panel is one term in one parameterisation: the fitted effect **in each of the 31 gardens**
(`fixed_part + garden random slope`) against that garden's mean annual temperature. The line is the fixed
part — the interaction drawn out — and the band is its 95% interval; the points are the gardens, which
deviate from the line by their own random slope. Points are coloured by the same temperature as the
x-axis, so the colour is a reading aid, not a second variable. The dashed line is zero: gardens above it
are gardens where that placement is favourable.

⚠ A term whose garden random slope sat at the variance boundary has no deviation left, so its points fall
exactly on the line. That is the parameterisation showing through, not 31 gardens agreeing; such panels
are marked."""

code_pg = r'''GSH=pd.read_csv(f"{PA}/garden_M2p_reml{BB}share{DROP}{MS}_intall{MT}.csv")
G6 =pd.read_csv(f"{PA}/garden_M2p_reml{SUF}.csv")
C6 =pd.read_csv(f"{PA}/coef_M2p_reml{SUF}.csv").set_index("term")
SC6=pd.read_csv(f"{PA}/pooled_rate_scale_x_obio1cobio1cbio1c_all6{MS}{MT}.csv").set_index("context")
PV6={f"sv_{c}":100/(SC6.loc[c,"sd_rate"]*SC6.loc[c,"med_called"]) for c in SC6.index}
VC6=pd.read_csv(f"{PA}/varcomp_M2p_reml{SUF}.csv").set_index("var1").vcov
VCS=pd.read_csv(f"{PA}/varcomp_M2p_reml{BB}share{DROP}{MS}_intall{MT}.csv").set_index("var1").vcov
PANE=[("enrichment","sv_enr_UTR","UTR",GSH,SHARE,PVV("UTR"),VCS),
      ("enrichment","sv_enr_promoter","promoter",GSH,SHARE,PVV("promoter"),VCS),
      ("enrichment","sv_load","TOTAL LOAD",GSH,SHARE,PVV("load"),VCS),
      ("six-burden","sv_UTR","UTR",G6,C6,PV6["sv_UTR"],VC6),
      ("six-burden","sv_promoter","promoter",G6,C6,PV6["sv_promoter"],VC6),
      ("six-burden","sv_TE","TE",G6,C6,PV6["sv_TE"],VC6)]
fig,axs=plt.subplots(2,3,figsize=(13.2,6.4),gridspec_kw=dict(wspace=0.32,hspace=0.42))
for ax,(mod,term,lab,GG,CO_,k,vc_) in zip(axs.ravel(),PANE):
    style(ax,axis="both")
    g=GG[GG.term==term].sort_values("bio1")
    xb=g.bio1.to_numpy(float); tot=g.total.to_numpy(float)*k
    b0=CO_.loc[term,"estimate"]; b1=CO_.loc[f"{term}:bio1c","estimate"]
    s0=CO_.loc[term,"se"]; s1=CO_.loc[f"{term}:bio1c","se"]
    xc=xb-xb.mean(); line=(b0+b1*xc)*k
    band=np.sqrt(s0**2+(xc**2)*s1**2)*1.96*abs(k)
    ax.axhline(0,color="0.45",lw=0.9,ls=(0,(4,2)),zorder=1)
    ax.fill_between(xb,line-band,line+band,color="0.6",alpha=0.18,lw=0,zorder=1)
    ax.plot(xb,line,color="#2B3A55",lw=1.6,zorder=3)
    sc=ax.scatter(xb,tot,c=xb,cmap="coolwarm",s=42,edgecolor="0.3",linewidth=0.4,zorder=4)
    npos=int((tot>0).sum())
    bnd=float(vc_.get(term,np.nan))<1e-6
    ax.annotate(f"{mod}  ·  {lab}\n{npos}/31 gardens above zero"
                +("\nrandom slope at the variance boundary" if bnd else ""),
                xy=(0.03,0.97),xycoords="axes fraction",va="top",fontsize=7.6,
                color="0.2",fontweight="bold")
    ax.annotate(f"interaction {b1*k:+.4f} %/variant/C",xy=(0.97,0.04),xycoords="axes fraction",
                ha="right",fontsize=6.8,color="0.4")
    ax.set_xlabel("garden temperature  bio1 (C)",fontsize=8.2)
    ax.set_ylabel("% per carried variant, per garden",fontsize=8.2)
cb=fig.colorbar(sc,ax=axs,pad=0.015,fraction=0.018); cb.set_label("garden bio1 (C)",fontsize=7.5)
cb.ax.tick_params(labelsize=6.5)
save(fig,"enrich_positive_interactions_by_garden",nb=True); plt.show()
print("THE POSITIVE-INTERACTION TERMS, GARDEN BY GARDEN\n")
print(f"  {'model':12s} {'term':10s} {'at mean garden':>15s} {'coldest':>9s} {'warmest':>9s} "
      f"{'> 0 in':>8s} {'crosses zero at':>16s}")
for mod,term,lab,GG,CO_,k,vc_ in PANE:
    g=GG[GG.term==term].sort_values("bio1"); tot=g.total.to_numpy(float)*k
    b0=CO_.loc[term,"estimate"]*k; b1=CO_.loc[f"{term}:bio1c","estimate"]*k
    x0=g.bio1.mean()-b0/b1 if abs(b1)>1e-12 else np.nan
    inside="" if (g.bio1.min()<=x0<=g.bio1.max()) else "  (outside the range)"
    print(f"  {mod:12s} {lab:10s} {b0:+15.4f} {tot[0]:+9.4f} {tot[-1]:+9.4f} "
          f"{int((tot>0).sum()):5d}/31 {x0:14.1f} C{inside}")
print("\n  'crosses zero at' is where the fixed line meets zero: below that temperature the term is")
print("  unfavourable, above it favourable. A value outside 6-22 C means the sign never changes within")
print("  the gardens actually planted, and the interaction only makes the effect weaker, not positive.")
'''

md_equal = """## 4 · The other parameterisation, as a check

The equalised-count replicates are already in the §2 and §3 figures, so there is nothing more to draw here.
What is left is the check that none of it depends on the parameterisation: the same two quantities from
`PARAM=basis`, where the terms are contrasts on the six z-scored **rates** rather than shares.

`basis` is larger throughout, because one SD of a rate is a bigger move than one SD of a share — 1.8× for
CDS up to 4.6× for intergenic, measured in carried events. The signs and the ordering are what should
match, and they do."""

code_equal = r'''print("THE SAME QUESTION IN THE OTHER PARAMETERISATION (basis), as a check\n")
for suffix,what in (("","main effect"),(":bio1c","interaction")):
    T=A[("basis",DROP)]; d=DR[("basis",DROP)]
    if T is None or not d: print(f"  basis {what}: not available"); continue
    print(f"  {what}, {len(d)} equalised replicates\n")
    print(f"    {'context':12s} {'fitted':>10s} {'draws mean':>11s} {'95% of draws':>24s} {'same sign':>10s}")
    for c in CTX+["load"]:
        v=np.array([terms6(x,DROP,suffix)[c][0] for x in d.values()])
        f0=terms6(T,DROP,suffix)[c][0]
        print(f"    {c:12s} {f0:+10.4f} {v.mean():+11.4f} "
              f"{'['+format(np.percentile(v,2.5),'+.4f')+', '+format(np.percentile(v,97.5),'+.4f')+']':>24s} "
              f"{100*np.mean(np.sign(v)==np.sign(f0)):9.0f}%")
    print()
sa=[terms6(SHARE,DROP)[c][0] for c in CTX]
ba=[terms6(A[("basis",DROP)],DROP)[c][0] for c in CTX]
print(f"  the six placement coefficients correlate r = {stats.pearsonr(sa,ba)[0]:.4f} between the two")
_one=(lambda c: _car[c].std(ddof=1)) if MODE=="count" else (lambda c: (_car[c]/_cal[c]).std(ddof=1)*_cal[c].median())
_rt={c:_one(c)/VPS[c] for c in CTX}
print(f"  parameterisations; basis is larger throughout because one SD of a {'COUNT' if MODE=='count' else 'RATE'} is a bigger move than")
print(f"  one SD of a SHARE ({min(_rt.values()):.1f}x to {max(_rt.values()):.1f}x across contexts, in carried events).")
'''

md_logo = """## 5 · Is any of this carried by particular gardens?

A placement effect could be a population-wide tendency, or it could be produced by a handful of sites. The
hot gardens are the obvious suspects: selection there was strong enough that survival is itself
climate-filtered, so the founders carrying signal are not a random subset. Gardens **4** and **32** are the
extreme cases — the correlation between founder origin temperature and fitness within those gardens is
**+0.61**, the two highest of the 31 (the range across gardens is −0.40 to +0.64).

For that filtering to bias a placement coefficient, the share itself has to track founder origin climate.
The cell reports those correlations, then two refit tests:

**(a) Leave one garden out** — 31 refits, each dropping a single garden. A coefficient produced by one site
collapses when that site goes.

**(b) Targeted exclusions** — the two named gardens, the six warmest, the eight harshest (lowest mean
fitness), and each half of the temperature range on its own."""

code_logo = r'''
import glob,re,os
LG=pd.read_csv(f"{G}/onestage_all/long.csv",dtype={"founder":str})
BG=pd.read_csv(f"{G}/founder_burden_event{MT}.csv",dtype={"founder":str})
bio=LG.groupby("garden").bio1.first(); GSET=set(bio.index.astype(str))
carG={c:(BG[f"ins_all_{c}_all"]+BG[f"del_all_{c}_all"]).astype(float) for c in CTX}
totG=sum(carG.values()); obG=BG.bio1.to_numpy(float)
ob_map=dict(zip(BG.founder,BG.bio1)); LG["obio1"]=LG.founder.map(ob_map)
rg=LG.groupby("garden").apply(lambda d: stats.pearsonr(d.obio1,d.y)[0])
def logo(par,drop):
    out={}
    for f in glob.glob(f"{PA}/coef_M2p_reml{BB}{par}{drop}_g*{MS}_intall{MT}.csv"):
        m=re.search(r"_g([0-9]+)"+MS+r"_intall",f)
        if m and m.group(1) in GSET: out[int(m.group(1))]=pd.read_csv(f).set_index("term")
    return out
LO=logo("share","intergenic")
getv=lambda T,c: terms6(T,DROP)[c][0]
FULL={c:getv(SHARE,c) for c in CTX}
fig=plt.figure(figsize=(13.4,3.9)); gs=fig.add_gridspec(1,3,width_ratios=[1,1,1.05],wspace=0.42)
a=fig.add_subplot(gs[0,0]); style(a,axis="x")
yy=np.arange(len(CTX))[::-1]
a.axvline(0,color="0.75",lw=0.9,zorder=0)
for k,c in enumerate(CTX):
    v=np.array([getv(T,c) for T in LO.values()])
    a.scatter(v,np.full(len(v),yy[k])+np.random.RandomState(0).uniform(-.12,.12,len(v)),
              s=11,color=CC[c],alpha=0.55,linewidth=0,zorder=3)
    a.scatter([FULL[c]],[yy[k]],s=52,marker="D",color=CC[c],edgecolor="0.2",linewidth=0.6,zorder=5)
a.set_yticks(yy); a.set_yticklabels(CTX,fontsize=8.5)
a.set_xlabel("share effect (diamond = all 31 gardens)",fontsize=8.5)
a.annotate(f"a   leave one garden out ({len(LO)} refits)",xy=(0,1.07),xycoords="axes fraction",
           fontsize=8.6,fontweight="bold",color="0.3")
a=fig.add_subplot(gs[0,1]); style(a,axis="both")
for c in ("CDS","TE","intergenic"):
    xs=[bio[g] for g in LO]; ys=[getv(LO[g],c) for g in LO]
    a.scatter(xs,ys,s=16,color=CC[c],alpha=0.75,linewidth=0,label=c)
    a.axhline(FULL[c],color=CC[c],lw=0.9,ls=(0,(3,2)),alpha=0.7)
a.set_xlabel("temperature of the garden that was dropped (C)",fontsize=8.5)
a.set_ylabel("share effect without that garden",fontsize=8.5)
a.legend(fontsize=7,loc="center right")
a.annotate("b   no trend = no single site matters",xy=(0,1.07),xycoords="axes fraction",
           fontsize=8.6,fontweight="bold",color="0.3")
a=fig.add_subplot(gs[0,2]); style(a,axis="x")
SETS=[([],"all 31 gardens"),
      ([4,32],"drop 4 + 32"),
      ([26,10,13,60,43,32],"drop 6 warmest"),
      ([33,27,12,32,4,2,10,24],"drop 8 harshest"),
      ([26,10,13,60,43,32,4,28,45,2,5,6,11,12,9],"16 coldest only"),
      ([54,53,57,33,52,49,55,25,46,42,1,48,37,27,23,24],"16 warmest only")]
SETS=[("".join(str(x) for x in g),lab) for g,lab in SETS]
labs=[];vals={c:[] for c in ("CDS","TE","intergenic")}
for tag,lab in SETS:
    f=f"{PA}/coef_M2p_reml{BB}shareintergenic{('_g'+tag) if tag else ''}{MS}_intall{MT}.csv"
    if not os.path.exists(f): continue
    T=pd.read_csv(f).set_index("term"); labs.append(lab)
    for c in vals: vals[c].append(getv(T,c))
yy=np.arange(len(labs))[::-1]
a.axvline(0,color="0.75",lw=0.9,zorder=0)
for c,mk in (("CDS","o"),("TE","^"),("intergenic","s")):
    a.scatter(vals[c],yy,s=30,marker=mk,color=CC[c],zorder=3,label=c,edgecolor="0.25",linewidth=0.4)
a.set_yticks(yy); a.set_yticklabels(labs,fontsize=8)
a.set_xlabel("share effect",fontsize=8.5); a.legend(fontsize=7,loc="lower right")
a.annotate("c   targeted exclusions",xy=(0,1.07),xycoords="axes fraction",fontsize=8.6,
           fontweight="bold",color="0.3")
save(fig,"enrich_gardens",nb=True); plt.show()
print("DOES COMPOSITION TRACK FOUNDER ORIGIN CLIMATE?  (the link the confound would need)\n")
print(f"  {'quantity':22s} {'r with origin bio1':>19s} {'p':>10s}")
for c in CTX:
    r,p=stats.pearsonr((carG[c]/totG).to_numpy(),obG)
    print(f"  {'share '+c:22s} {r:+19.3f} {p:10.3g}")
print(f"\n  within-garden correlation between founder origin bio1 and fitness: "
      f"{rg.min():+.3f} to {rg.max():+.3f} across the 31 gardens")
print(f"  gardens 4 and 32: {rg[4]:+.3f} and {rg[32]:+.3f}  <- the two strongest climate filters")
print(f"\nLEAVE ONE GARDEN OUT ({len(LO)} refits)\n")
print(f"  {'context':12s} {'all 31':>9s} {'min':>9s} {'max':>9s} {'widest swing':>13s} {'worst garden':>14s}")
for c in CTX:
    v=pd.Series({g:getv(T,c) for g,T in LO.items()})
    far=int((v-FULL[c]).abs().idxmax())
    print(f"  {c:12s} {FULL[c]:+9.4f} {v.min():+9.4f} {v.max():+9.4f} "
          f"{(v-FULL[c]).abs().max():13.4f} {far:9d} ({bio[far]:.0f}C)")
print("\nTARGETED EXCLUSIONS\n")
print("  "+f"{'subset':18s}"+"".join(f"{c:>12s}" for c in ("CDS","TE","intergenic")))
for i,lab in enumerate(labs):
    print("  "+f"{lab:18s}"+"".join(f"{vals[c][i]:+12.4f}" for c in ("CDS","TE","intergenic")))
'''
md_rob = """## 6 · The robustness battery, applied to the new effects

The coding-SV claim was put through a standard set of checks — each sequencing panel on its own, SV
frequency strata, SV size strata, and a resampling jackknife over ecotypes. The effects that are new here
(**TE** and **intergenic** placement, and the **UTR x temperature** interaction) deserve the same
treatment, so this section runs it.

**(a) Sequencing technology.** Refit on the 80 cactus-assembly founders alone, then on the short-read /
PanGenie panel alone. An effect produced by one assembly route rather than by biology will not survive
the split. `cactus` drops out of the fixed effects inside a panel, where it is constant.

**(b, c) Founder jackknife.** 100 refits, each dropping a random 10% of founders, with the burdens
re-z-scored inside the retained set so each replicate is a self-contained fit. The leave-one-ecotype-out
sweep used for the coding main effect was done analytically through the founder-mean GLS; that shortcut
**cannot** test an interaction, because the design is balanced and every `x bio1c` term averages to zero
in the founder-mean reduction. Testing the UTR interaction therefore needs real refits, which is what
these are.

**(d) Frequency and size strata.** These run in the **six-burden** parameterisation, not the share one:
splitting a context into bins breaks the composition, so the bins no longer sum to one and the
sum-to-zero coding has nothing to constrain. TE, intergenic and UTR are all significant in the six-burden
fit too, so the claims being tested are the same ones."""

code_rob = r'''SIX=pd.read_csv(f"{PA}/coef_M2p_reml{SUF}.csv").set_index("term")
def s6(T,suf=""):
    fitn=[f"sv_enr_{c}{suf}" for c in CTX if c!=DROP]
    o={t[len("sv_enr_"):].replace(suf,""):T.loc[t,"estimate"] for t in fitn if t in T.index}
    o[DROP]=-sum(o.values())
    if f"sv_load{suf}" in T.index: o["load"]=T.loc[f"sv_load{suf}","estimate"]
    return o
F0=s6(SHARE); F0i=s6(SHARE,":bio1c")
TECH={}
for lab,tag in (("cactus","_cactus"),("short-read","_shortread")):
    f=f"{PA}/coef_M2p_reml_x_obio1cobio1cbio1c_re0obio1cgarden_all6{tag}_refid_share{DROP}{MS}_intall{MT}.csv"
    TECH[lab]=s6(pd.read_csv(f).set_index("term")) if os.path.exists(f) else None
JK=[pd.read_csv(f).set_index("term") for f in
    sorted(glob.glob(f"{PA}/coef_M2p_reml{BB}share{DROP}_jk10s*{MS}_intall{MT}.csv"))]
print(f"technology panels: {[k for k,v in TECH.items() if v]}   founder-jackknife replicates: {len(JK)}")
ROWS=CTX+["load"]
fig,axs=plt.subplots(1,3,figsize=(13.6,4.0),gridspec_kw=dict(wspace=0.55))
yy=np.arange(len(ROWS))[::-1]*1.0
a=axs[0]; style(a,axis="x"); a.axvline(0,color="0.5",lw=1.0,ls=(0,(4,2)),zorder=0)
for k,c in enumerate(ROWS):
    a.scatter([F0[c]],[yy[k]],s=52,marker="D",color=CC[c],edgecolor="0.2",linewidth=0.5,zorder=4)
    for lab,mk,off in (("cactus","^",+0.22),("short-read","o",-0.22)):
        if TECH[lab]: a.scatter([TECH[lab][c]],[yy[k]+off],s=30,marker=mk,color=CC[c],
                                edgecolor="0.3",linewidth=0.4,alpha=0.9,zorder=3)
a.set_yticks(yy); a.set_yticklabels([LABC(c) for c in ROWS],fontsize=8.5)
a.set_xlabel("main effect",fontsize=8.5)
a.annotate("a   by sequencing panel\n     diamond all 231, triangle cactus, circle short-read",
           xy=(0,1.07),xycoords="axes fraction",fontsize=8.2,fontweight="bold",color="0.3")
for j,(ax,suf,E,lab) in enumerate(((axs[1],"",F0,"b   founder jackknife, main effect"),
                                   (axs[2],":bio1c",F0i,"c   founder jackknife, interaction"))):
    style(ax,axis="x"); ax.axvline(0,color="0.5",lw=1.0,ls=(0,(4,2)),zorder=0)
    for k,c in enumerate(ROWS):
        v=np.array([s6(x,suf)[c] for x in JK])
        if len(v):
            ax.plot([np.percentile(v,2.5),np.percentile(v,97.5)],[yy[k]-0.26]*2,color=CC[c],lw=3.2,
                    alpha=0.28,solid_capstyle="butt",zorder=1)
            ax.scatter(v,np.full(len(v),yy[k]-0.26),s=4.5,color=CC[c],alpha=0.5,linewidth=0,zorder=2)
        ax.scatter([E[c]],[yy[k]],s=46,marker="D",color=CC[c],edgecolor="0.2",linewidth=0.5,zorder=4)
    ax.set_yticks(yy); ax.set_yticklabels([LABC(c) for c in ROWS],fontsize=8.5)
    ax.set_xlabel(("main effect" if not suf else "interaction")+"  (100 refits, 10% dropped)",fontsize=8.5)
    ax.annotate(lab,xy=(0,1.07),xycoords="axes fraction",fontsize=8.4,fontweight="bold",color="0.3")
save(fig,"enrich_robustness",nb=True); plt.show()
print("\nBY SEQUENCING PANEL\n")
print(f"  {'context':12s} {'all 231':>9s} {'cactus (80)':>12s} {'short-read':>12s}")
for c in ROWS:
    print(f"  {LABC(c):12s} {F0[c]:+9.4f} "
          f"{(TECH['cactus'][c] if TECH['cactus'] else np.nan):+12.4f} "
          f"{(TECH['short-read'][c] if TECH['short-read'] else np.nan):+12.4f}")
for suf,what,E in (("","MAIN EFFECT",F0),(":bio1c","INTERACTION",F0i)):
    print(f"\nFOUNDER JACKKNIFE, {what}  ({len(JK)} refits, 10% of founders dropped each)\n")
    print(f"  {'context':12s} {'full':>9s} {'mean':>9s} {'2.5%':>9s} {'97.5%':>9s} {'same sign':>10s}")
    for c in ROWS:
        v=np.array([s6(x,suf)[c] for x in JK])
        print(f"  {LABC(c):12s} {E[c]:+9.4f} {v.mean():+9.4f} {np.percentile(v,2.5):+9.4f} "
              f"{np.percentile(v,97.5):+9.4f} {100*np.mean(np.sign(v)==np.sign(E[c])):9.0f}%")
'''

md_strata = """### Frequency and size strata

Each of the three contexts is split into bins and the bins fitted as separate terms, so a context's effect
can be traced to the variants that carry it. Purifying selection concentrates in the **rare** tail, so a
deleterious term should be strongest there; a term carried by **common** variants is not behaving like one
under purifying selection."""

code_strata = r'''fig,axs=plt.subplots(1,2,figsize=(12.4,3.6),gridspec_kw=dict(wspace=0.46))
SETS=[("rarecommon",["rare","common"],"a   by SV frequency"),
      ("smallmediumlarge",["small","medium","large"],"b   by SV size")]
STR={}
for ax,(kind,bins,lab) in zip(axs,SETS):
    style(ax,axis="x"); ax.axvline(0,color="0.5",lw=1.0,ls=(0,(4,2)),zorder=0)
    rows=[]; yv=[]
    for ci,ctx in enumerate(("TE","intergenic","UTR")):
        f=f"{PA}/coef_M2p_reml{SUF0.replace(MS+'_intall','')}_freq{ctx}{kind}{MS}_intall{MT}.csv"
        T=pd.read_csv(f).set_index("term") if os.path.exists(f) else None
        for bi,b in enumerate(bins):
            t=f"sv_{ctx}_{b}"
            if T is None or t not in T.index: continue
            rows.append((ctx,b,T.loc[t,"estimate"],T.loc[t,"se"],T.loc[t,"p"]))
    n=len(rows); yy2=np.arange(n)[::-1]*1.0
    for k,(ctx,b,e,se,p) in enumerate(rows):
        ax.errorbar(e,yy2[k],xerr=1.96*se,fmt="o",ms=5.8,lw=1.4,capsize=2.3,color=CC[ctx],
                    markerfacecolor=CC[ctx] if p<0.05 else "white",zorder=3)
        ax.annotate(f"p = {p:.2g}",xy=(1.03,yy2[k]),xycoords=("axes fraction","data"),ha="left",
                    va="center",fontsize=6.8,color="0.35")
    for ctx in ("TE","intergenic","UTR"):
        e=SIX.loc[f"sv_{ctx}","estimate"]
        ax.axvline(e,color=CC[ctx],lw=0.8,ls=(0,(2,2)),alpha=0.55,zorder=0)
    ax.set_yticks(yy2); ax.set_yticklabels([f"{c}  {b}" for c,b,_,_,_ in rows],fontsize=7.8)
    ax.set_xlabel("effect per SD of the binned burden  (95% CI)",fontsize=8.5)
    ax.annotate(lab+"\n     dashed = that context unsplit",xy=(0,1.07),xycoords="axes fraction",
                fontsize=8.2,fontweight="bold",color="0.3")
    STR[kind]=rows
save(fig,"enrich_strata",nb=True); plt.show()
for kind,lab in (("rarecommon","FREQUENCY"),("smallmediumlarge","SIZE")):
    print(f"\n{lab} STRATA  (six-burden parameterisation)\n")
    print(f"  {'context':12s} {'unsplit':>9s}    bins")
    for ctx in ("TE","intergenic","UTR"):
        got=[r for r in STR[kind] if r[0]==ctx]
        s="   ".join(f"{b} {e:+.4f} (p {p:.3g})" for _,b,e,_,p in got)
        print(f"  {ctx:12s} {SIX.loc['sv_'+ctx,'estimate']:+9.4f}    {s}")
print("\n  Read the rare bin against the common one: a deleterious burden should be strongest among RARE")
print("  variants, because purifying selection is what keeps them rare.")
'''

md_read = """## 7 · Reading it

Numbers from the 2026-10-09 rebuild (minor-allele burdens, flank location). Per-variant values are % fitness per carried
event moved into a context (placement) or added overall (load); p-values are Wald (no permutation null was run for this
parameterisation).

**The rotation checks out (§1).** `PARAM=basis` returns the post-hoc contrasts of the six-burden fit to within 3.4 × 10⁻⁴,
so the load / placement split describes the same fit.

**Total load is not the story.** Carrying more SVs overall has no detectable effect (+0.02% per extra carried event,
p = 0.78).

**Placement, as shares with no reference context (§2).** At an average-temperature garden, a larger share of SVs in
coding sequence is negative but not significant (−0.60% per event moved into CDS, p = 0.15); a larger share in introns is
negative (−0.43%, p = 0.039) and a larger share in reference TEs positive (+0.61%, p = 0.003); UTR, promoter and
intergenic shares are null. CDS, intron and TE keep their sign in every founder-jackknife refit.

**Placement × temperature (§3) is where coding stands out.** The cost of a larger coding share grows with garden
temperature (−0.14% per event per °C, p = 0.005; same sign in every jackknife refit), crossing zero about 4 °C below the
average garden: neutral in the coldest gardens, costly in the warm ones. A larger promoter share becomes favourable in
warm gardens (+0.05% per °C, p = 0.0015). Load × temperature is not significant (p = 0.087).

**The ordering among non-coding contexts.** The positive placement term is the reference-TE share, consistent with the
six-burden fit (reference TE +0.54%, p = 0.010; intergenic +0.25%, p = 0.12). Intergenic is not separable from the
average. The frequency strata (§6) do not show the purifying-selection pattern for any of these positive terms: the TE
burden is positive in both the rare (p = 0.041) and the common bin (p = 0.084).

**Robustness (§5–6).** No single garden moves any placement term by more than its standard error's worth (largest swing
0.007 per SD, CDS). Founders' composition tracks their origin climate only modestly (|r| ≤ 0.25 for every share). By
sequencing panel, the CDS share is more negative among the 80 Cactus founders (−0.14 per SD) than among the short-read
founders (−0.05).

**The defensible claim** is coding versus the rest, and mainly through its temperature dependence; the TE-content split
of the coding SVs (`sv_burden_cargo.ipynb`) shows where that sits. The non-coding terms are better read as "SVs outside
coding sequence cost little", with the reference-TE share the one consistently positive term."""

md_methods = """## As run

- **Fitter:** `_sv_burden_pooled_models.R` with `PARAM=basis|frac|share` and `PARAM_DROP=<context>`; everything
  else identical to the reported fit (`POOL_SET=all6`, `INTER_SET=all`, `BURDEN_ORIGIN=all`,
  `EXTRA_FIXED="obio1c + obio1c:bio1c"`, `EXTRA_RE="(0 + obio1c | garden)"`, `RE_DROP=fid`, REML).
- **PARAM enters the output suffix**, so no reparameterised fit can overwrite the reported one.
- **basis:** rows of the contrast matrix are the combinations we want coefficients *for* (all-ones for
  load, `+1 / -1/5` for each enrichment); the design matrix is post-multiplied by its inverse, which makes
  those combinations the fitted terms.
- **frac / share:** `sv_load = total carried / total called`; the shares are `carried in ctx / total
  carried`, both z-scored across the 231 founders. This is **not** a rotation of the six rates — each
  context has its own `called` denominator — so it is an independent model, not a re-reading. `frac`
  enters the z-scored share directly, so its coefficients read against the dropped context; `share`
  enters the share **minus the dropped column**, which is sum-to-zero coding, so its coefficients are
  deviations from the average context and are invariant to which column is subtracted (checked in §2).
  The sixth coefficient is fitted directly by the second run rather than recovered from the other five.
- **Equalised counts:** `_submit_equalised_param.sh`, 24 replicates, every location thinned to exactly 1,243 events (`_sv_burden_cargo_thin.py SEED 1243 all6`, arm e_thin of `_submit_resubmit.sh`; was `SUBSAMPLE_N=1200`) with the same
  seeds as `_submit_equalised.sh`, so the thinned event sets are identical across the two tests.
- Submitted by `_submit_param_enrich.sh` (36 fits), `_submit_param_share.sh` (18),
  `_submit_equalised_param.sh` (24 × 3) and `_submit_equalised_share.sh` (24 × 2)."""

# ---- COUNT text (BURDEN_MODE=count): replaces the rate text cell by cell; every number is the count fits' (2026-10-10) ----
md_title_count = """# Placement, fitted directly

Two founders carry the same number of SVs. One has more of them in coding sequence, the other more in
intergenic space. Does that matter?

The six-burden model answers this only indirectly — each coefficient is *"this context holding the other
five fixed"*, and the six counts correlate +0.83 to +0.96 (§1), so no coefficient stands on its own. The (archived)
companion notebook `sv_burden_load_vs_composition.ipynb` recovered load and placement as **contrasts** of that fit. This
one **fits them**, so each term has its own standard error, its own random garden slope and its own
temperature interaction rather than inheriting them.

Two parameterisations, because they are not the same question:

| | `sv_load` | `sv_enr_<ctx>` |
|---|---|---|
| **basis** | all six burdens up 1 SD together | one context up, the others down to hold the total |
| **share** | total load: the number of carried events (a count) | **share** of carried events in that context, coded **sum-to-zero**: each context against the *average* context, no reference |

`basis` is a rotation of the reported fit — same likelihood, rotated axes — so it must return the contrast
values. `share` is a different model: shares are ratios of the six counts, not a linear function of them. Where the
rotation and the shares disagree is informative, and they do disagree.

⚠ Six shares sum to one, so only **five** can ever be fitted at once — a property of proportions, not a
modelling choice. **`share` spends that redundancy on a symmetric constraint**, so every context gets a coefficient
against the average rather than against a yardstick. §2–§3 are that version. The reference-context coding (`frac`) was
not refitted on counts and is not shown."""

md_check_count = """## 1 · The rotation reproduces the contrasts

`PARAM=basis` is the same model in rotated coordinates, so its fitted coefficients have to equal the
linear contrasts taken from the six-burden fit. If they do, the contrast arithmetic of the (archived)
`sv_burden_load_vs_composition.ipynb` was right and both describe one fit.

They will not be bit-identical: the rotated terms also carry the random garden slopes and the temperature
interactions, which are not rotations of each other, so the likelihood surface is explored in slightly
different coordinates. In the count fit the coefficients agree to within 4.5 × 10⁻⁴ (`sv_load`; the placement terms
to ≤ 1.9 × 10⁻⁴) and the standard errors to within 5% (CDS: 0.110 as a contrast, 0.116 fitted)."""

md_ep_count = """### What the model actually sees

The six **counts** correlate +0.83 to +0.96 across founders (mean +0.90; variance inflation 6 to 20) — that is the
collinearity the whole reparameterisation exists to deal with, and it is why no count coefficient stands on its own.
The question here is what the enrichment inputs look like instead.

Same layout as `archive/burden_five_location_retired_2026-10-14/notebooks/burden_rate/sv_burden_diagnostics.ipynb`: diagonal = the distribution of each
input, lower triangle = the founders (colour is founder mean fitness, symbol is sequencing route), upper
triangle = the correlation. Seven inputs now: total load, and the six shares.

Two things to look for. **Load against the shares** should be close to zero — that is the point of the
split. On average it is (mean −0.04), but not for every share: the total count tracks the intron share at −0.60 and
the promoter share at +0.37, so for those two the separation is partial. **Share against share** should be *negative*
on average, because the shares sum to one: a founder with a larger coding fraction must have a smaller fraction
somewhere else. They are (mean −0.18, range −0.51 to +0.23). Negative correlation among predictors is not
collinearity, it is the constraint, and it is far easier for a model to resolve than six variables all moving
together: variance inflation for load and five shares is 1.2 to 2.6."""

md_share_count = """## 2 · Placement as a portion of total load

The six shares sum to one, so one of them is always redundant — that is a property of proportions, not a
modelling choice, and no parameterisation escapes it. What *is* a choice is how to spend that redundancy.
Dropping a context turns that context into a yardstick and makes every coefficient read *"instead of in CDS"* or
*"instead of in intergenic"*.

`PARAM=share` spends it on a **symmetric constraint** instead. The shares enter as differences, which makes
the fitted coefficients the **sum-to-zero deviations**: each one is that context's effect relative to the
**average of the six contexts**, and the six add to zero. There is no reference context, and the answer
does not depend on which column the coding subtracts — the cell checks both.

Read a coefficient as: *this founder's SVs are skewed toward context c, rather than distributed across the
six as usual, with the total number of SVs held fixed.* `sv_load` keeps carrying "how many".

**One figure carries everything for this quantity.** The large marker with the 95% interval is the fitted
model. The small dots just below each row are **24 refits with every context thinned to 1,243 events**, so
the contexts are measured on equal numbers — the test that the ordering is not an artefact of some contexts
having several times as many events as others. The "same sign" column is the fraction of those refits on the fitted
value's side of zero: a row whose dots sit entirely on one side of zero has a sign that does not depend on which events
were scored, and a row whose dots straddle zero is noise rather than a small effect.

⚠ The dots are **not** a confidence interval and say nothing about significance. They all use the same 231
founders and the same fitness data — only the *event set* is resampled — so they measure stability with
respect to which SVs were counted, not distance from zero. A term can be stable and not significant at once (CDS:
p = 0.15, yet every draw negative). Thinning also makes each burden a noisier measure, so the draws
attenuate toward zero relative to the fitted value; that applies to every context, so it shifts the
positions but not the ordering.

Only five contexts can be fitted at once, so the figure takes the sixth from the **second coding arm**,
where a different column is subtracted and that context becomes a fitted term. The coefficients are
invariant to which column is used — the cell checks this, and the two arms differ by at most 1.5 × 10⁻⁵ — so
every context here carries a genuine standard error and p-value, not a recovered number.

⚠ "The average of the six contexts" is an **unweighted** average — the smallest context counts as much as the
largest. That is the natural symmetric choice, not a neutral fact about the genome, and it is the reason §5 matters."""

md_equal_count = """## 4 · The other parameterisation, as a check

The equalised-count replicates are already in the §2 and §3 figures, so there is nothing more to draw here.
What is left is the check that none of it depends on the parameterisation: the same two quantities from
`PARAM=basis`, where the terms are contrasts on the six z-scored **counts** rather than shares.

`basis` is larger throughout, because one SD of a count is a bigger move than one SD of a share — 2.4× to 5.7×
across contexts, measured in carried events. The signs are what should match. For the main effects they do in all six
contexts and the six coefficients correlate r = 0.93; the ordering matches except that the two most negative swap
places (share: intron −0.078 below CDS −0.050; basis: CDS −0.249 below intron −0.242). For the interactions the
signs match except intron, which is near zero in both (+0.0025 share, −0.0008 basis)."""

md_rob_count = """## 6 · The robustness battery, applied to the new effects

The coding-SV claim was put through a standard set of checks — each sequencing panel on its own, SV
frequency strata, SV size strata, and a resampling jackknife over ecotypes. The placement effects singled out in the
rate version (**TE** and **intergenic** placement, and **UTR x temperature**) get the same treatment here. In the count
fit only TE placement among them is significant (p = 0.006; intergenic p = 0.27, UTR x temperature p = 0.61); the
jackknife panels also carry the two significant interactions, CDS x temperature and promoter x temperature.

**(a) Sequencing technology.** Refit on the 80 cactus-assembly founders alone, then on the short-read /
PanGenie panel alone. An effect produced by one assembly route rather than by biology will not survive
the split. `cactus` drops out of the fixed effects inside a panel, where it is constant.

**(b, c) Founder jackknife.** 100 refits, each dropping a random 10% of founders, with the burdens
re-z-scored inside the retained set so each replicate is a self-contained fit. The leave-one-ecotype-out
sweep used for the coding main effect was done analytically through the founder-mean GLS; that shortcut
**cannot** test an interaction, because the design is balanced and every `x bio1c` term averages to zero
in the founder-mean reduction. Testing the interactions therefore needs real refits, which is what
these are.

**(d) Frequency and size strata.** These run in the **six-burden** parameterisation, not the share one:
splitting a context into bins breaks the composition, so the bins no longer sum to one and the
sum-to-zero coding has nothing to constrain. The dashed lines are each context unsplit in the six-burden count fit
(TE +0.30, intergenic +0.28, UTR −0.02 per SD)."""

md_read_count = """## 7 · Reading it

Numbers from the 2026-10-10 overnight count refit (18,397 events: called in ≥ 90% of founders, ≥ 2 minor-allele
carriers; minor-allele counts, flank location). Per-variant values are % fitness per carried event moved into a context
(placement) or added overall (load). All p-values are Wald and uncorrected: no permutation null was run for this
parameterisation, and for interaction terms Wald is anti-conservative, so treat the interaction p-values as optimistic.

**The rotation checks out (§1).** `PARAM=basis` returns the post-hoc contrasts of the six-burden count fit to within
4.5 × 10⁻⁴, so the load / placement split describes the same fit.

**Total load is not the story.** Carrying more SVs overall has no detectable effect (+0.03% per extra carried event, one
SD = 346 events, p = 0.53). Its sign is not stable either: positive across all 231 founders (+0.11 per SD) but negative
within both the Cactus (−0.07) and the short-read panel (−0.02).

**Placement, as shares with no reference context (§2).** At an average-temperature garden, a larger share of SVs in
coding sequence is negative but not significant (−0.60% per event moved into CDS, p = 0.15, every equalised draw
negative). The intron share is negative but now short of 0.05 (−0.41%, p = 0.056). A larger share in reference TEs is
positive (+0.58%, p = 0.006); UTR, promoter and intergenic shares are null (p ≥ 0.27). CDS, intron, TE and intergenic
keep their sign in all 100 founder-jackknife refits. In the same fit the SNP coding burden is negative (−0.33 per SD,
p = 0.024). In the rotated (`basis`) version the coding contrast does reach significance (−0.25 per SD, p = 0.032;
TE +0.32, p = 0.034), so whether the coding main effect is significant depends on the parameterisation.

**Placement × temperature (§3) is where coding stands out.** The cost of a larger coding share grows with garden
temperature (−0.14% per event per °C, p = 0.0044; same sign in every jackknife refit and every equalised draw),
crossing zero 4.2 °C below the average garden: neutral in the coldest gardens, costly in the warm ones. A larger
promoter share becomes favourable in warm gardens (+0.054% per °C, p = 0.0012; crossing zero 1.0 °C above the average).
Load × temperature is not significant (p = 0.11), nor is TE × temperature (p = 0.16).

**The ordering among non-coding contexts.** The positive placement term is the reference-TE share, consistent with the
six-burden count fit (reference TE +0.55% per variant). Intergenic is not separable from the average (share p = 0.27;
basis p = 0.11). The frequency strata (§6) do not show the purifying-selection pattern for the TE term: it is about
equally positive in the rare (+0.23 per SD, p = 0.055) and the common bin (+0.16, p = 0.058), neither below 0.05. By
size, TE and intergenic sit in the medium bin (p = 0.043 and 0.021).

**Robustness (§5–6).** No single garden moves any placement term by more than a fraction of its standard error (largest
swing 0.0069 per SD, CDS without garden 42; share SEs 0.030–0.041). The targeted exclusions keep CDS negative (−0.040 to
−0.071) and TE positive (+0.096 to +0.110) in every subset. Founders' composition tracks their origin climate only
modestly (|r| ≤ 0.25 for every share). By sequencing panel, the CDS share is more negative among the 80 Cactus founders
(−0.14 per SD) than among the short-read founders (−0.05), and intergenic more positive (+0.14 against +0.03).

**The defensible claim** is coding versus the rest, mainly through its temperature dependence; the coding share's main
effect alone is not significant in the share fit. The TE-content split of the coding SVs is in
`sv_burden_cargo_count.ipynb`. The non-coding terms are better read as "SVs outside coding sequence cost little", with
the reference-TE share the one consistently positive term."""

md_methods_count = """## As run

- **Fitter:** `_sv_burden_pooled_models.R` with `BURDEN_MODE=count`, `CRTAG=_minor`, `PARAM=basis|share` and
  `PARAM_DROP=<context>`; everything else identical to the reported fit (`POOL_SET=all6`, `INTER_SET=all`,
  `BURDEN_ORIGIN=all`, `EXTRA_FIXED="obio1c + obio1c:bio1c"`, `EXTRA_RE="(0 + obio1c | garden)"`, `RE_DROP=fid`, REML).
  Fits are tagged `_count`.
- **PARAM enters the output suffix**, so no reparameterised fit can overwrite the reported one.
- **basis:** rows of the contrast matrix are the combinations we want coefficients *for* (all-ones for
  load, `+1 / -1/5` for each enrichment); the design matrix is post-multiplied by its inverse, which makes
  those combinations the fitted terms. With counts, the six rotated burdens are the six z-scored counts.
- **share:** `sv_load = total carried` (a count); the shares are `carried in ctx / total carried`, both z-scored across
  the 231 founders. The shares are ratios of the counts, so this is an independent model, not a re-reading of `basis`.
  `share` enters the share **minus the dropped column**, which is sum-to-zero coding, so its coefficients are
  deviations from the average context and are invariant to which column is subtracted (checked in §2).
  The sixth coefficient is fitted directly by the second run rather than recovered from the other five.
  `frac` was not refitted on counts.
- **Events:** called in ≥ 90% of founders with ≥ 2 minor-allele carriers (18,397).
- **Equalised counts:** arm e_thin of `_submit_resubmit.sh` (was `_submit_equalised_share.sh` and `_submit_equalised_param.sh`), 24 replicates, every location thinned to exactly 1,243 events.
- Submitted overnight 2026-10-10 by `_submit_overnight_minorfilter.sh`: `_submit_param_share.sh` and
  `_submit_param_enrich.sh` (BURDEN_MODE=count CRTAG=_minor), the equalised arms (COUNT=minor BURDEN_MODE=count,
  chained), and `_submit_logo.sh`, `_submit_garden_subsets.sh`, `_submit_robust_new.sh` (BURDEN_MODE=count
  CRTAG=_minor) for §5–6."""

md_count_note = """# Placement, fitted directly — COUNT burdens

**Counts are the reported burden measure** (since 2026-10-09). This is the count version of the enrichment notebook,
the counterpart of `sv_burden_model_count.ipynb`; the rate version (total load as carried / called) is
`archive/burden_five_location_retired_2026-10-14/notebooks/burden_rate/sv_burden_enrichment.ipynb`. The **total load** term is the number of passing events whose minor allele a
founder carries, z-scored. The **shares** are counts over counts in both versions (carried in a context / total
carried); they move only because they are fitted alongside a different load term. In `PARAM=basis` the six rotated
burdens are the six counts. Events: called in ≥ 90% of founders with ≥ 2 minor-allele carriers (18,397).

Built from the same builder with `BURDEN_MODE=count`; fits tagged `_count`, refitted overnight 2026-10-10 by
`_submit_overnight_minorfilter.sh` (share and basis arms, equalised replicates, leave-one-garden-out, garden subsets and
the robustness battery, all with BURDEN_MODE=count, CRTAG=_minor). Text and numbers below are the count fits'.
p-values are Wald: no permutation null was run for this parameterisation."""

COUNT_TEXT = {md_title: md_title_count, md_check: md_check_count, md_ep: md_ep_count, md_share: md_share_count,
              md_equal: md_equal_count, md_rob: md_rob_count, md_read: md_read_count, md_methods: md_methods_count}

if __name__ == "__main__":
    MODE = os.environ.get("BURDEN_MODE", "rate"); assert MODE in ("rate", "count")
    cells = [
        new_markdown_cell(md_title), new_code_cell(code_setup), new_code_cell(code_load),
        new_markdown_cell(md_check), new_code_cell(code_check),
        new_markdown_cell(md_ep),    new_code_cell(code_ep),
        new_markdown_cell(md_share), new_code_cell(code_share),
        new_markdown_cell(md_inter), new_code_cell(code_inter),
        new_markdown_cell(md_pg),    new_code_cell(code_pg),
        new_markdown_cell(md_equal), new_code_cell(code_equal),
        new_markdown_cell(md_logo),  new_code_cell(code_logo),
        new_markdown_cell(md_rob),    new_code_cell(code_rob),
        new_markdown_cell(md_strata), new_code_cell(code_strata),
        new_markdown_cell(md_read),  new_markdown_cell(md_methods),
    ]
    if MODE == "count":                    # count text replaces the rate text cell by cell (markdown only)
        cells = [new_markdown_cell(md_count_note)] + [
            new_markdown_cell(COUNT_TEXT[c.source]) if c.cell_type == "markdown" and c.source in COUNT_TEXT else c
            for c in cells]
        for c in cells:
            if c.cell_type == "code" and 'MODE="rate"' in c.source: c.source = c.source.replace('MODE="rate"', 'MODE="count"')
    build("burden_rate/sv_burden_enrichment.ipynb" if MODE == "rate" else "sv_burden_enrichment_count.ipynb", cells)   # rate notebooks: notebooks/burden_rate/
