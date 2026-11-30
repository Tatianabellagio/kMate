#!/usr/bin/env python
"""Build+execute `onsen_founder_haplotypes.ipynb`: the founder-haplotype version of the private-TE-family test.

Follow-up to `onsen_private_tes.ipynb`. There the family's frequency was read from single-event pool frequencies, which for rare
events are almost pure noise. In global mode a variant's pool frequency is a projection of the founder mixture h, so the
well-measured quantity is each FOUNDER's trajectory: `r3_persite_gwas/results/varexp/selection_s_matrix.npz` (founder x garden
selection coefficient) and its slope on garden temperature, gamma_f (`_founder_climate_confound.py`). The test: does a founder's
load of a family's copies predict gamma_f, beyond its home climate, with kinship and assembly technology in the model, against
the same matched-TE nulls. `basic` env.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _main_fig_common import build, new_markdown_cell, new_code_cell, code_setup_burden as code_setup
from _build_onsen_private_nb import code_load

md_intro = """# Private TE families: the founder-haplotype test

`onsen_private_tes.ipynb` found a tentative signal for ONSEN's rare copies (below the GEA's MAF 0.05 floor): warmer-origin founders
carry fewer of them, and their summed pool frequency falls in warm gardens. Its pool-level half rested on the pool frequency of single rare
events, which is almost uninformative (per-event correlation with the carrier fraction ≈ 0.01 for single carriers). But in global mode a variant's pool frequency is a projection of the
founder mixture **h**, and the founders' own trajectories are the well-measured quantity. So the cleaner question is asked at the founder:

> Do founders that carry more of a family's copies respond differently to garden temperature, **beyond where they come from**?

1. **The founder response γ_f.** Definition, and what it is against home climate.
2. **Does load predict γ_f?** Every group and tier, against matched nulls, with and without home climate in the model.
3. **ONSEN up close**, and whether a few founders carry it.
4. **Reading it.**"""

md_defs = """## Definitions

- **Founder response γ_f**: from `selection_s_matrix.npz` (S: gardens × founders, each founder's selection coefficient in each garden, from the pool founder mixtures), γ_f = OLS slope of S[:, f] on the
  garden's bio1 (gardens with a finite S for that founder, ≥ 5), as in `_founder_climate_confound.py`. Positive γ: the founder does relatively better the warmer the garden.
  Founders flagged not analyzable in that file are dropped.
- **Load, groups, tiers, null**: as in `onsen_private_tes.ipynb` (presence allele of events whose presence allele is the minor one; TE class; private / below the floor / GEA-eligible; load = copies carried / events called;
  null = for every event of the group one event of the other TE-class events of the same tier and carrier-count stratum, 500 draws).
- **Exact model (A, the main one)**: γ_f = β0 + β1·load_f + β2·home bio1_f + β3·long-read_f + u_f + ε_f, with u ~ N(0, σ²·h²·K), ε ~ N(0, σ²·(1 − h²)·I), K the burden models' founder kinship
  matrix, h² by maximum likelihood per fit (profile), fixed effects by generalised least squares; load and home bio1 standardised; the statistic is z = β̂1 / se(β̂1). Negative z: founders carrying more of the family
  respond *less* to warmth (decline relatively in warm gardens), the cold-adapted reading.
  **Model B** drops home bio1 (β2): what the family load predicts, whatever it is a marker of. A − B is how much of the load's association is home climate.
- The founder-level nulls refit the same model on every draw, so the null carries the same structure, family-size and noise properties."""

code_resp = r'''import scipy.sparse as sp
from scipy import optimize
GEA_=os.path.abspath(os.path.join(G,"..","..",".."))
Z=np.load(f"{GEA_}/r3_persite_gwas/results/varexp/selection_s_matrix.npz",allow_pickle=True)
S=Z["S"]; zf=[str(x) for x in Z["founders"]]; zs=Z["sites"].astype(int); anal=Z["analyzable"].astype(bool)
cm=pd.concat([pd.read_csv(f"{GEA_}/common/results/pool_matrices/pool_gen{g}_snp.meta.csv") for g in (1,2,3)]).groupby("site").bio1.mean()
cl=np.array([cm.get(s,np.nan) for s in zs]); okc=np.isfinite(cl)
gam=np.full(len(zf),np.nan)
for f in range(len(zf)):
    col=S[okc,f]; m=np.isfinite(col)
    if m.sum()>=5: cx=cl[okc][m]-cl[okc][m].mean(); gam[f]=float((cx@col[m])/(cx@cx))
# cross-check against the stored gamma (`_founder_climate_confound.py`)
CC=np.load(f"{G}/founder_climate_confound_events_minor.npz",allow_pickle=True); cmap=pd.Series(CC["gamma_bio1"],index=[str(x) for x in CC["founders"]])
print(f"gamma_bio1 recomputed vs stored: max |diff| {np.nanmax(np.abs(gam-cmap.reindex(zf).to_numpy())):.2e}")
FZ=np.load(f"{G}/sv_founder_presence.npz",allow_pickle=True); fo=[str(x) for x in FZ["founders"]]
Pm=sp.csr_matrix((FZ["P_data"],FZ["P_indices"],FZ["P_indptr"]),shape=tuple(FZ["P_shape"])); Qm=sp.csr_matrix((FZ["Q_data"],FZ["Q_indices"],FZ["Q_indptr"]),shape=tuple(FZ["Q_shape"]))
rowof=pd.Series(np.arange(len(FZ["keys"])),index=[str(k) for k in FZ["keys"]])
TE["prow"]=rowof.reindex(TE.key).to_numpy().astype(int)
STRAT=lambda n: np.digitize(n,[2,3,4,5,6,7,8,10,13,17,25,40,70,120]); TE["strat"]=STRAT(TE.presence_n.to_numpy())
KK=pd.read_csv(f"{G}/onestage_all/kinship.csv",index_col=0); KK.index=KK.index.astype(str); KK.columns=KK.columns.astype(str)
FT=pd.read_csv(f"{G}/founder_burden_event.csv",usecols=["founder","bio1","is_cactus"],dtype={"founder":str}).set_index("founder")
gs=pd.Series(gam,index=zf); an=pd.Series(anal,index=zf)
keepF=[f for f in fo if f in KK.index and f in FT.index and f in gs.index and an[f] and np.isfinite(gs[f])]; fidx=np.array([fo.index(f) for f in keepF]); nF=len(keepF)
y=gs[keepF].to_numpy(); bio=FT.bio1[keepF].to_numpy(float); cac=FT.is_cactus[keepF].to_numpy(float)
print(f"founders used: {nF} of {len(fo)} (analyzable, finite gamma, kinship, home climate); long-read {int(cac.sum())}")
zsc=lambda v:(v-v.mean())/v.std()
def lmm(y_,X_,keep=None,col=1):
    # kinship LMM, h2 by ML (profile), GLS fixed effects; z and estimate of column `col`
    K_=KK.loc[keepF,keepF].to_numpy()
    if keep is not None: K_=K_[np.ix_(keep,keep)]; y_=y_[keep]; X_=X_[keep]
    ev,U=np.linalg.eigh(K_); Uy=U.T@y_; UX=U.T@X_; n=len(y_)
    def fit(h):
        d=h*ev+(1-h); W=1/d; Am=UX.T@(UX*W[:,None]); b=np.linalg.solve(Am,UX.T@(Uy*W)); r=Uy-UX@b; s2=float(r@(r*W))/n
        return 0.5*(np.sum(np.log(d))+n*np.log(max(s2,1e-300))),b,Am,s2
    h=optimize.minimize_scalar(lambda h:fit(h)[0],bounds=(1e-4,1-1e-4),method="bounded").x; _,b,Am,s2=fit(h)
    return b[col]/np.sqrt(np.diag(np.linalg.inv(Am))[col]*s2),b[col],h
def design(x,home):
    c=[np.ones(nF),zsc(x)]
    if home: c.append(zsc(bio))
    c.append(cac-cac.mean()); return np.column_stack(c)
# the response against home climate: is gamma a real local-adaptation axis?
zh,bh,hh=lmm(y,np.column_stack([np.ones(nF),zsc(bio),cac-cac.mean()]),col=1)
print(f"gamma_f ~ home bio1 + long-read + kinship: z = {zh:.2f}, slope {bh:+.2e} per SD of home bio1 (h2 = {hh:.2f}); Spearman(gamma, home bio1) = {stats.spearmanr(y,bio)[0]:+.2f}")
fig,ax=plt.subplots(1,2,figsize=(9.5,3.4),gridspec_kw=dict(wspace=0.32))
a=ax[0]; style(a,"both"); a.scatter(bio,y,s=11,c=np.where(cac>0,"#2F4A1F","#9DB58C"),lw=0); a.axhline(0,color="0.5",lw=0.6)
a.set_xlabel("founder home bio1 (C)",fontsize=8.5); a.set_ylabel("climate response gamma_f (slope of S on garden bio1)",fontsize=8.5); a.annotate("a",xy=(-0.2,1.04),xycoords="axes fraction",fontsize=11)
a.annotate("dark: long-read founders, light: short-read",xy=(0.03,0.04),xycoords="axes fraction",fontsize=7)
a=ax[1]; style(a,"x"); a.hist(y,bins=40,color="0.6"); a.axvline(0,color="0.3",lw=0.6); a.set_xlabel("gamma_f",fontsize=8.5); a.set_ylabel("founders",fontsize=8.5); a.annotate("b",xy=(-0.2,1.04),xycoords="axes fraction",fontsize=11)
save(fig,"onsen_hap_gamma",nb=True); plt.show()
'''

md_s2 = """# 2 · Does a founder's family load predict its climate response?

Every group and tier, model A (home bio1 in the model) and B (without it), z of the load coefficient, against 500 matched draws. **a** model A,
**b** model B. Bars: 50% and 95% of the null; dots: observed. Negative: founders carrying more of the family do relatively worse in warm gardens."""

code_s2 = r'''def load_of(rows):
    car=np.asarray(Pm[rows].sum(0)).ravel()[fidx]; cal=np.asarray(Qm[rows].sum(0)).ravel()[fidx]; return car/np.maximum(cal,1),car
def zload(x,home):
    return lmm(y,design(x,home))[0] if x.std()>0 else np.nan
def null_z(g,B,rng,home):
    bg=TE[(TE.grp!=g.grp.iloc[0])&(TE.tier==g.tier.iloc[0])]; pools={s:d.prow.to_numpy() for s,d in bg.groupby("strat")}; cnt=g.strat.value_counts(); out=np.empty(B)
    for b in range(B):
        rows=np.concatenate([rng.choice(pools[s],k) for s,k in cnt.items() if s in pools]); out[b]=zload(load_of(rows)[0],home)
    return out[~np.isnan(out)]
rng=np.random.default_rng(5); B=500; RR=[]
for gname in GRPS:
    for t in TIERS:
        g=TE[(TE.grp==gname)&(TE.tier==t)]
        if len(g)<5: continue
        ld,car=load_of(g.prow.to_numpy()); row=dict(group=gname,tier=t,events=len(g),carriers=int((car>0).sum()))
        for tag,home in (("A",True),("B",False)):
            z=zload(ld,home); nz=null_z(g,B,rng,home)
            row.update({f"z_{tag}":z,f"lo_{tag}":np.percentile(nz,2.5),f"hi_{tag}":np.percentile(nz,97.5),f"q1_{tag}":np.percentile(nz,25),f"q3_{tag}":np.percentile(nz,75),
                        f"p_{tag}":(1+np.sum(np.abs(nz)>=abs(z)))/(1+len(nz))})
        RR.append(row)
RR=pd.DataFrame(RR); print(RR[["group","tier","events","carriers","z_A","lo_A","hi_A","p_A","z_B","lo_B","hi_B","p_B"]].round(3).to_string(index=False))
print(f"\n{len(RR)} cells; p < 0.05: model A {int((RR.p_A<0.05).sum())}, model B {int((RR.p_B<0.05).sum())}; expected by chance about {0.05*len(RR):.1f} each")
off={"private":-0.26,"below the floor":0,"GEA-eligible":0.26}
fig,axs=plt.subplots(1,2,figsize=(12,3.9),gridspec_kw=dict(wspace=0.3))
for a,tag,L,xl in ((axs[0],"A","a","z of the load coefficient on gamma_f, home bio1 in the model"),(axs[1],"B","b","z of the load coefficient on gamma_f, home bio1 not in the model")):
    style(a,"x")
    for t in TIERS:
        d=RR[RR.tier==t]; yy=np.array([GRPS.index(x) for x in d.group])+off[t]
        a.hlines(yy,d[f"lo_{tag}"],d[f"hi_{tag}"],color=TC[t],lw=1.2,alpha=0.55); a.hlines(yy,d[f"q1_{tag}"],d[f"q3_{tag}"],color=TC[t],lw=4.5,alpha=0.55)
        a.scatter(d[f"z_{tag}"],yy,color=TC[t],edgecolor="k",lw=0.7,s=32,zorder=3,label=t)
    a.axvline(0,color="0.5",lw=0.6); a.set_yticks(range(len(GRPS))); a.set_yticklabels(GRPS,fontsize=8); a.invert_yaxis(); a.set_xlabel(xl,fontsize=8); a.annotate(L,xy=(-0.28,1.04),xycoords="axes fraction",fontsize=11)
axs[0].legend(fontsize=7,loc="upper left",bbox_to_anchor=(0.0,-0.14),ncol=3); save(fig,"onsen_hap_groups",nb=True); plt.show()
'''

md_s3 = """# 3 · ONSEN up close

**a**, **b** founder climate response γ_f for founders that carry at least one ONSEN copy of the tier against those that carry none (private tier, below-the-floor tier).
**c** how concentrated the load is, and whether model A's z survives dropping the 10 most-loaded founders. Copies are not independent when one lineage carries a burst, and kinship only
partly absorbs that."""

code_s3 = r'''fig,axs=plt.subplots(1,3,figsize=(13,3.6),gridspec_kw=dict(wspace=0.35,width_ratios=[1,1,1.1])); CONC=[]
for i,t in enumerate(TIERS[:2]):
    g=TE[(TE.grp=="ONSEN")&(TE.tier==t)]; ld,car=load_of(g.prow.to_numpy()); a=axs[i]; style(a,"y"); c=car>0
    for j,(m,col) in enumerate(((~c,"0.6"),(c,TC[t]))):
        a.boxplot(y[m],positions=[j],widths=0.5,showfliers=False,medianprops=dict(color="k"),boxprops=dict(color=col),whiskerprops=dict(color=col),capprops=dict(color=col))
        a.scatter(j+np.random.default_rng(0).normal(0,0.07,m.sum()),y[m],s=8,color=col,alpha=0.6,lw=0)
    a.axhline(0,color="0.5",lw=0.6); a.set_xticks([0,1]); a.set_xticklabels([f"none ({int((~c).sum())})",f"carry >= 1 ({int(c.sum())})"],fontsize=8)
    a.set_ylabel("gamma_f",fontsize=8.5); a.annotate("ab"[i],xy=(-0.2,1.04),xycoords="axes fraction",fontsize=11); a.annotate(f"ONSEN, {t}",xy=(0.04,0.04),xycoords="axes fraction",fontsize=8)
for t in TIERS:
    g=TE[(TE.grp=="ONSEN")&(TE.tier==t)]; ld,car=load_of(g.prow.to_numpy()); order=np.argsort(-car); keep=np.ones(nF,bool); keep[order[:10]]=False
    zA=lmm(y,design(ld,True))[0]; zA10=lmm(y,design(ld,True),keep=keep)[0]
    CONC.append(dict(tier=t,events=len(g),founders_carrying=int((car>0).sum()),share_in_top10=round(float(car[order[:10]].sum()/max(car.sum(),1)),2),z_A=round(float(zA),2),z_A_without_top10=round(float(zA10),2)))
CONC=pd.DataFrame(CONC); print(CONC.to_string(index=False))
a=axs[2]; a.axis("off"); a.text(0,0.95,"ONSEN: load concentration and model A z\n\n"+CONC.to_string(index=False),family="monospace",fontsize=6.3,va="top"); a.annotate("c",xy=(-0.05,1.04),xycoords="axes fraction",fontsize=11)
save(fig,"onsen_hap_onsen",nb=True); plt.show()
'''

md_tail = """# Reading it

Numbers from the run that built this notebook; 18 group × tier cells per model, so about one cell at p < 0.05 is expected by chance.

**The response is real, which is what makes a null here informative.** γ_f follows home climate (Spearman +0.63 with home bio1; mixed model z = 3.24, kinship h² at its boundary of 1.00): warm-origin founders do relatively better in warm gardens. All 231 founders are usable.

**ONSEN's load does not predict γ_f.** Model A (home bio1 in the model): private z = −0.35 (null 95% −0.49 to 2.07), below the floor −0.47 (−1.13 to 2.42), GEA-eligible −0.01 (−2.35 to 1.76). Model B (home bio1 out): −0.00, −0.88, −0.23, all inside their nulls. No cell in either model is at p < 0.05 (0 of 18 in A, 0 of 18 in B, for all groups).
The signs are in the cold-adapted direction (negative), but small, and the null bars are wide. The two founder-level hits of `onsen_private_tes.ipynb` (below-the-floor load falls with home bio1) are about *where the copies are carried from*; this test finds no extra response of those founders in the gardens once they are in the model, and none even without home climate.

**How to read the p-values here.** They are against zero (|z| of the null ≥ |z| observed). The null is shifted positive for the private and below-the-floor tiers of every family (null medians z ≈ +1 to +2: founders with more private or rare TE copies respond more warm-adapted), so ONSEN's private-tier z of −0.35 sits at the **low edge** of its band even though its p is 0.78. Read the bars: ONSEN is lower than comparable TE families, not outside what they produce.

**So the pool-level hit does not replicate at the founder level.** The pool-level fall of ONSEN's below-the-floor frequency in warm gardens (slope −1.8 % per °C, p = 0.008) is not mirrored in the founders' own trajectories. The likeliest readings, in order: (1) it came from the noise or multi-copy k-mer structure of single rare events rather than from haplotype behaviour; (2) this test lacks power: 93 events, a mean of 1.7 copies per founder, kinship absorbing all of γ's heritable variance (h² = 1.00), and 80 long-read founders; (3) a real effect too small to see here. The founder-level test is the cleaner of the two, so the pool-level hit should not be cited as evidence on its own.

**Bottom line for the family-level question.** Tested at the founder, ONSEN's rare copies show a cold-direction lean that is inside the range of other TE families and does not reach significance; no group in any tier stands out against its matched null (0 of 18 cells in either model). No change to the GEA is warranted by this.

**What could still move it.** A power check by simulation (plant a cold-adapted ONSEN effect of a given size in the founder loads and ask whether this test finds it); the long-read-only founders, where copy calls are best; and a size- and copy-number-matched null."""


def main():
    cells = [new_markdown_cell(md_intro), new_markdown_cell(md_defs), new_code_cell(code_setup), new_code_cell(code_load),
             new_code_cell(code_resp), new_markdown_cell(md_s2), new_code_cell(code_s2),
             new_markdown_cell(md_s3), new_code_cell(code_s3), new_markdown_cell(md_tail)]
    build("onsen_founder_haplotypes.ipynb", cells)


if __name__ == "__main__":
    main()
