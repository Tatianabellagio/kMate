#!/usr/bin/env python
"""Does the enrichment of TE-involved SV events among GEA hits survive linkage, centromere proximity, genotyping quality and carrier origin?
TE-involved = in a reference TE region (tier_1kb 6_TE) or with TE content (cls8 TE), or both. Everything uses the manuscript's table, hit rule and
estimator (gea_results_numbers.enrichment_section: Mantel-Haenszel over size x MAF x kind, block bootstrap, or_with_ci); each covariate is added
to the strata, or the data are restricted to the safer events. Printed only.
Genotyping accuracy per event: leave-one-out of the 60 verified long-read founders (panel_qc/pangenie_accuracy/events*, map collapse095), scored on the
same Truvari events. recall = called among the founders that truly carry it; false = called among the founders that do not, of those with any call.
env: kmate. KMATE_PANEL=arch3v2."""
import glob, os, sys
import numpy as np, pandas as pd
import statsmodels.formula.api as smf
HERE = os.path.dirname(os.path.abspath(__file__)); G = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, G); sys.path.insert(0, f"{G}/genes/convergence")
import lib
import gea_region_by_axis as GR
from build_sv_hit_dossier import CEN
assert lib.PANEL == "arch3v2"
RES, SA = lib.CONV_RESULTS, lib.SV_ADAPTIVE
QC = os.path.abspath(f"{G}/../panel_qc/pangenie_accuracy")
pd.set_option("display.width", 180, "display.max_columns", 30, "display.max_rows", 100)

U = pd.read_csv(f"{RES}/gea_hit_landscape.csv.gz", low_memory=False)
span = U.groupby("block").pos.agg(lambda x: x.max() - x.min()).rename("block_span"); nblk = U[U.cls == "sv"].groupby("block").size().rename("block_svs")
U["stratum"] = pd.cut(U["size"], GR.SIZE_BINS, labels=False).astype(str) + "|" + pd.cut(U.MAF, GR.MAF_BINS, labels=False, include_lowest=True).astype(str)
D = U[(U.cls == "sv") & U.kind.isin(["deletion", "insertion"])].copy()
D["stratum"] = D.stratum + "|" + D.kind
D["region_te"] = D.tier_1kb.eq("6_TE"); D["cls8"] = D.unit.map(pd.read_csv(f"{RES}/gea_sv_unit_cargo.csv").set_index("unit").cls8); assert D.cls8.notna().all()
D["content_te"] = D.cls8.eq("TE"); D["te_any"] = D.region_te | D.content_te
D = D.join(span, on="block").join(nblk, on="block")

Z = np.load(f"{SA}/nonsnp_event_units.npz", allow_pickle=True)
D["key"] = [f"{Z['chrom'][u]}|{Z['rec0'][u]}" for u in D.unit]; D["rec0"] = Z["rec0"][D.unit.to_numpy()]
CAT = pd.read_csv(f"{SA}/sv_event_catalog.csv", usecols=["key", "carrier_bio1", "n_carriers", "origin"], low_memory=False)
D = D.merge(CAT, on="key", how="left", validate="1:1"); assert D.carrier_bio1.notna().mean() > 0.99
D["cen_dist"] = (D.pos / 1e6 - D.chrom.map(CEN)).abs()

# local gene density: TAIR10 genes in the 200 kb around the event
g = lib.load_genes(); dens = []
for ch, e in D.groupby("chrom"):
    s = np.sort(g[g.chrom == ch].start.to_numpy()); dens.append(pd.Series(np.searchsorted(s, e.pos + 1e5) - np.searchsorted(s, e.pos - 1e5), index=e.index))
D["genes200kb"] = pd.concat(dens)

# per-event genotyping accuracy from the leave-one-out
ver = pd.read_csv(f"{QC}/founder_identity.csv"); idc = [c for c in ver.columns if c.lower() in ("ecotype", "founder", "id")][0]; tc = [c for c in ver.columns if "tier" in c.lower()][0]
ver = set(ver.loc[ver[tc] == "verified", idc].astype(int)); print(f"verified founders {len(ver)}")
L = pd.concat([pd.read_csv(f, usecols=["ecotype", "map", "chrom", "event", "pos", "truth", "called"]) for f in glob.glob(f"{QC}/events_arch3v2/trueloo_*.csv.gz")])
L = L[(L["map"] == "collapse095") & L.ecotype.isin(ver)]
A = L.groupby(["chrom", "event"]).agg(n_truth=("truth", "sum"), n_rows=("truth", "size"), tp=("called", lambda c: 0), lpos=("pos", "first"))
A["tp"] = L[L.truth & L.called].groupby(["chrom", "event"]).size().reindex(A.index).fillna(0); A["fp"] = L[~L.truth & L.called].groupby(["chrom", "event"]).size().reindex(A.index).fillna(0)
A = A.reset_index()
M = np.load(f"{SA}/arch3_event_map.npz", allow_pickle=True)
ev = []
for ch, e in D.groupby("chrom"):
    m = pd.Series(M[f"{ch}_bubble"], index=M[f"{ch}_rec"]); ev.append(e.rec0.map(m))
D["event"] = pd.concat(ev); D["chrom_i"] = D.chrom.str[3:].astype(int)
D = D.merge(A, left_on=["chrom_i", "event"], right_on=["chrom", "event"], how="left", suffixes=("", "_a"))
ok = D.lpos.notna(); print(f"SV events with a leave-one-out row {int(ok.sum())} of {len(D)}; of those, position equal to the event's {float((D.pos[ok] == D.lpos[ok]).mean()):.3f}, within 100 bp {float(((D.pos[ok] - D.lpos[ok]).abs() <= 100).mean()):.3f}")
D["recall"] = D.tp / D.n_truth.where(D.n_truth > 0); D["fp_share"] = D.fp / (D.fp + D.tp).where((D.fp + D.tp) > 0)


def orr(d, x, name, st=None):
    e = d.assign(_x=d[x])
    if st is not None: e = e.assign(stratum=e.stratum + "|" + e[st].astype(str))
    o, lo, hi, p = GR.or_with_ci(e, "hit", "_x", np.random.default_rng(1))
    print(f"{name:62s} OR {o:5.2f}  CI {lo:4.2f}-{hi:4.2f}  p {p:.3f}  hits {int((e.hit & e._x).sum())}/{int(e._x.sum())} vs {int((e.hit & ~e._x).sum())}/{int((~e._x).sum())}", flush=True)


def by(col, bins=None, labels=None):
    x = pd.cut(D[col], bins, labels=labels) if bins is not None else D[col]
    t = D.groupby([x, "te_any"], observed=True).hit.agg(["size", "sum"]).unstack("te_any"); t["pct_noTE"] = (100 * t[("sum", False)] / t[("size", False)]).round(2); t["pct_TE"] = (100 * t[("sum", True)] / t[("size", True)]).round(2)
    print(t); return x


print(f"\ntested {len(D)}, hits {int(D.hit.sum())}, TE-involved {int(D.te_any.sum())}")
print("\n== baseline"); orr(D, "te_any", "TE-involved (region or content), manuscript strata")
print("\n== centromere")
print(f"TE-involved within 1 Mb of a centromere midpoint {D[D.te_any].cen_dist.le(1).mean():.3f}, others {D[~D.te_any].cen_dist.le(1).mean():.3f}; within 2 Mb {D[D.te_any].cen_dist.le(2).mean():.3f}, others {D[~D.te_any].cen_dist.le(2).mean():.3f}")
D["cen_bin"] = by("cen_dist", [0, 1, 2, 4, 99], ["<1 Mb", "1-2", "2-4", ">4"])
orr(D, "te_any", "strata + centromere distance", "cen_bin")
orr(D[D.cen_dist > 1], "te_any", "excluding within 1 Mb of a centromere"); orr(D[D.cen_dist > 2], "te_any", "excluding within 2 Mb"); orr(D[D.cen_dist > 4], "te_any", "excluding within 4 Mb")
print("\n== gene density (genes in the surrounding 200 kb)")
D["dens_bin"] = pd.qcut(D.genes200kb, 5, labels=False, duplicates="drop"); by("dens_bin"); orr(D, "te_any", "strata + gene density", "dens_bin")
orr(D[D.dens_bin >= 2], "te_any", "only the gene-rich 3 of 5 density bins")
print("\n== linkage (block span of all tested non-SNP units in the event's LD block)")
D["span_bin"] = pd.qcut(D.block_span, 4, labels=False, duplicates="drop"); print(D.groupby("te_any").block_span.median()); by("span_bin"); orr(D, "te_any", "strata + block span", "span_bin")
rng = np.random.default_rng(1); ors = []
for _ in range(100):
    k = D.sample(frac=1, random_state=int(rng.integers(1 << 31))).drop_duplicates("block")
    t = pd.crosstab(k.te_any, k.hit); ors.append((t.loc[True, True] * t.loc[False, False]) / (t.loc[True, False] * t.loc[False, True]))
print(f"one random SV event per block, 100 draws, crude OR: median {np.median(ors):.2f}, 2.5-97.5% {np.percentile(ors, 2.5):.2f}-{np.percentile(ors, 97.5):.2f}")
print("\n== call rate (founders called of 231)")
print(D.groupby("te_any").n_called.describe().round(1)); D["call_bin"] = by("n_called", [0, 150, 180, 208, 231]); orr(D, "te_any", "strata + call rate", "call_bin"); orr(D[D.n_called >= 208], "te_any", "only events called in at least 90% of founders")
print("\n== allelic complexity (records merged into the event)")
print(D.groupby("te_any").n_alleles.describe().round(1)); D["all_bin"] = by("n_alleles", [0, 1, 3, 10, 1e6]); orr(D, "te_any", "strata + n alleles", "all_bin"); orr(D[D.n_alleles == 1], "te_any", "only single-allele events")
print("\n== genotyping accuracy, 60 verified founders, events with at least 3 true carriers among them")
Q = D[D.n_truth >= 3]; print(f"events usable {len(Q)}, hits {int(Q.hit.sum())}")
print(Q.groupby("te_any")[["recall", "fp_share"]].agg(["mean", "median"]).round(3)); print(Q.groupby("hit")[["recall", "fp_share"]].agg(["mean", "median"]).round(3))
orr(Q, "te_any", "events scored"); q = Q.assign(rec_bin=pd.qcut(Q.recall, 3, labels=False, duplicates="drop")); orr(q, "te_any", "strata + recall", "rec_bin")
orr(Q[Q.recall >= 0.9], "te_any", "only events with recall at least 0.9"); orr(Q[(Q.recall >= 0.9) & (Q.fp_share <= 0.1)], "te_any", "recall at least 0.9 and false calls at most 10%")
print("\n== carrier origin (mean bio1 of the carriers' origin)")
print(D.groupby("te_any").carrier_bio1.describe().round(2)); D["origin_bin"] = pd.qcut(D.carrier_bio1, 5, labels=False, duplicates="drop"); by("origin_bin"); orr(D, "te_any", "strata + carrier origin", "origin_bin")
print("\n== global inflation or tail only: same contrast at laxer cutoffs of the any-axis min p")
for c in (1e-2, 1e-3, 1e-4, 1e-5):
    e = D.assign(hit=D.min_p < c); o, lo, hi, p = GR.or_with_ci(e.assign(_x=e.te_any), "hit", "_x", np.random.default_rng(1)); print(f"min p < {c:g}  OR {o:.2f} CI {lo:.2f}-{hi:.2f}  share of TE-involved {e[e.te_any].hit.mean():.3f}, others {e[~e.te_any].hit.mean():.3f}", flush=True)
print("\n== all together, as strata and as one regression clustered by block")
D["all_st"] = D.cen_bin.astype(str) + D.call_bin.astype(str) + D.all_bin.astype(str)
orr(D, "te_any", "strata + centromere + call rate + alleles", "all_st")
d = D.dropna(subset=["cen_bin", "call_bin", "all_bin", "dens_bin", "span_bin", "origin_bin"]).assign(hit_i=lambda x: x.hit.astype(int), te_i=lambda x: x.te_any.astype(int), ls=lambda x: np.log10(x["size"]), g=lambda x: x.block.astype("category").cat.codes)
m = smf.logit("hit_i ~ te_i + ls + MAF + C(kind) + C(cen_bin) + C(call_bin) + C(all_bin) + C(dens_bin) + C(span_bin) + C(origin_bin)", d).fit(disp=0, maxiter=200, cov_type="cluster", cov_kwds=dict(groups=d.g))
print(f"logit n={len(d)}: TE-involved OR {np.exp(m.params['te_i']):.2f} CI {np.exp(m.conf_int().loc['te_i', 0]):.2f}-{np.exp(m.conf_int().loc['te_i', 1]):.2f} p {m.pvalues['te_i']:.4f}")
print(pd.DataFrame(dict(OR=np.exp(m.params), p=m.pvalues)).round(3).to_string())
