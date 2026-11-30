"""Would FLC be significant in the GEA at a call-rate floor of 0.30? Reads the scan of run_gea_cr30.sbatch.

FLC's whole bubble is called in 76-77 founders, so the production floor (116) removes it. 0.30 was chosen knowing that, so a
pass here is a post hoc sensitivity result, not a discovery. Frequencies in the bubble are also a different estimand from the
production GEA: AF = (h @ pa) / (h @ called), within the 76-77 long-read founders, with one of two shared denominators.

Per class x axis, reports raw Bonferroni hits (0.05 / rows of this scan) separately for the FLC gene and the rest of its bubble
(13 genes), and whether the same p would pass production's threshold (a sensitivity check, not a pass in that scan).
Inflation is context and never corrected for (project decision): lambda and per-test hit rate of FLC's own stratum (76-78
called, bubble excluded, by MAF band) against records above the floor; distinct regions behind the hits; and the bubble's best p
ranked among 100-kb bins of that stratum holding a similar number of records (a rank, not a p-value), since a locus has hundreds
of effective tests, not one, and ranking a single best test against records would flatter it. Also: the scan against production
on shared rows, and the per-pool founder mass behind the bubble's denominator against each axis, which tests only a trend in the
mean and does not clear the estimand.
Writes results/flc_report_cr30/. env: kmate. Compute node (<64 GB, ~30 min)."""
import glob, os, sys
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import lib                                                       # noqa: E402

D = f"{HERE}/results"
LDIR = f"{D}/lfmm_cr30_arch3v2"
CM = f"{D}/class_matrices_cr30_arch3v2"
OUT = f"{D}/flc_report_cr30"; os.makedirs(OUT, exist_ok=True)
AXES = [f"bio{i}" for i in range(1, 20)] + ["pc1", "pc2", "pc3"]
CLS = ["snp", "smallindel", "sv"]
BUB = (3_163_568, 3_163_568 + 46_710)                            # FLC bubble (notebooks/panel_description/pangenie_n_gaps_flc.ipynb)
FLOOR = 116                                                      # production: ceil(0.5 * 231)
LR = (76, 78)                                                    # FLC's own stratum: called in the long-read founders only
BIN = 100_000
MAF_BANDS = [0, .1, .2, .5001]
SRC = {"snp": "snp", "smallindel": "nonsnp"}
nc = {k: np.load(sorted(glob.glob(f"{lib.AF_STORE}/nc_{k}/*.npy"))[0]).astype(int) for k in ("snp", "nonsnp")}

G = lib.load_genes()
G5 = G[G.chrom == "Chr5"]
FLC = G5[G5.gene == "AT5G10140"].iloc[0]
GENE = (int(FLC.start), int(FLC.end))
inb_genes = G5[(G5.end >= BUB[0]) & (G5.start < BUB[1])]
print(f"FLC {GENE}; {len(inb_genes)} genes in the bubble: {', '.join(inb_genes.gene)}", flush=True)


def gene_at(pos, span):
    o = G5[(G5.start <= pos + span) & (G5.end >= pos)]
    return ";".join(o.gene) if len(o) else "intergenic"


def carrier_sets():
    """af_store order = panel order within a chromosome; returns the Chr5 offset, panel rows and matrices per kind."""
    base = lib.var_pa_prefix("Chr5")
    meta = np.load(f"{base}.meta.npz", allow_pickle=True)
    pa = sp.load_npz(f"{base}.var_pa.npz").tocsc()
    rl, al = meta["ref_len"].astype(int), meta["alt_len"].astype(int)
    out = {}
    for kind, mask in (("snp", (rl == 1) & (al == 1)), ("nonsnp", ~((rl == 1) & (al == 1)))):
        idx = np.load(f"{lib.AF_STORE}/index_{kind}.npz", allow_pickle=True)
        where = np.where(idx["chrom"].astype(str) == "Chr5")[0]
        panel = np.where(mask)[0]
        assert len(where) == len(panel) and np.array_equal(idx["pos"][where].astype(int), meta["pos"][panel].astype(int)), kind
        assert np.array_equal(idx["ref_len"][where].astype(int), rl[panel]) and np.array_equal(idx["alt_len"][where].astype(int), al[panel]), kind
        out[kind] = (where[0], panel, pa)
    return out


CAR = carrier_sets()
U = np.load(f"{lib.SV_ADAPTIVE}/nonsnp_event_units.npz")


def n_alt(cls, rid):
    """Founders carrying the ALT (union over an event's members)."""
    off, panel, pa = CAR["snp" if cls == "snp" else "nonsnp"]
    recs = [rid] if cls != "sv" else U["indices"][U["indptr"][rid]:U["indptr"][rid + 1]]
    return int(np.unique(np.concatenate([pa[:, panel[int(r) - off]].nonzero()[0] for r in recs])).size)


flc_rows, strata, shared, loci, ncache, hit_bins = [], [], [], [], {}, {}
for cls in CLS:
    for ax in AXES:
        T = pd.read_csv(f"{LDIR}/lfmm_{cls}_gen9_{ax}.csv.gz")
        if cls != "sv":
            T["n_called"] = nc[SRC[cls]][T["col"].to_numpy()]
            T = T.rename(columns={"maf": "MAF", "col": "rid"})
            prod = pd.read_csv(f"{lib.GEA_CLASS_MATRICES}/{cls}_gen9.records.csv", usecols=["col"]).rename(columns={"col": "rid"})
            prod["pval"] = pd.read_csv(f"{lib.GEA_TILE}/lfmm_{cls}_gen9_{ax}.csv", usecols=["pval"])["pval"].to_numpy()
        else:
            T = T.rename(columns={"unit": "rid"})
            prod = pd.read_csv(f"{lib.EVENT_GEA}/lfmm_event_sv_gen9_{ax}.csv.gz", usecols=["unit", "pval"]).rename(columns={"unit": "rid"})
        assert T.rid.is_unique and prod.rid.is_unique
        n, n_prod = len(T), len(prod)
        thr, thr_prod = .05 / n, .05 / n_prod
        chrom = T.chrom.astype(str)
        inb = (chrom == "Chr5") & (T.pos >= BUB[0]) & (T.pos < BUB[1])
        span = T.ref_len.astype(int) - 1
        ing = inb & (T.pos + span >= GENE[0]) & (T.pos <= GENE[1])
        above = T.n_called >= FLOOR
        assert not (inb & above).any() and T.n_called[inb].between(*LR).all()
        lr = T.n_called.between(*LR) & ~inb                     # FLC's own stratum, elsewhere in the genome
        other_low = ~above & ~lr & ~inb

        # the scan against production, on shared rows
        J = T[["rid", "pval"]].merge(prod, on="rid", suffixes=("", "_prod"))
        assert len(J) == n_prod and (T.n_called[~T.rid.isin(prod.rid)] < FLOOR).all()
        ph = J.pval_prod < thr_prod
        shared.append(dict(cls=cls, axis=ax, rows=n, rows_prod=n_prod, rho=spearmanr(J.pval, J.pval_prod).statistic,
                           prod_hits=int(ph.sum()), kept_at_thr_prod=int((J.pval[ph] < thr_prod).sum()), kept_at_thr=int((J.pval[ph] < thr).sum()),
                           new_on_shared_at_thr=int(((J.pval < thr) & ~ph).sum())))

        # strata, overall and by MAF band
        bins = (chrom + ":" + (T.pos // BIN).astype(str)).to_numpy()
        for name, m in (("above_floor", above), ("lr_76_78", lr), ("below_other", other_low), ("flc_gene", ing), ("flc_bubble_rest", inb & ~ing)):
            band = pd.cut(T.MAF[m], MAF_BANDS, labels=["<.1", ".1-.2", ">=.2"], right=False)
            for b, idx in list(band.groupby(band, observed=True).groups.items()) + [("all", T.index[m])]:
                p = T.pval.loc[idx].to_numpy()
                hit = p < thr
                hb = set(bins[T.index.get_indexer(idx)][hit])
                hit_bins.setdefault((cls, name, str(b)), set()).update(hb)
                strata.append(dict(cls=cls, axis=ax, stratum=name, maf=str(b), n=len(p), lam=lib.lamgc(p) if len(p) else np.nan,
                                   hits=int(hit.sum()), regions=len(hb)))

        # one locus against comparable loci: 100-kb bins of FLC's stratum
        x = pd.DataFrame({"bin": bins[lr.to_numpy()], "pval": T.pval[lr].to_numpy()}).groupby("bin").pval.agg(["min", "size"])
        x["cls"], x["axis"] = cls, ax
        loci.append(x.reset_index())

        # every test in the bubble
        for _, r in T[inb].iterrows():
            rid = int(r.rid)
            if (cls, rid) not in ncache:
                ncache[(cls, rid)] = n_alt(cls, rid)
            na = ncache[(cls, rid)]
            flc_rows.append(dict(cls=cls, rid=rid, axis=ax, pos=int(r.pos), ref_len=int(r.ref_len), alt_len=int(r.alt_len),
                                 region="FLC gene" if ing[r.name] else "rest of bubble", gene=gene_at(int(r.pos), int(r.ref_len) - 1),
                                 MAF=r.MAF, n_called=int(r.n_called), n_alt=na, n_minor=min(na, int(r.n_called) - na),
                                 pval=r.pval, nlp=-np.log10(r.pval), B=r.B, z=r.z, thr=thr, thr_prod=thr_prod,
                                 sig=r.pval < thr, sig_at_thr_prod=r.pval < thr_prod))
        print(cls, ax, n, flush=True)

F = pd.DataFrame(flc_rows); S = pd.DataFrame(strata); C = pd.DataFrame(shared); L = pd.concat(loci, ignore_index=True)
F.to_csv(f"{OUT}/flc_all_tests.csv", index=False); S.to_csv(f"{OUT}/strata_by_axis.csv", index=False)
C.to_csv(f"{OUT}/vs_production.csv", index=False); L.to_csv(f"{OUT}/lr_stratum_bins.csv.gz", index=False)

# the bubble's best p against the same stratum's 100-kb bins
rank = []
for cls in CLS:
    for reg, Fr in (("FLC gene", F[(F.cls == cls) & (F.region == "FLC gene")]), ("whole bubble", F[F.cls == cls])):
        if not len(Fr):
            rank.append(dict(cls=cls, region=reg, tested=0))
            continue
        Lc = L[L.cls == cls]
        best = Lc.groupby("bin").agg(minp=("min", "min"), size=("size", "first"))
        nrec = Fr.rid.nunique(); bp = Fr.pval.min()
        match = best["size"].between(nrec / 2, nrec * 2)
        rank.append(dict(cls=cls, region=reg, tested=nrec, best_p=bp, best_axis=Fr.loc[Fr.pval.idxmin(), "axis"],
                         bins_matched=int(match.sum()), frac_matched_stronger=(best.minp[match] < bp).mean() if match.any() else np.nan,
                         bins=len(best), frac_bins_stronger=(best.minp < bp).mean(), bins_as_large=int((best["size"] >= nrec).sum()),
                         frac_as_large_stronger=(best.minp[best["size"] >= nrec] < bp).mean() if (best["size"] >= nrec).any() else np.nan))
R = pd.DataFrame(rank); R.to_csv(f"{OUT}/flc_vs_bins.csv", index=False)

# the bubble's denominator: Chr5 founder mass on the called set, per pool, against each axis
base = lib.var_pa_prefix("Chr5")
meta = np.load(f"{base}.meta.npz", allow_pickle=True)
called = sp.load_npz(f"{base}.var_called.npz").tocsc()
pos = meta["pos"].astype(int)
rows = np.where((pos >= BUB[0]) & (pos < BUB[1]))[0]
sets = np.asarray((called[:, rows] > 0).todense()).T
uniq, cnt = np.unique(sets, axis=0, return_counts=True)
print("\ncalled sets in the bubble:", [(int(u.sum()), int(c)) for u, c in zip(uniq, cnt)])
cset = uniq[np.argmax(cnt)]
founders_panel = meta["founders"].astype(str)
pools = pd.read_csv(f"{CM}/gen9.pools.csv")
pt = lib.pool_table()
pt = pt[pt.pool.isin(pools.pool)]
mass = {}
for pool, x in pt.groupby("pool"):
    w, H = [], []
    for _, s in x.iterrows():
        f = f"{lib.OUT}/{s.sampleid}_Chr5.h_per_chrom.npz"
        assert os.path.exists(f), f
        z = np.load(f, allow_pickle=True)
        assert np.array_equal(z["founders"].astype(str), founders_panel)
        H.append(z["Chr5"].astype(float)); w.append(s.flowerscollected)
    mass[pool] = float(np.average(np.array(H), axis=0, weights=w) @ cset)
pools["called_mass"] = pools.pool.map(mass)
assert pools.called_mass.notna().all()
gard = pools.groupby("site")[["called_mass"] + AXES].mean()     # axes are constant within a garden
M = pd.DataFrame([dict(axis=a, rho_pools=spearmanr(pools.called_mass, pools[a]).statistic,
                       rho_gardens=spearmanr(gard.called_mass, gard[a]).statistic) for a in AXES])
M.to_csv(f"{OUT}/called_mass_vs_axes.csv", index=False)
pools[["pool", "site", "called_mass"]].to_csv(f"{OUT}/called_mass_per_pool.csv", index=False)

pd.set_option("display.width", 240); pd.set_option("display.max_rows", 300); pd.set_option("display.max_columns", 40)
pd.set_option("display.float_format", lambda v: f"{v:.3g}")
print("\n== 0.30 scan vs production, shared rows, summed over 22 axes (rho = minimum over axes; a sanity check only)\n",
      C.groupby("cls").agg(rows=("rows", "first"), rows_prod=("rows_prod", "first"), rho_min=("rho", "min"), prod_hits=("prod_hits", "sum"),
                           kept_at_thr_prod=("kept_at_thr_prod", "sum"), kept_at_thr=("kept_at_thr", "sum"), new=("new_on_shared_at_thr", "sum")).to_string())
A = S.groupby(["cls", "stratum", "maf"]).agg(n=("n", "first"), lam_med=("lam", "median"), lam_max=("lam", "max"), hits=("hits", "sum"), regions_axis_sum=("regions", "sum")).reset_index()
A["hits_per_test"] = A.hits / (A.n * len(AXES))
A["regions_distinct"] = [len(hit_bins[(c, s, m)]) for c, s, m in zip(A.cls, A.stratum, A.maf)]
A.to_csv(f"{OUT}/strata_summary.csv", index=False)
print("\n== strata, 22 axes (context, nothing corrected; regions = distinct 100-kb bins with a hit; flc_* rows are one locus, not calibration estimates; '<.1' means .05-.1)\n",
      A.drop(columns="regions_axis_sum").to_string(index=False))
print("\n== FLC gene and rest of bubble, tests and hits\n",
      F.groupby(["cls", "region"]).agg(records=("rid", "nunique"), tests=("pval", "size"), hits=("sig", "sum"), records_hit=("sig", lambda s: F.loc[s.index[s], "rid"].nunique()),
                                       hits_at_thr_prod=("sig_at_thr_prod", "sum"), best_nlp=("nlp", "max")).to_string())
print("\n== bubble's best p vs 100-kb bins of the 76-78 stratum, best across 22 axes in both. A rank, not a p-value. Lead with "
      "frac_matched_stronger (bins with n/2 to 2n records); frac_bins_stronger and frac_as_large_stronger only bracket it\n", R.to_string(index=False))
print("\n== significant tests in the bubble, or passing production's threshold\n",
      F[F.sig | F.sig_at_thr_prod].sort_values("pval")[["cls", "region", "gene", "pos", "ref_len", "alt_len", "axis", "MAF", "n_called", "n_minor", "nlp", "thr", "thr_prod", "sig", "z"]].to_string(index=False))
b = F.sort_values("pval").groupby(["cls", "rid"], as_index=False).first().sort_values("pval")
print("\n== best test of each FLC-gene record (top 30)\n", b[b.region == "FLC gene"].head(30)[["cls", "pos", "ref_len", "alt_len", "axis", "MAF", "n_called", "n_minor", "nlp", "thr", "sig"]].to_string(index=False))
print("\n== best test of each SV event in the bubble\n", b[b.cls == "sv"][["pos", "ref_len", "alt_len", "gene", "axis", "MAF", "n_called", "n_minor", "nlp", "thr", "sig"]].to_string(index=False))
print("\n== called mass per pool (a wide spread means the frequencies rest on very different founder mass)\n", pools.called_mass.describe().to_string())
print("\n== called mass vs axes, Spearman, top 8 by gardens (30 gardens; pools are nested in gardens). A low rho does not clear the estimand\n",
      M.sort_values("rho_gardens", key=abs, ascending=False).head(8).to_string(index=False))
