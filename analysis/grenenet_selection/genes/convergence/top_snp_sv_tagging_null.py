#!/usr/bin/env python
"""Are the GEA's top SNP peaks in strong founder LD with an SV more often than matched random SNPs?

The question (defense chapter 3, positive selection). A top SNP peak can be a proxy for an SV: SNPs are genotyped
far better and are ~80x more numerous, so a climate-adaptive SV may surface as a SNP peak. Counting how many top SNPs
tag an SV means little on its own (A. thaliana selfs and LD is long), so the count is set against SNPs drawn at
random from the same scan, matched on frequency.

Peaks (per axis): the tile_cr50 SNP scan of the panel (lib.GEA_TILE, raw LFMM p, 30 gardens), ranked by p, picked
greedily with >= MIN_SEP between picks, TOP per axis (as top_snp_sv_neighbours.py, which uses TOP 5 / 100 kb).
Per SNP: the best founder r2 to any SV event whose REF footprint lies within +-LD_WIN of the SNP. Footprint =
[flank_left, flank_right - 1] of the catalog (the trimmed REF span plus its left anchor; an insertion = its anchor).
  SV events: sv_event_catalog.csv of the panel's SV layer (every insertion/deletion event >= 50 bp with >= 1 carrier),
  event genotype = union of its member records (carrier = carries any; called = called at any; as
  top_snp_sv_neighbours.Panel). Two event sets:
    'cr50'    events called in >= 50% of founders (the GEA's own call-rate floor), any frequency   <- main
    'tested'  events the SV GEA tested (in lfmm_sv_gen9_<axis>.csv)
  r2 over founders called at both, >= MIN_JOINT founders. A SNP = its own panel record (scan row -> panel column via
  the class-matrix records.csv `col`, row-aligned with the LFMM table; never a chrom:pos join), so a multiallelic
  position's untested sibling records do not lend it their r2.
Null: for every peak NDRAW SNPs from the same scan (MAF > 0.05, as the peaks), excluding +-MIN_SEP of any peak of the
axis, matched on
    'maf'          pool MAF bin (width 0.025)
    'maf_density'  pool MAF bin and the number of cr50 SV events within +-LD_WIN (0, 1-2, 3-5, 6-10, >10)
Replicate k = draw k of every peak, so each replicate is a peak-sized matched SNP set. Statistic: share of SNPs whose
best SV r2 >= R2_HI (0.8; also 0.5), and the mean best r2. Fold = observed / mean over replicates; one-sided empirical
p = (1 + #replicates >= observed) / (1 + NDRAW).

Outputs (lib.CONV_RESULTS/sv_vs_snp_positive/):
  tagging_peaks.csv     every peak with its best r2 per event set, the SV, its distance
  tagging_null.csv      every drawn null SNP (axis, peak id, draw, null type, best r2 per set)
  tagging_summary.csv   per axis x event set x null x threshold x top-N subset: observed, null mean, fold, p
Panel: KMATE_PANEL (lib). env: kmate. Compute node, batch (sbatch _submit_sv_vs_snp_positive.sh).
"""
import os, sys
import numpy as np, pandas as pd, scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))
import lib                                                       # noqa: E402

TILE, SA = lib.GEA_TILE, lib.SV_ADAPTIVE
OUT = f"{lib.CONV_RESULTS}/sv_vs_snp_positive"
AXES = ["pc1", "pc2", "pc3"]
TOP, MIN_SEP, LD_WIN = 100, 50_000, 20_000
NDRAW, MAF_BW, MIN_JOINT, CR_FLOOR = 100, 0.025, 20, 0.50
R2_HI = (0.8, 0.5)
SUBSETS = (25, 50, 100)
DENS_BINS = [-1, 0, 2, 5, 10, np.inf]
SEED = 20261112


def load_catalog():
    """SV event catalog with REF footprint [lo, hi] (catalog flanks), first record, and the cr50 / tested flags."""
    CAT = pd.read_csv(f"{SA}/sv_event_catalog.csv", usecols=["chrom", "pos", "kind", "size_bp", "n_called", "key",
                                                             "flank_left", "flank_right"])
    CAT["rec"] = CAT.key.str.split("|").str[1].astype(int)
    CAT["lo"], CAT["hi"] = CAT.flank_left.astype(np.int64), CAT.flank_right.astype(np.int64) - 1
    assert (CAT.hi >= CAT.lo).all(), "catalog flank_right <= flank_left"
    NF = len(np.load(f"{lib.var_pa_prefix('Chr1')}.meta.npz", allow_pickle=True)["founders"])
    E = np.load(f"{SA}/nonsnp_event_units.npz")
    tested = {}
    for ax in AXES:
        u = pd.read_csv(f"{TILE}/lfmm_sv_gen9_{ax}.csv", usecols=["unit"]).unit.to_numpy()
        tested[ax] = set(np.char.add(np.char.add(E["chrom"][u].astype(str), "|"), E["rec0"][u].astype(str)))
    assert all(tested[a] == tested[AXES[0]] for a in AXES), "SV GEA tests a different event set per axis"
    tested = tested[AXES[0]]
    CAT["cr50"] = CAT.n_called / NF >= CR_FLOOR
    CAT["tested"] = CAT.key.isin(tested)
    assert CAT.tested.sum() == len(tested), "a tested SV unit is missing from the event catalog"
    print(f"catalog {len(CAT)} events; cr50 {CAT.cr50.sum()}; tested {CAT.tested.sum()}", flush=True)
    return CAT


def scan_panel_cols(scan):
    """Panel column (within its chromosome) of every row of an LFMM SNP table, via the class-matrix records.csv:
    same row order as the LFMM table (asserted), `col` = index into the panel's SNP records concatenated Chr1..Chr5."""
    R = pd.read_csv(f"{lib.GEA_CLASS_MATRICES}/snp_gen9.records.csv", usecols=["chrom", "pos", "col"])
    assert len(R) == len(scan) and (R.chrom.to_numpy() == scan.chrom.to_numpy()).all() \
        and (R.pos.to_numpy() == scan.pos.to_numpy()).all(), "LFMM SNP table and records.csv rows differ"
    out = np.full(len(R), -1, np.int64); off = 0
    for C in ["Chr1", "Chr2", "Chr3", "Chr4", "Chr5"]:
        m = np.load(f"{lib.var_pa_prefix(C)}.meta.npz", allow_pickle=True)
        snp = np.flatnonzero((m["ref_len"] == 1) & (m["alt_len"] == 1))
        on = (R.chrom == C).to_numpy(); j = R.col.to_numpy()[on] - off
        assert (j >= 0).all() and (j < len(snp)).all(), f"{C}: records col outside the chromosome's SNP records"
        cols = snp[j]
        assert (m["pos"][cols] == R.pos.to_numpy()[on]).all(), f"{C}: records col points at another position"
        out[on] = cols; off += len(snp)
    assert (out >= 0).all()
    return out


def pair_r2(a, ca, EP, EC):
    """r2 of one founder vector `a` (called `ca`) with each row of EP (called EC), over founders called at both."""
    m = EC & ca[None, :]                                          # events x founders called at both
    n = m.sum(1)
    x = np.where(m, a[None, :].astype(float), 0.0); y = np.where(m, EP.astype(float), 0.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        mx, my = x.sum(1) / n, y.sum(1) / n
        cov = (x * y).sum(1) / n - mx * my
        vx, vy = (x * x).sum(1) / n - mx ** 2, (y * y).sum(1) / n - my ** 2
        r = cov ** 2 / (vx * vy)
    r[(n < MIN_JOINT) | (vx <= 1e-12) | (vy <= 1e-12)] = np.nan
    return np.minimum(r, 1.0)


def peaks(d):
    """Greedy independent peaks of a SNP scan (rows sorted by p)."""
    picked = []
    for r in d.nsmallest(50_000, "pval").itertuples():
        if all(not (r.chrom == q.chrom and abs(r.pos - q.pos) < MIN_SEP) for q in picked):
            picked.append(r)
        if len(picked) == TOP:
            break
    return pd.DataFrame([dict(chrom=r.chrom, pos=int(r.pos), pcol=int(r.pcol), MAF=r.MAF, pval=r.pval) for r in picked])


class Chrom:
    """Founder genotypes of one chromosome: SNP records by panel column, and every catalog SV event."""

    def __init__(self, C, cat):
        b = lib.var_pa_prefix(C)
        self.vp = sp.load_npz(f"{b}.var_pa.npz").tocsc(); self.vc = sp.load_npz(f"{b}.var_called.npz").tocsc()
        EM = np.load(f"{SA}/arch3_event_map.npz")
        rec, bub = EM[f"{C}_rec"], EM[f"{C}_bubble"]
        r2b = dict(zip(rec.tolist(), bub.tolist()))
        groups = pd.Series(rec).groupby(bub).apply(np.asarray).to_dict()
        cat = cat.sort_values("lo").reset_index(drop=True)
        P = np.zeros((len(cat), self.vp.shape[0]), bool); Cc = np.zeros_like(P)
        for i, r0 in enumerate(cat.rec.to_numpy()):
            cols = groups[r2b[int(r0)]]
            P[i] = np.asarray(self.vp[:, cols].sum(1)).ravel() > 0
            Cc[i] = np.asarray(self.vc[:, cols].sum(1)).ravel() > 0
        self.cat, self.EP, self.EC = cat, P, Cc
        self.ev_lo, self.ev_hi = cat.lo.to_numpy(), cat.hi.to_numpy()
        self.span = int((self.ev_hi - self.ev_lo).max()) if len(cat) else 0

    def snp_geno(self, col):
        return self.vp[:, col].toarray().ravel() > 0, self.vc[:, col].toarray().ravel() > 0

    def window(self, p):
        """Rows of the events whose footprint [lo, hi] overlaps [p - LD_WIN, p + LD_WIN] (ev_lo sorted; an event
        reaching the window starts no earlier than p - LD_WIN - the longest footprint)."""
        i0 = np.searchsorted(self.ev_lo, p - LD_WIN - self.span, "left")
        i1 = np.searchsorted(self.ev_lo, p + LD_WIN, "right")
        return i0 + np.flatnonzero(self.ev_hi[i0:i1] >= p - LD_WIN)

    def best(self, p, col, masks, geno=None):
        """{set: (best r2, event row)} of the SNP record at panel column `col` (position p) over the events of each set
        mask in the window. `geno` = its (carrier, called) founder vectors when already at hand."""
        w = self.window(p); res = {k: (np.nan, -1) for k in masks}
        if not len(w):
            return res
        a, ca = self.snp_geno(col) if geno is None else geno
        r2 = pair_r2(a, ca, self.EP[w], self.EC[w])
        for k, mk in masks.items():
            sel = mk[w] & np.isfinite(r2)
            if sel.any():
                j = np.flatnonzero(sel)[np.argmax(r2[sel])]
                res[k] = (float(min(r2[j], 1.0)), int(w[j]))
        return res


def main():
    os.makedirs(OUT, exist_ok=True)
    rng = np.random.default_rng(SEED)
    CAT = load_catalog()

    scans = {ax: pd.read_csv(f"{TILE}/lfmm_snp_gen9_{ax}.csv", usecols=["chrom", "pos", "MAF", "block", "pval"])
             for ax in AXES}
    for ax, d in scans.items():
        d["pcol"] = scan_panel_cols(d)                           # the row's own panel record (before any filter)
        scans[ax] = d[(d.MAF > 0.05) & d.block.notna()].reset_index(drop=True)
    PK = {ax: peaks(scans[ax]).assign(axis=ax) for ax in AXES}
    for ax in AXES:
        PK[ax]["rank"] = np.arange(1, len(PK[ax]) + 1)
        print(f"  {ax}: {len(PK[ax])} peaks, -log10 p {-np.log10(PK[ax].pval.iloc[0]):.2f} .. {-np.log10(PK[ax].pval.iloc[-1]):.2f}", flush=True)

    # SV density around every scan SNP (cr50 events overlapping +-LD_WIN). An event [lo, hi] overlaps [p-W, p+W] iff
    # lo <= p+W and hi >= p-W; since hi >= lo, #overlap = #(lo <= p+W) - #(hi < p-W), exact.
    cr = CAT[CAT.cr50]
    EV = {C: (np.sort(g.lo.to_numpy()), np.sort(g.hi.to_numpy())) for C, g in cr.groupby("chrom")}

    def density(chrom, p):
        lo, hi = EV.get(chrom, (np.array([]), np.array([])))
        p = np.asarray(p)
        return np.searchsorted(lo, p + LD_WIN, side="right") - np.searchsorted(hi, p - LD_WIN, side="left")

    # matching is genome-wide: draw first (positions only), then score every drawn SNP chromosome by chromosome
    draws = []
    for ax in AXES:
        d, pk = scans[ax], PK[ax]
        far = np.ones(len(d), bool); pp = d.pos.to_numpy(); chs = d.chrom.to_numpy()
        for r in pk.itertuples():
            far &= ~((chs == r.chrom) & (np.abs(pp - r.pos) < MIN_SEP))
        pool = d[far].copy()
        pool["maf_bin"] = (pool.MAF // MAF_BW).astype(int)
        pool["sv_density"] = 0
        for C, g in pool.groupby("chrom"):
            pool.loc[g.index, "sv_density"] = density(C, g.pos.to_numpy())
        pool["dbin"] = pd.cut(pool.sv_density, DENS_BINS, labels=False)
        pk = pk.assign(maf_bin=(pk.MAF // MAF_BW).astype(int),
                       sv_density=[int(density(r.chrom, r.pos)) for r in pk.itertuples()])
        pk["dbin"] = pd.cut(pk.sv_density, DENS_BINS, labels=False)
        PK[ax] = pk
        mb, db = pool.maf_bin.to_numpy(), pool.dbin.to_numpy()
        for r in pk.itertuples():
            for nl, ok in (("maf", mb == r.maf_bin), ("maf_density", (mb == r.maf_bin) & (db == r.dbin))):
                cand = pool.index[ok]
                if len(cand) < 50:
                    print(f"  WARNING {ax} peak {r.rank} null {nl}: only {len(cand)} matched SNPs", flush=True)
                take = rng.choice(cand, size=NDRAW, replace=len(cand) < NDRAW)
                draws.append(pd.DataFrame(dict(axis=ax, peak_rank=r.rank, draw=np.arange(NDRAW), null=nl,
                                               chrom=pool.chrom.loc[take].to_numpy(), pos=pool.pos.loc[take].to_numpy(),
                                               pcol=pool.pcol.loc[take].to_numpy(),
                                               MAF=pool.MAF.loc[take].to_numpy(),
                                               sv_density=pool.sv_density.loc[take].to_numpy())))
    D = pd.concat(draws, ignore_index=True)

    # score peaks and draws, one chromosome at a time
    P_all = pd.concat(PK.values(), ignore_index=True)
    for C in sorted(CAT.chrom.unique()):
        ch = Chrom(C, CAT[CAT.chrom == C])
        masks = {"cr50": ch.cat.cr50.to_numpy(), "tested": ch.cat.tested.to_numpy()}
        cache = {}
        def score(p, col):
            if col not in cache:
                cache[col] = ch.best(p, col, masks)
            return cache[col]
        for i in P_all.index[P_all.chrom == C]:
            res = score(int(P_all.at[i, "pos"]), int(P_all.at[i, "pcol"]))
            for k, (v, j) in res.items():
                P_all.at[i, f"r2_{k}"] = v
                if j >= 0:
                    e = ch.cat.iloc[j]
                    P_all.at[i, f"sv_{k}"] = e.key; P_all.at[i, f"sv_{k}_size"] = int(e.size_bp); P_all.at[i, f"sv_{k}_kind"] = e.kind
                    P_all.at[i, f"sv_{k}_dist"] = int(max(0, int(ch.ev_lo[j]) - P_all.at[i, "pos"], P_all.at[i, "pos"] - int(ch.ev_hi[j])))
        idx = D.index[D.chrom == C]
        vals = [score(int(p), int(c)) for p, c in zip(D.pos.loc[idx], D.pcol.loc[idx])]
        for k in masks:
            D.loc[idx, f"r2_{k}"] = [v[k][0] for v in vals]
        print(f"  {C}: {len(cache)} SNPs scored", flush=True)
        del ch

    P_all.to_csv(f"{OUT}/tagging_peaks.csv", index=False)
    D.to_csv(f"{OUT}/tagging_null.csv.gz", index=False)

    rows = []
    for ax in AXES:
        for es in ("cr50", "tested"):
            for nl in ("maf", "maf_density"):
                for top in SUBSETS:
                    o = P_all[(P_all.axis == ax) & (P_all["rank"] <= top)][f"r2_{es}"].fillna(0)
                    n = D[(D.axis == ax) & (D.null == nl) & (D.peak_rank <= top)]
                    rep = n.assign(v=n[f"r2_{es}"].fillna(0)).groupby("draw").v
                    for thr in R2_HI:
                        obs = float((o >= thr).mean()); nul = rep.apply(lambda s: (s >= thr).mean())
                        rows.append(dict(axis=ax, events=es, null=nl, top=top, stat=f"share_r2>={thr}", n_peaks=len(o),
                                         observed=obs, null_mean=nul.mean(), null_q025=nul.quantile(0.025),
                                         null_q975=nul.quantile(0.975), fold=obs / nul.mean() if nul.mean() > 0 else np.nan,
                                         p_emp=(1 + (nul >= obs).sum()) / (1 + len(nul))))
                    nul = rep.mean(); obs = float(o.mean())
                    rows.append(dict(axis=ax, events=es, null=nl, top=top, stat="mean_best_r2", n_peaks=len(o), observed=obs,
                                     null_mean=nul.mean(), null_q025=nul.quantile(0.025), null_q975=nul.quantile(0.975),
                                     fold=obs / nul.mean(), p_emp=(1 + (nul >= obs).sum()) / (1 + len(nul))))
    S = pd.DataFrame(rows)
    S.to_csv(f"{OUT}/tagging_summary.csv", index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500)
    print(S[(S.top == TOP)].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
