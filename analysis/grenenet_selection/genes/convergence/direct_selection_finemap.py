#!/usr/bin/env python
"""Direct (linkage-corrected) climate selection on SNPs, short indels and SV events: SuSiE-RSS on founder fitness slopes.

The question (defense chapter 3). A variant's total selection (its frequency change, the selection differential) is
the sum of its own effect and of the effects of every variant carried by the same founders; GrENE-net founders are
selfing lines, so over three generations selection acts on whole founder genotypes. The direct effect (the selection
gradient, Lande & Arnold 1983; genomic version Gompert et al. 2017 Mol Ecol) comes from a joint model of fitness on all
variants together. Here, per region, SuSiE-RSS (susieR::susie_rss on summary statistics) splits the signal among SNPs,
short indels and SV events.

Why summary statistics (2026-11-13, after the audit of the individual-level version): with no imputation (user decision)
an individual-level fit needs one founder set called at every variant, which dropped ~60% of the variants of a region,
SVs more than SNPs, and the region's own lead in 3 of 4 regions. SuSiE-RSS needs only (i) each variant's marginal
effect over the founders called at THAT variant and (ii) pairwise r over the founders called at BOTH variants, so no
founder or variant is dropped for another variant's missing call, and nothing is imputed.

Response, per founder (231) and climate axis: the OLS slope of its relative fitness y = log((h_end + eps)/(h_seed + eps))
(burden/results_arch3v2/fitness.csv, 30 gardens, site 33 excluded) on the gardens' standardized axis value
(lib.garden_climate), residualized on the top NPC founder genotype PCs (SNPs called in all 231, sampled evenly across
the genome).
Genotypes (founder carriers, panel var_pa / var_called): the GEA's tested variants. SNP and short-indel records via
the class-matrix records.csv `col` (an index into the af_store snp / nonsnp index = the panel's SNP / non-SNP records
concatenated Chr1..Chr5, asserted); SV events from the event unit's member records: carrier = carries any member;
called = carrier, or called at EVERY member (a founder called at only some members is not a sure non-carrier).
Eligible: called in >= MIN_CALLED founders (the GEA's own 50% floor) with >= MIN_CARRIERS carriers and non-carriers.
Marginal (per variant, over its called founders): slope b of the residual y on carrier status, its SE and z.
Regions per axis: greedy leads on marginal p over all classes, >= 2*HALF apart, TOP; every eligible variant within
+-HALF. R = pairwise-complete founder correlation (>= MIN_PAIR founders called at both; else 0), made positive
semi-definite by clipping eigenvalues at EIG_FLOOR and rescaling to unit diagonal. n = median called founders.
susie_rss(bhat, shat, R, n, var_y, L) -> PIP, 95% credible sets (min |r| >= 0.5), alpha, lead, lead effect (per carried
allele, slope of log fitness per SD of climate, given that the lead is causal).
Summary per axis x class: (a) PIP mass vs share of the region's variants; (b) alpha mass inside credible sets vs the
class's share of each credible set's region (the cleaner number, diffuse effects excluded); both with bootstrap over
regions; credible sets by the lead's class and lead effects, SV vs SNP / indel leads reweighted to the SV leads'
founder-MAF bins (NaN when there are no SV leads).
Outputs: lib.CONV_RESULTS/sv_vs_snp_positive/direct/. Panel: KMATE_PANEL (lib). env: kmate (+ r_env for susie_rss).
Batch: _submit_direct_selection.sh.
"""
import os, sys, json
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))
import lib                                                       # noqa: E402

OUT = f"{lib.CONV_RESULTS}/sv_vs_snp_positive/direct"
REG = f"{OUT}/regions"
CHROMS = ["Chr1", "Chr2", "Chr3", "Chr4", "Chr5"]
AXES = ["pc1", "pc2", "pc3"]
CLASSES = ["snp", "indel", "sv"]
NF = 231
NPC, NPC_SNPS, MIN_CARRIERS, MIN_CALLED, MIN_PAIR = 10, 30_000, 5, 116, 50
TOP, HALF, PROXY_WIN = 100, 50_000, 20_000
EIG_FLOOR = 1e-3
MAF_BINS = [0.05, 0.1, 0.2, 0.3, 0.5001]
NBOOT, SEED = 2000, 20261113


# ---------------------------------------------------------------- genotypes
def panel_cols(kind):
    """Panel (chrom, within-chromosome column) of every af_store record of `kind`, asserted against the af_store index."""
    I = np.load(f"{lib.AF_STORE}/index_{kind}.npz", allow_pickle=True)
    chrom = np.empty(len(I["pos"]), object); col = np.full(len(I["pos"]), -1, np.int64); off = 0
    for C in CHROMS:
        m = np.load(f"{lib.var_pa_prefix(C)}.meta.npz", allow_pickle=True)
        is_snp = (m["ref_len"] == 1) & (m["alt_len"] == 1)
        rec = np.flatnonzero(is_snp if kind == "snp" else ~is_snp)
        sl = slice(off, off + len(rec))
        assert (I["chrom"][sl].astype(str) == C).all() and (I["pos"][sl] == m["pos"][rec]).all() \
            and (I["ref_len"][sl] == m["ref_len"][rec]).all() and (I["alt_len"][sl] == m["alt_len"][rec]).all(), \
            f"af_store {kind} index != panel records on {C}"
        chrom[sl] = C; col[sl] = rec; off += len(rec)
    assert off == len(I["pos"])
    return chrom, col


def variant_tables():
    """Per class: DataFrame (chrom, pos, cols = panel columns within the chromosome, vid)."""
    sc, scol = panel_cols("snp"); nc, ncol = panel_cols("nonsnp")
    out = {}
    r = pd.read_csv(f"{lib.GEA_CLASS_MATRICES}/snp_gen9.records.csv", usecols=["chrom", "pos", "col"])
    assert (sc[r.col] == r.chrom.to_numpy()).all()
    out["snp"] = pd.DataFrame(dict(chrom=r.chrom, pos=r.pos, cols=[[c] for c in scol[r.col]]))
    r = pd.read_csv(f"{lib.GEA_CLASS_MATRICES}/smallindel_gen9.records.csv", usecols=["chrom", "pos", "col"])
    assert (nc[r.col] == r.chrom.to_numpy()).all()
    out["indel"] = pd.DataFrame(dict(chrom=r.chrom, pos=r.pos, cols=[[c] for c in ncol[r.col]]))
    s = pd.read_csv(f"{lib.GEA_TILE}/lfmm_sv_gen9_pc1.csv", usecols=["chrom", "pos", "unit"])
    E = dict(np.load(f"{lib.SV_ADAPTIVE}/nonsnp_event_units.npz"))
    mem = [E["indices"][E["indptr"][u]:E["indptr"][u + 1]] for u in s.unit.to_numpy()]
    assert all(len(m) and (nc[m] == c).all() for m, c in zip(mem, s.chrom.to_numpy()))
    out["sv"] = pd.DataFrame(dict(chrom=s.chrom, pos=s.pos, unit=s.unit, cols=[list(ncol[m]) for m in mem]))
    for k, v in out.items():
        v["cls"] = k; v["vid"] = [f"{k}:{i}" for i in range(len(v))]
    return out


class Geno:
    def __init__(self, C):
        b = lib.var_pa_prefix(C)
        self.vp = sp.load_npz(f"{b}.var_pa.npz").tocsc(); self.vc = sp.load_npz(f"{b}.var_called.npz").tocsc()
        self.founders = np.load(f"{b}.meta.npz", allow_pickle=True)["founders"].astype(str)

    def matrix(self, colsets):
        """Founders x variants: carrier, called (bool), carriers and non-carriers among the called. A multi-record event:
        carrier = any member; called = carrier or called at every member."""
        if all(len(c) == 1 for c in colsets):
            c = np.array([c[0] for c in colsets], dtype=np.int64)
            Cd = self.vc[:, c].toarray() > 0; P = (self.vp[:, c].toarray() > 0) & Cd
        else:
            P = np.empty((self.vp.shape[0], len(colsets)), bool); Cd = np.empty_like(P)
            for j, c in enumerate(colsets):
                pa = (self.vp[:, c].toarray() > 0) & (self.vc[:, c].toarray() > 0)
                car = pa.any(1); allc = (self.vc[:, c].toarray() > 0).all(1)
                P[:, j] = car; Cd[:, j] = car | allc
        return P, Cd, P.sum(0), (Cd & ~P).sum(0)


def eligible(Cd, ncar, nnon):
    return (Cd.sum(0) >= MIN_CALLED) & (ncar >= MIN_CARRIERS) & (nnon >= MIN_CARRIERS)


# ---------------------------------------------------------------- response / structure / statistics
def responses(founders):
    F = pd.read_csv(f"{lib.GEA}/burden/results{lib.VSUF}/fitness.csv", dtype={"founder": str})
    clim = lib.garden_climate()
    assert set(F.garden) == set(clim.index) and not set(F.garden) & lib.EXCLUDED_SITES and F.garden.nunique() == 30
    Y = F.pivot(index="founder", columns="garden", values="y").loc[founders]
    assert Y.notna().all().all()
    out = {}
    for a in AXES:
        x = clim.loc[Y.columns, a].to_numpy(float); x = (x - x.mean()) / x.std(ddof=0)
        out[a] = (Y.to_numpy() - Y.to_numpy().mean(1, keepdims=True)) @ x / (x ** 2).sum()
    return pd.DataFrame(out, index=founders)


def residualize(A, Z):
    D = np.column_stack([np.ones(len(A)), Z])
    return A - D @ np.linalg.lstsq(D, A, rcond=None)[0]


def masked_assoc(yv, P, Cd, npc):
    """Per column over its called founders: slope b of yv on carrier status, SE, z (from the t with n - 2 - npc df), p."""
    m = Cd.astype(float); n = m.sum(0)
    g = P.astype(float) * m; y = yv[:, None] * m
    with np.errstate(invalid="ignore", divide="ignore"):
        mg, my = g.sum(0) / n, y.sum(0) / n
        cov = (g * y).sum(0) / n - mg * my
        vg, vy = (g * g).sum(0) / n - mg ** 2, (y * y).sum(0) / n - my ** 2
        r = cov / np.sqrt(vg * vy); b = cov / vg
        df = np.maximum(n - 2 - npc, 1)
        t = r * np.sqrt(df / (1 - r ** 2))
        p = 2 * stats.t.sf(np.abs(t), df)
        z = np.sign(t) * stats.norm.isf(np.clip(p, 1e-300, 1) / 2)
        se = b / z
    return b, se, z, p


def pairwise_r(P, Cd):
    """Pairwise-complete founder correlation of binary carrier columns (founders called at both), and the pair counts."""
    A = (P & Cd).astype(float); M = Cd.astype(float)
    N = M.T @ M
    Sx = A.T @ M                                                   # [i, j]: carriers of i among founders called at j (and i)
    Sxy = A.T @ A
    with np.errstate(invalid="ignore", divide="ignore"):
        px, py = Sx / N, Sx.T / N
        cov = Sxy / N - px * py
        r = cov / np.sqrt(px * (1 - px) * py * (1 - py))
    r[(N < MIN_PAIR) | ~np.isfinite(r)] = 0.0
    np.fill_diagonal(r, 1.0)
    return np.clip(r, -1, 1), N


def make_psd(R):
    w, V = np.linalg.eigh((R + R.T) / 2)
    n_neg = int((w < EIG_FLOOR).sum())
    R2 = (V * np.maximum(w, EIG_FLOOR)) @ V.T
    d = np.sqrt(np.diag(R2))
    return R2 / d[:, None] / d[None, :], n_neg


# ---------------------------------------------------------------- prep
def prep():
    os.makedirs(REG, exist_ok=True)
    for f in os.listdir(REG):
        os.remove(os.path.join(REG, f))                              # no stale region files from an earlier run
    rng = np.random.default_rng(SEED)
    V = variant_tables()
    G = {C: Geno(C) for C in CHROMS}
    founders = G["Chr1"].founders
    assert all((G[C].founders == founders).all() for C in CHROMS) and len(founders) == NF
    Yraw = responses(founders)
    # structure PCs: SNPs called in all founders, sampled evenly over the genome (shuffled before truncation)
    snp = V["snp"]; cand = np.sort(rng.permutation(len(snp))[:NPC_SNPS * 8]); blocks = []
    for C in CHROMS:
        sel = cand[snp.chrom.to_numpy()[cand] == C]
        P, Cd, ncar, nnon = G[C].matrix(snp.cols.to_numpy()[sel])
        ok = Cd.all(0) & (ncar >= MIN_CARRIERS) & (nnon >= MIN_CARRIERS)
        blocks.append(P[:, ok].astype(float))
    Xs = np.concatenate(blocks, 1)
    Xs = Xs[:, rng.permutation(Xs.shape[1])[:NPC_SNPS]]
    Xs = (Xs - Xs.mean(0)) / Xs.std(0)
    U, S_, _ = np.linalg.svd(Xs, full_matrices=False)
    Q = U[:, :NPC]; ve = S_ ** 2 / (S_ ** 2).sum()
    print(f"structure PCs from {Xs.shape[1]} fully called SNPs; top {NPC} explain {ve[:NPC].round(3).tolist()}", flush=True)
    yres = pd.DataFrame(residualize(Yraw.to_numpy(), Q), index=founders, columns=AXES)
    Yraw.to_csv(f"{OUT}/founder_response_raw.csv"); yres.to_csv(f"{OUT}/founder_response.csv")
    marg, prox = [], []
    for C in CHROMS:
        part = []
        for cls in CLASSES:
            t = V[cls][V[cls].chrom == C]
            for a0 in range(0, len(t), 20_000):
                tt = t.iloc[a0:a0 + 20_000]
                P, Cd, ncar, nnon = G[C].matrix(tt.cols.to_list())
                row = dict(vid=tt.vid.to_numpy(), cls=cls, chrom=C, pos=tt.pos.to_numpy(), ncar=ncar, nnon=nnon,
                           ncalled=Cd.sum(0), ok=eligible(Cd, ncar, nnon))
                with np.errstate(invalid="ignore", divide="ignore"):
                    fm = ncar / Cd.sum(0)
                row["founder_maf"] = np.minimum(fm, 1 - fm)
                for a in AXES:
                    row[f"b_{a}"], row[f"se_{a}"], row[f"z_{a}"], row[f"p_{a}"] = masked_assoc(yres[a].to_numpy(), P, Cd, NPC)
                part.append(pd.DataFrame(row))
        Mc = pd.concat(part, ignore_index=True); marg.append(Mc)
        # proxy ceiling: every eligible SV event vs eligible scan SNPs within +-PROXY_WIN (founders called at both)
        oks = set(Mc.vid[Mc.ok])
        sv = V["sv"][(V["sv"].chrom == C) & V["sv"].vid.isin(oks)]
        sn = V["snp"][(V["snp"].chrom == C) & V["snp"].vid.isin(oks)]
        spos = sn.pos.to_numpy(); scol = np.array([c[0] for c in sn.cols], dtype=np.int64)
        Psv, Csv, _, _ = G[C].matrix(sv.cols.to_list())
        for i, (p, vid) in enumerate(zip(sv.pos.to_numpy(), sv.vid.to_numpy())):
            j0, j1 = np.searchsorted(spos, [p - PROXY_WIN, p + PROXY_WIN + 1])
            if j1 == j0:
                prox.append((vid, np.nan, 0)); continue
            cc = scol[j0:j1]
            SC = (G[C].vc[:, cc].toarray() > 0); SP = (G[C].vp[:, cc].toarray() > 0) & SC
            r, N = pairwise_r(np.column_stack([Psv[:, i], SP]), np.column_stack([Csv[:, i], SC]))
            r2 = r[0, 1:] ** 2; r2[N[0, 1:] < 20] = np.nan
            prox.append((vid, float(np.nanmax(r2)) if np.isfinite(r2).any() else np.nan, int(j1 - j0)))
        print(f"  {C}: marginal + proxy done", flush=True)
    M = pd.concat(marg, ignore_index=True)
    M.to_csv(f"{OUT}/marginal.csv.gz", index=False)
    print("eligible (GEA tested, >= 50% called, >= 5 carriers / non-carriers): " +
          ", ".join(f"{c} {int(M.ok[M.cls == c].sum())} of {int((M.cls == c).sum())}" for c in CLASSES), flush=True)
    pd.DataFrame(prox, columns=["vid", "best_snp_r2", "n_snps_window"]).to_csv(f"{OUT}/sv_proxy.csv", index=False)
    # regions per axis: every eligible variant within +-HALF of the lead; the lead is in by construction
    Mok = M[M.ok].copy()
    allv = pd.concat([V[c] for c in CLASSES], ignore_index=True).set_index("vid")
    manifest = []
    for a in AXES:
        picked = []
        for r in Mok.nsmallest(200_000, f"p_{a}").itertuples():
            if all(not (r.chrom == q[0] and abs(r.pos - q[1]) < 2 * HALF) for q in picked):
                picked.append((r.chrom, int(r.pos), r.cls, r.vid, getattr(r, f"p_{a}")))
            if len(picked) == TOP:
                break
        for k, (C, p, lcls, lvid, lp) in enumerate(picked, 1):
            w = Mok[(Mok.chrom == C) & (Mok.pos >= p - HALF) & (Mok.pos <= p + HALF)].reset_index(drop=True)
            assert lvid in set(w.vid)
            P, Cd, _, _ = G[C].matrix(allv.loc[w.vid, "cols"].to_list())
            R, N = pairwise_r(P, Cd)
            Rp, n_neg = make_psd(R)
            f = f"{REG}/{a}_{k:03d}"
            Rp.astype(np.float64).tofile(f"{f}.R.bin")
            w[["vid", "cls", "chrom", "pos", "founder_maf", "ncalled", f"b_{a}", f"se_{a}", f"z_{a}", f"p_{a}"]] \
                .rename(columns={f"b_{a}": "b", f"se_{a}": "se", f"z_{a}": "z", f"p_{a}": "p"}).to_csv(f"{f}.vars.csv", index=False)
            manifest.append(dict(axis=a, rank=k, chrom=C, lead_pos=p, lead_cls=lcls, lead_vid=lvid, lead_p=lp,
                                 n_var=len(w), n_eff=float(np.median(w.ncalled)), var_y=float(yres[a].var(ddof=1)),
                                 n_neg_eig=n_neg, min_pair=int(N.min()),
                                 **{f"n_{c}": int((w.cls == c).sum()) for c in CLASSES}, file=f))
        print(f"  {a}: {len(picked)} regions written", flush=True)
    R = pd.DataFrame(manifest); R.to_csv(f"{OUT}/regions.csv", index=False)
    print(R.groupby("axis")[["n_var", "n_snp", "n_indel", "n_sv", "n_neg_eig"]].median(), flush=True)
    json.dump(dict(npc=NPC, var_explained=ve[:NPC].tolist(), n_founders=NF), open(f"{OUT}/prep.json", "w"))


# ---------------------------------------------------------------- summarize
def _maf_w(maf, ref):
    bi, br = np.digitize(maf, MAF_BINS), np.digitize(ref, MAF_BINS)
    fr = np.bincount(br, minlength=len(MAF_BINS) + 1) / max(len(br), 1)
    fo = np.bincount(bi, minlength=len(MAF_BINS) + 1) / max(len(bi), 1)
    return np.where(fo[bi] > 0, fr[bi] / np.maximum(fo[bi], 1e-12), 0.0)


def _fold(obs, exp, rng):
    B = rng.integers(0, len(obs), size=(NBOOT, len(obs)))
    bf = obs[B].sum(1) / np.maximum(exp[B].sum(1), 1e-12)
    return obs.sum() / max(exp.sum(), 1e-12), np.quantile(bf, 0.025), np.quantile(bf, 0.975)


def summarize():
    rng = np.random.default_rng(SEED)
    R = pd.read_csv(f"{OUT}/regions.csv")
    rows_r, cs_all, missing = [], [], []
    for r in R.itertuples():
        if not os.path.exists(f"{r.file}.susie.csv"):
            missing.append(r.file); continue
        v = pd.read_csv(f"{r.file}.vars.csv"); s = pd.read_csv(f"{r.file}.susie.csv")
        assert (v.vid.to_numpy() == s.vid.to_numpy()).all(), r.file
        v = v.assign(pip=s.pip.to_numpy())
        conv = bool(pd.read_csv(f"{r.file}.fit.csv").converged.iat[0])
        share = {c: float((v.cls == c).mean()) for c in CLASSES}
        cs_alpha = {c: 0.0 for c in CLASSES}; n_cs = 0
        if os.path.exists(f"{r.file}.cs.csv"):
            cs = pd.read_csv(f"{r.file}.cs.csv").merge(v[["vid", "cls", "founder_maf"]], on="vid", how="left", validate="m:1")
            for cid, g in cs.groupby("cs"):
                n_cs += 1
                mass = {c: float(g.alpha[g.cls == c].sum()) for c in CLASSES}
                for c in CLASSES:
                    cs_alpha[c] += mass[c]
                ld = g[g.is_lead.astype(bool)].iloc[0]
                cs_all.append(dict(axis=r.axis, rank=r.rank, converged=conv, cs=cid, size=len(g),
                                   purity=float(g.purity.iat[0]), **{f"mass_{c}": mass[c] for c in CLASSES},
                                   lead=ld.vid, lead_cls=ld.cls, lead_alpha=float(ld.alpha),
                                   lead_share_of_cs=mass[ld.cls] / sum(mass.values()),
                                   lead_effect=float(ld.lead_effect), lead_maf=float(ld.founder_maf)))
        rows_r.append(dict(axis=r.axis, rank=r.rank, converged=conv, n_var=len(v), n_cs=n_cs,
                           **{f"share_{c}": share[c] for c in CLASSES},
                           **{f"pip_{c}": float(v.pip[v.cls == c].sum()) for c in CLASSES}, pip_total=float(v.pip.sum()),
                           **{f"csalpha_{c}": cs_alpha[c] for c in CLASSES}))
    if missing:
        print(f"WARNING {len(missing)} regions without a fit: {missing[:5]}", flush=True)
    RR = pd.DataFrame(rows_r); CS = pd.DataFrame(cs_all)
    RR.to_csv(f"{OUT}/susie_regions.csv", index=False); CS.to_csv(f"{OUT}/susie_cs.csv", index=False)
    print(f"regions fitted {len(RR)}, converged {int(RR.converged.sum())}; credible sets {len(CS)}", flush=True)
    RR = RR[RR.converged]
    rows = []
    for a, g in RR.groupby("axis"):
        cs_tot = g[[f"csalpha_{c}" for c in CLASSES]].sum(1).to_numpy()
        for c in CLASSES:
            f1, lo1, hi1 = _fold(g[f"pip_{c}"].to_numpy(), g[f"share_{c}"].to_numpy() * g.pip_total.to_numpy(), rng)
            f2, lo2, hi2 = _fold(g[f"csalpha_{c}"].to_numpy(), g[f"share_{c}"].to_numpy() * cs_tot, rng)
            led = CS[(CS.axis == a) & (CS.lead_cls == c) & CS.converged] if len(CS) else CS
            rows.append(dict(axis=a, cls=c, n_regions=len(g), share_of_variants=float(g[f"share_{c}"].mean()),
                             pip_fold=f1, pip_fold_lo=lo1, pip_fold_hi=hi1,
                             cs_alpha=float(g[f"csalpha_{c}"].sum()), cs_expected=float((g[f"share_{c}"] * cs_tot).sum()),
                             cs_fold=f2, cs_fold_lo=lo2, cs_fold_hi=hi2,
                             n_cs=int(g.n_cs.sum()), cs_led=len(led),
                             median_abs_lead_effect=float(led.lead_effect.abs().median()) if len(led) else np.nan))
    S = pd.DataFrame(rows); S.to_csv(f"{OUT}/summary.csv", index=False)
    eff = []
    if len(CS):
        C2 = CS[CS.converged]
        sv = C2[C2.lead_cls == "sv"]
        for lab, cls, matched in (("sv", "sv", False), ("snp", "snp", False), ("snp_maf_matched_to_sv", "snp", True),
                                  ("indel", "indel", False), ("indel_maf_matched_to_sv", "indel", True)):
            d = C2[C2.lead_cls == cls]; y = d.lead_effect.abs().to_numpy()
            if matched and not len(sv):
                eff.append(dict(group=lab, n=len(y), note="no SV-led credible set: no matching reference")); continue
            w = _maf_w(d.lead_maf.to_numpy(), sv.lead_maf.to_numpy()) if matched else np.ones(len(y))
            if not len(y) or w.sum() == 0:
                eff.append(dict(group=lab, n=len(y))); continue
            B = rng.integers(0, len(y), size=(NBOOT, len(y)))
            bs = (w[B] * y[B]).sum(1) / np.maximum(w[B].sum(1), 1e-12)
            eff.append(dict(group=lab, n=len(y), mean_abs_effect=float((w * y).sum() / w.sum()),
                            lo=np.quantile(bs, 0.025), hi=np.quantile(bs, 0.975), median_abs_effect=float(np.median(y))))
    E = pd.DataFrame(eff); E.to_csv(f"{OUT}/lead_effects.csv", index=False)
    PX = pd.read_csv(f"{OUT}/sv_proxy.csv")
    pr = dict(n=len(PX), r2_ge_095=float((PX.best_snp_r2 >= 0.95).mean()), r2_ge_08=float((PX.best_snp_r2 >= 0.8).mean()),
              r2_lt_05=float((PX.best_snp_r2 < 0.5).mean()), r2_nan=float(PX.best_snp_r2.isna().mean()),
              median=float(PX.best_snp_r2.median()))
    json.dump(pr, open(f"{OUT}/sv_proxy_summary.json", "w"), indent=1)
    pd.set_option("display.width", 250)
    print("SV proxy ceiling:", pr); print(S.round(3).to_string(index=False)); print(E.round(4).to_string(index=False))
    if len(CS):
        print(CS.groupby(["axis", "lead_cls"]).size().unstack(fill_value=0))


if __name__ == "__main__":
    {"prep": prep, "summarize": summarize}[sys.argv[1]]()
