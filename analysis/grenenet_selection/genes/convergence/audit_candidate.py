#!/usr/bin/env python
"""End-to-end audit of one candidate variant -- audit_gpx6.py + gpx6_rival_snps.py,
generalised to any store_row, with the checks the GPX6 run showed were missing.

  1  allele identity     panel records at the position; af_store rows sharing the key; is
                         this store_row the GEA-significant one (gen9-MAF rule)
  2  GEA records         every Bonferroni record of the candidate's own class run (SV or small-indel), lambda as
                         context. Genomic control deliberately NOT applied (memory raw-lfmm-over-wza-decision)
  3  frequency           p0 vs gen9 pool mean
  4  gene attribution    neighbours, strand, TSS distance, effect on every transcript; NMD
                         call for coding truncations
  5  climate gradient    garden-level r on the readable axis: the best axis when it is a bioclim variable, else the
                         strongest significant bioclim axis -- the axis the evidence sheet's panel A uses
  6  robustness          leave-one-garden-out range; without the garden-4 founder-sweep set
                         (4, 43, 45, 32); best axis once pc3 and bio15 are removed
  7  panel support       call rate vs same-class records within 1 Mb; repeat context of the
                         call from v2_layer_coding.csv (indels that change a repeat copy number
                         are the least reliable)
  8  rivals' mechanism   every SNP / non-SNP record within +-25 kb tracking the climate at
                         >= 85% of the candidate's |r|, same sign: transcript effect on any gene
                         (missense / nonsense for SNPs), target-gene promoter, ATAC, and FIMO
                         TF-site turnover for rivals in a promoter or an ATAC peak
  9  expression          carrier-vs-non-carrier test (v2_unit_evidence.csv) and cis-eQTL
                         (results/eqtl/cis_eqtl_all.csv) at the unit's tag SNP (v2/layer_eqtl)

Usage: python audit_candidate.py SYM [SYM ...] [--outdir DIR]
  SYM = any symbol with a results{lib.VSUF}/candidates/<SYM>.json written by candidate_dossier.py; the
  evidence fields come from the v2 list's tables by the json's unit (see resolve).
Writes results{lib.VSUF}/audit/<SYM>_audit.txt and _rivals.csv (KMATE_PANEL: every input is the panel version's, via
lib: V2_LIST, POOL_MATRICES, SV_ADAPTIVE, panel_vcf, GEA_TILE for the Bonferroni counts; cis-eQTL table shared).
env: kmate (+ the meme env's fimo). Compute node, ~3-10 min per candidate.
"""
from __future__ import annotations
import os, sys, io, contextlib
import numpy as np, pandas as pd, pysam
from scipy.stats import pearsonr, spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))
sys.path.insert(0, HERE)
import lib                                                       # noqa: E402
import axis_clusters as ac                                       # noqa: E402
import candidate_evidence as CE                                  # noqa: E402
import build_sv_hit_dossier as BD                                # noqa: E402
import tfbs_turnover as TF                                       # noqa: E402
import atac_overlap as AO                                        # noqa: E402
from coding_evidence import nmd_call                             # noqa: E402
from v2 import layer_eqtl as LE                                  # noqa: E402

OUT = lib.CONV_RESULTS               # results{lib.VSUF}: the panel version's (KMATE_PANEL)
AUD = f"{OUT}/audit"
PROJ = lib.PROJ
WIN, PAD, RIVAL_FRAC = 25_000, 400, 0.85
# the garden-4 founder-sweep set (gardens 4, 43, 45, 32); every one is still among the 30 gardens (site 33 excluded),
# checked in main() against the pool table
G4SET = [4, 43, 45, 32]
_BONF: dict = {}


def bonf(cls, axis):
    """-log10(0.05 / n tested) of one class x axis, counted from the GEA table exactly as build_gea_pool.sig_records does
    (MAF > 0.05, a block assigned). Replaces the hard-coded arch3 values (sv 5.605, smallindel 7.082: 20,134 / 603,630
    tests); arch3v2 tests 24,308 SV events / 649,971 short indels per axis."""
    if (cls, axis) not in _BONF:
        d = pd.read_csv(f"{lib.GEA_TILE}/lfmm_{cls}_gen9_{axis}.csv", usecols=["MAF", "block"])
        n = int(((d.MAF > 0.05) & d.block.notna() & (d.block.astype(str) != "")).sum())
        _BONF[(cls, axis)] = -np.log10(0.05 / n)
    return _BONF[(cls, axis)]
DROP_AXES = ["pc3", "bio15"]

# The hand-entered (gene, store_row, axis) dict of the frozen first list was retired on 2026-10-18: every audited gene
# needs results/candidates/<SYM>.json (candidate_dossier.py resolve). The name stays because neighbour_expression.py
# imports it.
CANDIDATES: dict = {}


def hdr(n, t):
    print(f"\n{'=' * 78}\n{n}. {t}\n{'=' * 78}")


CAND_DIR = f"{OUT}/candidates"       # per-gene configs written by candidate_dossier.py


def resolve(sym):
    """(gene, store_row, axis, E) for results/candidates/<sym>.json, the variant the gene's dossier figures draw.

    E holds the evidence fields the report prints, read from the v2 list by the json's `unit`: v2_unit_evidence.csv
    (the functional units), else v2_variants_classified.csv (every pool unit: GEA, region and
    gene fields only), else nothing (a unit outside the v2 pool). Fields a table does not carry are nan; ATAC bp and
    the gene's median expression are in neither. dist_tss is the distance to the nearest gene.
    """
    import json
    f = f"{CAND_DIR}/{sym}.json"
    if not os.path.exists(f):
        raise SystemExit(f"{sym}: no {f} (run candidate_dossier.py resolve {sym})")
    c = json.load(open(f))
    gene, row, axis, unit = c["gene"], c["store_row"], c.get("axis"), c.get("unit")
    if row is None:
        raise SystemExit(f"{sym}: the lead is a SNP; this audit is non-SNP only")
    u, src = pd.Series(dtype=object), "no v2 table (unit outside the v2 pool)"
    for t in ("v2_unit_evidence.csv", "v2_variants_classified.csv"):
        U = pd.read_csv(f"{lib.V2_LIST}/{t}", low_memory=False)
        hit = U[U.unit == unit] if unit is not None else U.iloc[:0]
        if len(hit):
            u, src = hit.iloc[0], t
            break
    g = lambda k: u[k] if k in u.index else np.nan
    e = pd.Series(dict(
        target_gene=gene, store_row=int(row), best_axis=axis or g("gea_best_axis"),
        chrom=c["chrom"], pos=int(c["pos"]), ref_len=int(c["ref_len"]), alt_len=int(c["alt_len"]),
        mode=g("region"), dist_tss=g("dist_to_gene"), atac_bp=np.nan, prom_genes=g("prom_genes"),
        gea_sig_clusters=g("gea_sig_clusters"), tfbs_lost=g("tfbs_lost"), tfbs_gained=g("tfbs_gained"),
        n_car_expr=g("n_car_expr"), n_ref_expr=g("n_ref_expr"), med_raw_car=g("med_raw_car"),
        med_raw_ref=g("med_raw_ref"), expr_fold=g("fold"), p_expr=g("p_gene"), p_expr_emp=g("p_emp"),
        gene_median_raw=np.nan), dtype=object)
    print(f"NOTE evidence fields from {src} unit {unit} (v2 list, cr50); fields that table does not carry, ATAC bp "
          f"and gene median expression are nan; dist_tss is distance to the nearest gene")
    return gene, int(row), e.best_axis, e


def alts_at(vf, chrom, pos, rl, al):
    """ALT sequences of every panel allele at pos with these REF/ALT lengths."""
    out = []
    for r in vf.fetch(chrom, pos - 1, pos):
        if r.pos == pos and len(r.ref) == rl:
            out += [(r.ref, a) for a in (r.alts or ()) if len(a) == al]
    return out


EVENTS_NPZ = f"{lib.SV_ADAPTIVE}/nonsnp_event_units.npz"          # the panel version's event units


def _event_index():
    """the Truvari-event units over the af_store non-SNP rows (an indel is its own unit) and row -> unit"""
    U = np.load(EVENTS_NPZ, allow_pickle=True)
    ip, ix = U["indptr"], U["indices"]
    unit_of = np.full(int(ix.max()) + 1, -1, np.int64)
    unit_of[ix] = np.repeat(np.arange(len(ip) - 1), np.diff(ip))
    return U, unit_of


def ev_members(U, u):
    return U["indices"][U["indptr"][u]:U["indptr"][u + 1]]


def ev_af(M, p0, mem):
    """an event's per-pool frequency and p0: the sums over its member records (disjoint carriers), capped at 1"""
    X = np.asarray(M[:, mem], dtype=np.float64)
    ok = np.isfinite(X).any(1)
    return np.where(ok, np.minimum(np.nansum(X, 1), 1.0), np.nan), float(min(p0[mem].sum(), 1.0))


def ev_site_means(M, p0, U, units, site, batch=300):
    """sites x units: per-garden mean change of each unit's (summed) frequency -- CE.site_means at event level.
    Units are read in batches, each from a freshly opened memmap that is closed afterwards: summing thousands of
    multi-record events touches scattered columns across the whole matrix, and one long-lived map kept ~70 GB
    resident (ERD7 calibration). Values are identical to a single read."""
    path = getattr(M, "filename", None)
    out = []
    for i in range(0, len(units), batch):
        ub = list(units[i:i + batch])
        mems = [ev_members(U, u) for u in ub]
        flat = np.concatenate(mems)
        starts = np.r_[0, np.cumsum([len(m) for m in mems])[:-1]]
        Mb = np.load(path, mmap_mode="r") if path else M
        order = np.argsort(flat, kind="stable")                      # read columns in file order
        X = np.empty((Mb.shape[0], len(flat)), dtype=np.float32)
        X[:, order] = np.asarray(Mb[:, flat[order]], dtype=np.float32)
        if path:
            del Mb
        fin = np.isfinite(X)
        sm = np.add.reduceat(np.where(fin, X, 0), starts, axis=1)
        anyf = np.add.reduceat(fin.astype(np.int32), starts, axis=1) > 0
        q = np.minimum(np.add.reduceat(p0[flat], starts), 1.0)
        out.append(pd.DataFrame(np.where(anyf, np.minimum(sm, 1.0), np.nan) - q[None, :], columns=ub))
    S = pd.concat(out, axis=1)
    S["site"] = site
    return S.groupby("site").mean()


def main(sym):
    gene, ROW, AX, E = resolve(sym)
    idx = np.load(f"{lib.AF_STORE}/index_nonsnp.npz", allow_pickle=True)
    CH, PS = idx["chrom"].astype(str), idx["pos"]
    RL, AL = idx["ref_len"], idx["alt_len"]
    CHROM, POS, REF_LEN, ALT_LEN = str(CH[ROW]), int(PS[ROW]), int(RL[ROW]), int(AL[ROW])
    size = ALT_LEN - REF_LEN
    PM = pd.read_csv(ac.POOLMETA); site = PM.site.values
    # arch3 pools were built (and the arch3 GEA fit) with site 33; every later panel version has none (asserted)
    assert lib.PANEL == "arch3" or not PM.site.astype(int).isin(lib.EXCLUDED_SITES).any(), "an excluded site (site 33) is in the pool table"
    A = ac.site_climate(); A.index = sorted(PM.site.astype(int).unique())
    assert set(G4SET) <= set(A.index), f"garden-4 set {G4SET} not all in the pool table's gardens"
    p0 = np.load(f"{lib.AF_STORE}/p0_nonsnp.npy")
    M = np.load(f"{lib.POOL_MATRICES}/pool_gen9_nonsnp_af.npy", mmap_mode="r")    # the same pools as ac.POOLMETA
    assert M.shape[0] == len(PM), f"pool matrix {M.shape[0]} rows vs pool table {len(PM)}"
    vcf = lib.panel_vcf(CHROM)                                         # the panel version's VCF
    vf = pysam.VariantFile(vcf)
    NF = len(vf.header.samples)                                        # founders in the panel (231)
    fa = pysam.FastaFile(TF.REF_FA)
    ref = {CHROM: fa.fetch(CHROM)}
    print(f"AUDIT {sym} ({gene})  store_row {ROW}  {CHROM}:{POS:,}  REF {REF_LEN} -> ALT "
          f"{ALT_LEN} ({size:+d} bp)  axis {AX}  mode {E['mode']}")
    UEV, UNIT_OF = _event_index()
    UNIT = int(UNIT_OF[ROW]); MEM = ev_members(UEV, UNIT)
    EV = len(MEM) > 1                    # a multi-record SV event: audit the event, as the GEA tested it
    if EV:
        print(f"EVENT AUDIT ({len(MEM)} records): unit {UNIT}. Frequencies, gradients and "
              f"rivals use the event (member frequencies summed, carriers / called unioned); allele and effect "
              f"checks use record {ROW}")

    # -- 1 ------------------------------------------------------------------------------
    hdr(1, "ALLELE IDENTITY")
    recs = [(len(r.ref), len(a)) for r in vf.fetch(CHROM, POS - 1, POS) if r.pos == POS
            for a in (r.alts or ())]
    print(f"  panel records at {CHROM}:{POS:,}: {len(recs)}  (ref_len, alt_len): {recs}")
    same = np.where((CH == CHROM) & (PS == POS) & (RL == REF_LEN) & (AL == ALT_LEN))[0]
    mafs = [float(np.nanmean(np.asarray(M[:, r], float))) for r in same]
    print(f"  af_store rows with this exact key: {list(same)}  gen9 means "
          f"{[round(m, 4) for m in mafs]}")
    G = pd.read_csv(f"{lib.V2_LIST}/gea_pool.csv")   # live cr50 pool
    g = G[(G.chrom == CHROM) & (G.pos == POS) & (G.ref_len == REF_LEN) & (G.alt_len == ALT_LEN)]
    if EV:
        tot = float(p0[MEM].sum())
        print(f"  event {UNIT}: {len(MEM)} member records (the GEA tests the event)")
        for m in MEM:
            nc, nk = CE.founder_support(vf, str(CH[m]), int(PS[m]), int(RL[m]), int(AL[m]))
            print(f"    row {m}  {CH[m]}:{int(PS[m]):,}  REF {int(RL[m])} ALT {int(AL[m])} "
                  f"({int(AL[m]) - int(RL[m]):+d} bp)  p0 {p0[m]:.4f} ({p0[m] / tot:.0%} of the event)  "
                  f"carriers {nc} (same-size alleles merged)" + ("   <- resolved record (allele / effect checks)" if m == ROW else ""))
        ge = G[G.unit == UNIT]
        if len(ge):
            aev, _ = ev_af(M, p0, MEM); muv = float(np.nanmean(aev))
            ok = abs(min(muv, 1 - muv) - float(ge.MAF.iloc[0])) < 1e-6
            print(f"  GEA unit MAF {float(ge.MAF.iloc[0]):.6f}; event (summed) gen9 MAF {min(muv, 1 - muv):.6f} -> "
                  f"{'MATCH' if ok else 'MISMATCH'}")
        else:
            print("  event unit not in the GEA pool")
    elif len(g):
        mu = mafs[list(same).index(ROW)]
        ok = abs(min(mu, 1 - mu) - float(g.MAF.iloc[0])) < 1e-6
        print(f"  GEA record MAF {float(g.MAF.iloc[0]):.6f}; store_row {ROW} MAF "
              f"{min(mu, 1 - mu):.6f} -> {'MATCH' if ok else 'MISMATCH -- wrong allele'}")
    else:
        print("  not in the GEA pool (GWAS-derived)")
    seqs = alts_at(vf, CHROM, POS, REF_LEN, ALT_LEN)
    print(f"  distinct ALT sequences with this length: {len({a for _, a in seqs})}"
          + ("  <- same-length alleles differ; effect below uses the first" if
             len({a for _, a in seqs}) > 1 else ""))

    # -- 2 ------------------------------------------------------------------------------
    hdr(2, "GEA RECORDS (raw p; inflation is context, NOT corrected for)")
    P = pd.read_csv(f"{lib.V2_LIST}/gea_pool_records.csv")
    CLS = "sv" if abs(size) > 50 else "smallindel"          # the candidate's own run; the pooled non-SNP run is not used
    p = (P[P.unit == UNIT] if EV else
         P[(P.chrom == CHROM) & (P.pos == POS) & (P.ref_len == REF_LEN) & (P.alt_len == ALT_LEN)])
    p = p[p.cls == CLS].copy()
    if len(p):
        p["bonf"] = [bonf(c, a) for c, a in zip(p.cls, p.axis)]
        p["cluster"] = p.axis.map(ac.AXIS_TO_CLUSTER) if hasattr(ac, "AXIS_TO_CLUSTER") else ""
        print(p[["cls", "axis", "nlp", "lam", "bonf"]].sort_values("nlp", ascending=False)
              .round(2).to_string(index=False))
        print(f"\n  {len(p)} records, {p.axis.nunique()} axes, clusters "
              f"{E.get('gea_sig_clusters', '')}; lambda {p.lam.min():.2f}-{p.lam.max():.2f}")
    else:
        print("  none")

    # -- 3 ------------------------------------------------------------------------------
    hdr(3, "FREQUENCY")
    if EV:
        a, P0 = ev_af(M, p0, MEM)
    else:
        a, P0 = np.asarray(M[:, ROW]), p0[ROW]
    mu = np.nanmean(a)
    print(f"  p0 = {P0:.4f}   gen9 pool mean = {mu:.4f}   net {mu - P0:+.4f}   "
          f"pools with data {int(np.isfinite(a).sum())}/{len(a)}")

    # -- 4 ------------------------------------------------------------------------------
    hdr(4, "GENE ATTRIBUTION AND EFFECT")
    Gn = lib.load_genes()
    vs, ve = POS, POS + REF_LEN - 1
    nb = Gn[(Gn.chrom == CHROM) & (Gn.end > vs - 15000) & (Gn.start < ve + 15000)].copy()
    nb["dist"] = np.where((nb.start <= ve) & (nb.end >= vs), 0,
                          np.minimum((nb.start - ve).abs(), (vs - nb.end).abs()))
    nb["tss"] = np.where(nb.strand == "+", nb.start, nb.end)
    nb["to_tss"] = np.where(nb.strand == "+", nb.tss - ve, vs - nb.tss)   # nearest edge; >0 = upstream
    print(nb.sort_values("dist")[["gene", "name", "start", "end", "strand", "dist", "to_tss"]]
          .head(5).to_string(index=False))
    iv, tx, by_gene = BD.load_tair_features()
    if seqs:
        r = pd.Series(dict(chrom=CHROM, pos=POS, ref_len=REF_LEN, alt_len=ALT_LEN))
        eff = BD.site_effect(r, seqs[0][1], ref, iv, tx, by_gene)
        print(f"\n  most severe effect: {eff['site_effect_gene']} {eff['site_tx']}: "
              f"{eff['site_feature']} -- {eff['protein_effect']}" if eff["site_feature"] else
              "\n  touches no transcript (upstream / intergenic)")
        for part in eff["isoform_effects"].split(" | ")[:6]:
            if part:
                print(f"    {part}")
        if eff["site_feature"] == "CDS:truncating" and (size % 3):
            nmd, note = nmd_call(tx[eff["site_tx"]], int(eff["mut_aa"]), size)
            print(f"  NMD predicted: {nmd}  ({note})")
    print(f"  prom_genes {E.get('prom_genes', '')}  dist_tss {E.dist_tss}")

    # -- 5 ------------------------------------------------------------------------------
    if not str(AX).startswith("bio"):                     # a PC: use the strongest significant bioclim axis instead
        bio = p[p.axis.str.startswith("bio")].sort_values("nlp")
        if len(bio): AX = bio.axis.iloc[-1]
    hdr(5, f"CLIMATE GRADIENT, per garden, on {AX}")
    D = pd.DataFrame({"site": site, "d": a - P0}).groupby("site").d.mean()
    c = A[AX].reindex(D.index)
    pr, pp = pearsonr(c, D); sr, sp = spearmanr(c, D)
    print(f"  gardens {len(D)};  Pearson r {pr:+.3f} (p={pp:.1e});  Spearman {sr:+.3f} "
          f"(p={sp:.1e});  gardens where it rose {int((D > 0).sum())}/{len(D)}")
    lo = sorted(D.index, key=lambda s: c[s])
    print("  per-garden change, coldest/lowest axis value first:")
    print("   " + "  ".join(f"{s}:{D[s]:+.3f}" for s in lo))

    # -- 6 ------------------------------------------------------------------------------
    hdr(6, "ROBUSTNESS")
    loo = np.array([pearsonr(c.drop(s), D.drop(s))[0] for s in D.index])
    print(f"  leave-one-garden-out r: {loo.min():+.3f} .. {loo.max():+.3f}  "
          f"(most influential garden {D.index[np.argmax(np.abs(loo - pr))]})")
    keep = ~D.index.isin(G4SET)
    r4, p4 = pearsonr(c[keep], D[keep])
    print(f"  without the garden-4 set {G4SET}: r {r4:+.3f} (p={p4:.1e}), n={int(keep.sum())}")
    Ga = ev_site_means(M, p0, UEV, [UNIT], site) if EV else CE.site_means(M, p0, np.array([ROW]), site)
    ra = CE.corr_axes(Ga, A).iloc[0]
    ra2 = ra.drop(DROP_AXES)
    print(f"  best axis of 22: {ra.abs().idxmax()} |r| {ra.abs().max():.3f};  without "
          f"{'+'.join(DROP_AXES)}: {ra2.abs().idxmax()} |r| {ra2.abs().max():.3f}")

    # -- 7 ------------------------------------------------------------------------------
    hdr(7, "PANEL SUPPORT AND CALL RELIABILITY")
    if EV:
        sys.path.insert(0, os.path.join(HERE, "v2"))
        import units as UNMOD                                    # noqa: E402
        _, car_m, cal_m = UNMOD.carrier_matrix([UNIT])
        n_car, n_cal = int(car_m[:, 0].sum()), int(cal_m[:, 0].sum())
        print(f"  (event mode: carriers / called = union over the {len(MEM)} member records; the comparison set "
              f"below is per record, so a union call rate reads high against it)")
    else:
        n_car, n_cal = CE.founder_support(vf, CHROM, POS, REF_LEN, ALT_LEN)
    cr = []
    for r in vf.fetch(CHROM, max(0, POS - 1_000_000), POS + 1_000_000):
        for al in (r.alts or ()):
            s = abs(len(al) - len(r.ref))
            if s == 0 or (s > 50) != (abs(size) > 50):
                continue
            gt = [r.samples[x].get("GT", (None,))[0] for x in r.samples]
            cr.append(np.mean([x is not None for x in gt]))
    cr = np.array(cr)
    klass = "SV (>50 bp)" if abs(size) > 50 else "indel (1-50 bp)"
    print(f"  carriers {n_car} / called {n_cal} of {NF} (call rate {n_cal / NF:.1%});  "
          f"{klass} records within 1 Mb: median {np.median(cr):.1%}, n={len(cr):,} -> "
          f"{100 * np.mean(cr < n_cal / NF):.1f}th pct")
    # repeat call of the unit's representative allele (v2_layer_coding.csv; its second `unit` column, read as
    # `unit.1`, is the repeat unit sequence)
    Rv = pd.read_csv(f"{lib.V2_LIST}/v2_layer_coding.csv", low_memory=False)
    rv = Rv[Rv.unit == UNIT]
    if len(rv) and np.isfinite(rv.unit_len.iloc[0]):
        x = rv.iloc[0]
        print(f"  repeat context (v2_layer_coding, representative allele): unit '{str(x['unit.1'])[:30]}' "
              f"(len {x.unit_len:.0f}); units changed {x.n_units_changed:.0f}; repeat_copy_change {x.repeat_copy_change}")
    if REF_LEN <= 60:
        s0 = ref[CHROM][POS - 16:POS + REF_LEN + 15]
        print(f"  reference context: {s0[:15].lower()}{s0[15:15 + REF_LEN].upper()}"
              f"{s0[15 + REF_LEN:].lower()}   ALT {seqs[0][1] if seqs else '?'}")

    # -- 8 ------------------------------------------------------------------------------
    # window correlations on the section-5 axis, for the rivals below (non-SNP units: SV events as events)
    win = np.where((CH == CHROM) & (np.abs(PS - POS) <= WIN))[0]
    if EV:
        wu = np.unique(UNIT_OF[win]); wu = wu[wu >= 0]
        q = np.array([min(float(p0[ev_members(UEV, u)].sum()), 1.0) for u in wu])
        wu = np.union1d(wu[np.minimum(q, 1 - q) > 0.05], [UNIT])
        rn = CE.corr_axes(ev_site_means(M, p0, UEV, wu, site), A[[AX]])[AX].values
        win = np.array([ROW if u == UNIT else int(UEV["rep"][u]) for u in wu])   # a unit is drawn by its representative
        me = rn[np.where(wu == UNIT)[0][0]]
    else:
        win = np.union1d(win[np.minimum(p0[win], 1 - p0[win]) > 0.05], [ROW])
        rn = CE.corr_axes(CE.site_means(M, p0, win, site), A[[AX]])[AX].values
        me = rn[np.where(win == ROW)[0][0]]
    Ms = np.load(f"{lib.POOL_MATRICES}/pool_gen9_snp_af.npy", mmap_mode="r")
    p0s = np.load(f"{lib.AF_STORE}/p0_snp.npy")
    i2 = np.load(f"{lib.AF_STORE}/index_snp.npz", allow_pickle=True)
    c2, q2 = i2["chrom"].astype(str), i2["pos"]
    s2 = np.where((c2 == CHROM) & (np.abs(q2 - POS) <= WIN))[0]
    s2 = s2[np.minimum(p0s[s2], 1 - p0s[s2]) > 0.05]
    rs = CE.corr_axes(CE.site_means(Ms, p0s, s2, site), A[[AX]])[AX].values
    hdr(8, f"RIVALS' MECHANISM: records within +-{WIN // 1000} kb at >= "
            f"{RIVAL_FRAC:.0%} of |r| = {abs(me):.3f}, same sign")
    thr = RIVAL_FRAC * abs(me)
    rv_s = s2[(np.sign(rs) == np.sign(me)) & (np.abs(rs) >= thr)]
    rv_n = win[(np.sign(rn) == np.sign(me)) & (np.abs(rn) >= thr) & (win != ROW)]
    T = pd.concat([pd.DataFrame({"kind": "snp", "pos": q2[rv_s], "ref_len": 1, "alt_len": 1,
                                 "r": rs[np.isin(s2, rv_s)]}),
                   pd.DataFrame({"kind": "nonsnp", "pos": PS[rv_n], "ref_len": RL[rv_n],
                                 "alt_len": AL[rv_n], "r": rn[np.isin(win, rv_n)]})],
                  ignore_index=True)
    g = Gn[Gn.gene == gene].iloc[0]
    tss = g.start if g.strand == "+" else g.end
    if not len(T):
        print("  NO variant in the window tracks the climate this well -- on its own haplotype "
              "this\n  candidate is the only marker, so there is nothing to compete with it.")
    peaks = AO.load_peaks()
    T["in_atac"] = (AO.peak_overlap(peaks, [CHROM] * len(T), T.pos.values,
                                    T.ref_len.values.astype(int))["in_atac"].values
                    if len(T) else pd.Series(dtype=bool))
    up = np.where(g.strand == "+", tss - T.pos, T.pos - tss)
    T["to_target_tss"] = up
    T["in_target_promoter"] = (up > 0) & (up <= lib.PROM_BP)          # the project promoter window (1 kb)
    T["in_target_body"] = T.pos.between(g.start, g.end)
    feats, effs, prom_any = [], [], []
    for t in T.itertuples():
        al = alts_at(vf, CHROM, int(t.pos), int(t.ref_len), int(t.alt_len))
        e = BD.site_effect(pd.Series(dict(chrom=CHROM, pos=int(t.pos), ref_len=int(t.ref_len),
                                          alt_len=int(t.alt_len))), al[0][1], ref, iv, tx,
                           by_gene) if al else None
        f = e["site_feature"] if e else ("no allele" if not al else "")
        txt = f"{e['site_effect_gene']}: {e['protein_effect']}" if e and e["site_feature"] else ""
        if t.kind == "snp" and f == "CDS:in-frame":
            k = int(str(e["protein_pos"]).split("/")[0]) - 1
            c0 = min(k, 10)
            f = "CDS:missense"
            txt = (f"{e['site_effect_gene']}: p.{e['wt_context'][c0]}{k + 1}"
                   f"{e['mut_context'][c0]} of {e['wt_aa']} aa")
        feats.append(f)
        effs.append(txt)
    T["feature"] = pd.Series(feats, index=T.index, dtype=object)
    T["effect"] = pd.Series(effs, index=T.index, dtype=object)
    coding = T.feature.astype(str).str.startswith("CDS") & ~T.feature.isin(["CDS:synonymous"])
    print(f"  {int((T.feature == 'no allele').sum())} rivals whose allele could not be read from the panel")
    scan = T.in_target_promoter | T.in_atac | T.feature.isin(["5'UTR"])
    tf = []
    for t in T.itertuples():
        if not scan[t.Index]:
            tf.append((np.nan, np.nan)); continue
        rec = pd.Series(dict(symbol=f"{sym}_rival_{t.pos}", target_gene=gene, chrom=CHROM,
                             pos=int(t.pos), ref_len=int(t.ref_len), alt_len=int(t.alt_len),
                             set="rival", ftier=""))
        with contextlib.redirect_stdout(io.StringIO()):
            res = TF.run_one(rec, PAD, 1e-4, TF.FIMO, fa)
        tf.append((res["n_lost"], res["n_gained"]) if res else (np.nan, np.nan))
    T["tfbs_lost"], T["tfbs_gained"] = zip(*tf) if tf else ([], [])
    T["any_tfbs_change"] = T[["tfbs_lost", "tfbs_gained"]].astype(float).fillna(0).sum(1) > 0
    T["protein_changing"] = coding
    os.makedirs(AUD, exist_ok=True)
    T.sort_values("r", key=np.abs, ascending=False).to_csv(f"{AUD}/{sym}_rivals.csv", index=False)
    for k in ("snp", "nonsnp"):
        t = T[T.kind == k]
        print(f"  {k:7s} rivals {len(t):4d}: in target promoter ({lib.PROM_BP // 1000} kb) {int(t.in_target_promoter.sum())}, "
              f"in target body {int(t.in_target_body.sum())}, ATAC {int(t.in_atac.sum())}, "
              f"TFBS change {int(t.any_tfbs_change.sum())}, protein-changing {int(t.protein_changing.sum())}")
    hot = T[T.protein_changing | T.any_tfbs_change | T.in_target_promoter]
    if len(hot):
        print("\n  rivals with any mechanism:")
        print(hot.sort_values("r", key=np.abs, ascending=False)
              [["kind", "pos", "ref_len", "alt_len", "r", "to_target_tss", "in_atac", "feature",
                "tfbs_lost", "tfbs_gained", "effect"]].head(25).to_string(index=False))
    print(f"\n  the candidate: mode {E['mode']}, dist_tss {E.dist_tss}, ATAC bp {E.atac_bp}, "
          f"TFBS lost/gained {E.tfbs_lost}/{E.tfbs_gained}")

    # -- 9 ------------------------------------------------------------------------------
    hdr(9, "EXPRESSION (1001T rosettes)")
    print(f"  carrier test: carriers {E.n_car_expr} vs non-carriers {E.n_ref_expr}; median raw "
          f"{E.med_raw_car} vs {E.med_raw_ref}; fold {E.expr_fold:.3f}; p {E.p_expr:.2e}; "
          f"lineage-control p_emp {E.p_expr_emp}; gene median raw {E.gene_median_raw}")
    tg = LE.tag_snp(UNIT)
    if tg is None:
        print("  no tag SNP for this unit (v2/layer_eqtl.tag_snp)")
    else:
        Q = pd.read_csv(f"{lib.CONV_RESULTS_SHARED}/eqtl/cis_eqtl_all.csv")   # panel-independent, shared
        q = Q[Q.gene == gene].reset_index(drop=True)
        o = LE.readout(q, tg["tag_pos"]) if len(q) else dict(eqtl_status="no_eqtl_scan_for_gene")
        print(f"  tag SNP {tg['tag_pos']:,} ({tg['tag_method']} {tg['tag_stat']:.3f}, "
              f"{tg['tag_pos'] - POS:+,} bp from the variant)")
        print("  cis-eQTL at the tag: " + ", ".join(f"{k} {v}" for k, v in o.items()))


if __name__ == "__main__":
    args = sys.argv[1:]
    if "--outdir" in args:              # e.g. a scratch dir for a validation run
        i = args.index("--outdir")
        AUD = args[i + 1]
        del args[i:i + 2]
    os.makedirs(AUD, exist_ok=True)
    for s in args:
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            main(s)
        open(f"{AUD}/{s}_audit.txt", "w").write(buf.getvalue())
        print(buf.getvalue(), flush=True)
