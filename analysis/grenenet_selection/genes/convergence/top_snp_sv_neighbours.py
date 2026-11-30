#!/usr/bin/env python
"""Top SNP peaks per climate axis, the gene each falls in, and the SVs around it -- including SVs the GEA never tested.

Why: SNPs are genotyped far better than SVs (sv-panel-support asymmetry), so a strong SNP peak can be a proxy for an
SV that the GEA dropped -- below the 50% founder call-rate floor or the 0.05 MAF floor. For each peak this reports the
nearest SV event and the SV event in strongest founder LD with the SNP, over ALL SV events in the panel (the Truvari
event catalog), with whether the GEA tested it and, if not, why.

Peaks (per axis, tile_cr50 SNP scan, raw LFMM p, MAF > 0.05 and a block, as the GEA): SNPs ranked by p, picked greedily
with >= MIN_SEP between picks, TOP per axis; `bonf` says whether the peak clears the SNP Bonferroni (0.05 / n).
Gene: the TAIR10 gene whose body contains the SNP (all of them), else the nearest gene and its distance; symbols from
plot_atac.gene_symbols (cached UniProt).
SVs (sv_event_catalog.csv: every insertion/deletion EVENT with >= 1 carrier; key = Chr|first panel record):
  nearest_sv   the event closest to the SNP (REF footprint distance)
  best_ld_sv   within +-LD_WIN, the event with the highest r2 to the SNP across founders called at both
  for each: size, founder call rate (n_called / 231), founder MAF of the event, tested_in_gea (its unit is in the
  tile_cr50 SV scan), why_untested (call rate < 0.50 / MAF < 0.05 / both / other), and its GEA -log10 p on the axis.
Founder genotypes: panel/arch3 var_pa / var_called (231 founders). An event's carrier = carries any member record;
called = called at any member (union rule). The SNP's founder genotype: every SNP record at that position (2.14% of
positions are multiallelic) -- the r2 reported is the best over them, `snp_multiallelic` flags it.

Panel (KMATE_PANEL): tile, SV layer and founder matrices from lib. Writes results{lib.VSUF}/top_snp_by_axis.csv. env: kmate. Compute node (reads 22 x 1.8M-row SNP tables + panel matrices).
"""
import os, sys
import numpy as np, pandas as pd, scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
GEA = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE); sys.path.insert(0, GEA)
import lib                                                       # noqa: E402

TILE = lib.GEA_TILE                                   # tile_cr50{lib.VSUF} (KMATE_PANEL)
SA = lib.SV_ADAPTIVE                                  # the panel version's SV layer (event catalog, units, event map)
AXES = [f"bio{i}" for i in range(1, 20)] + ["pc1", "pc2", "pc3"]
TOP, MIN_SEP, LD_WIN = 5, 100_000, 20_000
NF = len(np.load(f"{lib.var_pa_prefix('Chr1')}.meta.npz", allow_pickle=True)["founders"])   # 231


def peaks():
    out = []
    for ax in AXES:
        d = pd.read_csv(f"{TILE}/lfmm_snp_gen9_{ax}.csv", usecols=["chrom", "pos", "MAF", "block", "pval"])
        d = d[(d.MAF > 0.05) & d.block.notna()]
        bonf = 0.05 / len(d)
        d = d.nsmallest(20000, "pval")
        picked = []
        for r in d.itertuples():
            if all(not (r.chrom == q.chrom and abs(r.pos - q.pos) < MIN_SEP) for q in picked):
                picked.append(r)
            if len(picked) == TOP:
                break
        out += [dict(axis=ax, rank=k + 1, chrom=r.chrom, pos=int(r.pos), snp_maf_pool=r.MAF, snp_nlp=-np.log10(r.pval),
                     bonf=bool(r.pval < bonf)) for k, r in enumerate(picked)]
        print(f"  {ax}: top peak -log10 p {out[-TOP]['snp_nlp']:.2f}", flush=True)
    return pd.DataFrame(out)


def genes_at(P):
    G = lib.load_genes().drop_duplicates("gene")
    ins, near, dist = [], [], []
    for r in P.itertuples():
        g = G[G.chrom == r.chrom]
        inside = list(g[(g.start <= r.pos) & (g.end >= r.pos)].gene)
        dd = np.minimum((g.start - r.pos).abs(), (g.end - r.pos).abs())
        k = dd.idxmin()
        ins.append(inside); near.append(g.gene[k]); dist.append(0 if inside else int(dd[k]))
    need = sorted({x for l in ins for x in l} | set(near))       # symbols only for the genes reported (UniProt, cached)
    try:
        import plot_atac as PA; SYM = PA.gene_symbols(need)
    except Exception:                                            # noqa: BLE001
        SYM = {}
    name = lambda g: f"{SYM.get(g) or g} ({g})" if SYM.get(g) else g   # noqa: E731
    P["in_gene"] = [";".join(name(x) for x in l) for l in ins]
    P["nearest_gene"], P["nearest_gene_bp"] = [name(x) for x in near], dist
    return P


class Panel:
    def __init__(self, C):
        b = lib.var_pa_prefix(C)                                  # the panel version's founder matrices
        m = np.load(f"{b}.meta.npz", allow_pickle=True)
        self.pos, self.rl, self.al = m["pos"].astype(np.int64), m["ref_len"].astype(np.int64), m["alt_len"].astype(np.int64)
        self.vp = sp.load_npz(f"{b}.var_pa.npz").tocsc(); self.vc = sp.load_npz(f"{b}.var_called.npz").tocsc()
        EM = np.load(f"{SA}/arch3_event_map.npz")
        self.rec, self.bub = EM[f"{C}_rec"], EM[f"{C}_bubble"]

    def geno(self, cols):
        """(carrier, called) founder vectors for the union of panel columns `cols`."""
        p = np.asarray(self.vp[:, cols].sum(1)).ravel() > 0
        c = np.asarray(self.vc[:, cols].sum(1)).ravel() > 0
        return p, c

    def event_cols(self, first_rec):
        b = self.bub[np.flatnonzero(self.rec == first_rec)[0]]
        return self.rec[self.bub == b]


def r2(a, ca, b, cb):
    m = ca & cb
    if m.sum() < 20: return np.nan
    x, y = a[m].astype(float), b[m].astype(float)
    if x.std() == 0 or y.std() == 0: return np.nan
    return float(np.corrcoef(x, y)[0, 1] ** 2)


def main():
    P = genes_at(peaks())
    CAT = pd.read_csv(f"{SA}/sv_event_catalog.csv", usecols=["chrom", "pos", "kind", "size_bp", "n_carriers", "n_called", "key"])
    CAT["rec"] = CAT.key.str.split("|").str[1].astype(int)
    # tested units -> catalog key (chrom|rec0), and their p on every axis
    E = np.load(f"{SA}/nonsnp_event_units.npz")
    SVP = {}
    for ax in AXES:
        d = pd.read_csv(f"{TILE}/lfmm_sv_gen9_{ax}.csv", usecols=["unit", "pval"])
        k = np.char.add(np.char.add(E["chrom"][d.unit.to_numpy()].astype(str), "|"), E["rec0"][d.unit.to_numpy()].astype(str))
        SVP[ax] = pd.Series(-np.log10(d.pval.to_numpy()), index=k)
    tested = set(SVP[AXES[0]].index)
    rows = []
    for C, sub in P.groupby("chrom"):
        PN = Panel(C); cat = CAT[CAT.chrom == C]
        for r in sub.itertuples():
            js = np.flatnonzero((PN.pos == r.pos) & (PN.rl == 1) & (PN.al == 1))
            sn = [PN.geno([j]) for j in js]
            w = cat[(cat.pos + cat.size_bp >= r.pos - LD_WIN) & (cat.pos <= r.pos + LD_WIN)].copy()
            out = r._asdict(); out.pop("Index"); out["snp_multiallelic"] = len(js) > 1
            if len(sn):
                ps, cs = sn[0]
                out["snp_call_rate"] = cs.mean()
            def describe(e, tag, r2v):
                ep, ec = PN.geno(PN.event_cols(int(e.rec)))
                cr = ec.mean(); f = ep[ec].mean() if ec.any() else np.nan; maf = min(f, 1 - f) if f == f else np.nan
                is_t = e.key in tested
                why = "" if is_t else ("call rate < 0.50 & MAF < 0.05" if cr < 0.5 and maf < 0.05 else
                                       "call rate < 0.50" if cr < 0.5 else "MAF < 0.05" if maf < 0.05 else "other")
                out.update({f"{tag}_pos": int(e.pos), f"{tag}_kind": e.kind, f"{tag}_size": int(e.size_bp),
                            f"{tag}_dist": int(max(0, e.pos - r.pos, r.pos - (e.pos + e.size_bp))),
                            f"{tag}_call_rate": round(cr, 3), f"{tag}_maf": round(maf, 3), f"{tag}_r2": r2v,
                            f"{tag}_tested": is_t, f"{tag}_why_untested": why,
                            f"{tag}_gea_nlp": round(float(SVP[r.axis].get(e.key, np.nan)), 2)})
            if not len(w):
                rows.append(out); continue
            w["dist"] = np.maximum.reduce([np.zeros(len(w)), w.pos - r.pos, r.pos - (w.pos + w.size_bp)])
            r2s = []
            for e in w.itertuples():
                ep, ec = PN.geno(PN.event_cols(int(e.rec)))
                r2s.append(max([r2(ps_, cs_, ep, ec) for ps_, cs_ in sn] or [np.nan], key=lambda v: -1 if v != v else v))
            w["r2"] = r2s
            n = w.sort_values("dist").iloc[0]; describe(n, "nearest_sv", n.r2)
            b = w.dropna(subset=["r2"]).sort_values("r2", ascending=False)
            if len(b): describe(b.iloc[0], "best_ld_sv", b.iloc[0].r2)
            rows.append(out)
        print(f"  {C} done", flush=True)
    R = pd.DataFrame(rows).sort_values(["axis", "rank"], key=lambda s: s.map({a: i for i, a in enumerate(AXES)}) if s.name == "axis" else s)
    os.makedirs(lib.CONV_RESULTS, exist_ok=True)
    R.to_csv(f"{lib.CONV_RESULTS}/top_snp_by_axis.csv", index=False)
    pd.set_option("display.width", 300); pd.set_option("display.max_colwidth", 40); pd.set_option("display.max_rows", 200)
    cols = ["axis", "rank", "chrom", "pos", "snp_nlp", "bonf", "in_gene", "nearest_gene", "nearest_gene_bp",
            "nearest_sv_dist", "nearest_sv_size", "nearest_sv_kind", "nearest_sv_tested", "best_ld_sv_r2", "best_ld_sv_size",
            "best_ld_sv_dist", "best_ld_sv_call_rate", "best_ld_sv_maf", "best_ld_sv_tested", "best_ld_sv_why_untested",
            "best_ld_sv_gea_nlp"]
    print(R[[c for c in cols if c in R]].round(3).to_string(index=False))
    hi = R[R.best_ld_sv_r2 >= 0.8]
    print(f"\n{len(R)} peaks; best-LD SV r2 >= 0.8 for {len(hi)}; of those untested by the GEA: "
          f"{int((~hi.best_ld_sv_tested.astype(bool)).sum())} ({hi[~hi.best_ld_sv_tested.astype(bool)].best_ld_sv_why_untested.value_counts().to_dict()})")


if __name__ == "__main__":
    main()
