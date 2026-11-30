#!/usr/bin/env python
"""Do the GEA's top SNP peaks tag a dossier's lead variant? -> <dossier folder>/top_snp_ld.txt

For every dossier folder (dossier_paths, one per gene) whose lead is a non-SNP unit: the top SNP peaks of
results{lib.VSUF}/top_snp_by_axis.csv (top_snp_sv_neighbours.py: top 5 peaks per climate axis, >= 100 kb apart, the
panel's tile_cr50 SNP scan, raw LFMM p) that lie within LD_WIN of the lead's reference footprint, each with the founder
r2 between the peak SNP and the lead (founders called at both; the SNP's best record at a multiallelic position; the lead
as its unit, an SV event = union of its member records, units.carrier_matrix). Summary from the highest r2: STRONG
(>= 0.8) / moderate (0.3-0.8) / WEAK (< 0.3). A folder with no peak in the window gets no file; a top_snp_ld.txt left
there by an earlier run (another panel) is removed (dossier backups keep it).
Rebuilds the 2026-10-12 files (whose producer was not kept) with the same text layout.
Panel: KMATE_PANEL (lib). env: kmate. Compute node, a few min. Usage: python top_snp_ld.py [FOLDER ...]
"""
import os, sys, json, datetime
import numpy as np, pandas as pd, scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "v2")); sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import lib                                                       # noqa: E402
import dossier_paths as DP                                       # noqa: E402
import units as UN                                               # noqa: E402

LD_WIN = 20_000
TOPF = f"{lib.CONV_RESULTS}/top_snp_by_axis.csv"


def snp_geno(C, pos, cache={}):
    """[(carrier, called)] founder vectors of every SNP record at pos (founder order of the panel meta)."""
    if C not in cache:
        b = lib.var_pa_prefix(C); m = np.load(f"{b}.meta.npz", allow_pickle=True)
        cache[C] = (m, sp.load_npz(f"{b}.var_pa.npz").tocsc(), sp.load_npz(f"{b}.var_called.npz").tocsc())
    m, vp, vc = cache[C]
    js = np.flatnonzero((m["pos"] == pos) & (m["ref_len"] == 1) & (m["alt_len"] == 1))
    return m["founders"].astype(int), [(vp[:, j].toarray().ravel() > 0, vc[:, j].toarray().ravel() > 0) for j in js]


def r2(a, ca, b, cb):
    m = ca & cb
    if m.sum() < 20: return np.nan
    x, y = a[m].astype(float), b[m].astype(float)
    if x.std() == 0 or y.std() == 0: return np.nan
    return float(np.corrcoef(x, y)[0, 1] ** 2)


def one(folder, T):
    c = json.load(open(f"{folder}/candidate.json")); f = f"{folder}/top_snp_ld.txt"
    if c.get("unit") is None:
        return "SNP lead: skipped"
    ch, pos, rl, al = c["chrom"], int(c["pos"]), int(c["ref_len"]), int(c["alt_len"])
    lo, hi = pos, pos + rl - 1
    t = T[(T.chrom == ch) & (T.pos >= lo - LD_WIN) & (T.pos <= hi + LD_WIN)].copy()
    if not len(t):
        if os.path.lexists(f):
            os.remove(f); return "no peak within 20 kb: stale top_snp_ld.txt removed"
        return "no peak within 20 kb"
    fu, car, cal = UN.carrier_matrix([int(c["unit"])])
    fu = np.array([int(x) for x in fu]); ec, ek = car[:, 0].astype(bool), cal[:, 0].astype(bool)
    rows = []
    for r in t.itertuples():
        fs, recs = snp_geno(ch, int(r.pos))
        assert (fs == fu).all(), "founder order differs between the panel meta and the unit carrier matrix"
        v = [x for x in (r2(p_, c_, ec, ek) for p_, c_ in recs) if x == x]
        d = 0 if lo <= r.pos <= hi else min(abs(r.pos - lo), abs(r.pos - hi))
        gene = r.in_gene if isinstance(r.in_gene, str) and r.in_gene else f"near {r.nearest_gene} ({r.nearest_gene_bp / 1000:.1f} kb)"
        rows.append(dict(axis=r.axis, rank=int(r.rank), pos=int(r.pos), nlp=r.snp_nlp, bonf=bool(r.bonf), dist=d,
                         r2=max(v) if v else np.nan, gene=gene))
    R = pd.DataFrame(rows).sort_values("nlp", ascending=False)
    m = R.r2.max()
    what = "SV" if abs(al - rl) > lib.SV_MIN_BP else ("indel" if al != rl else "non-SNP lead")   # the lead's own class
    summ = ("no data (no peak SNP with enough founders called at both to compute r2)" if not np.isfinite(m) else
            f"STRONG (r2 >= 0.8): the SNP peak tags this {what}" if m >= 0.8 else
            "moderate (0.3 <= r2 < 0.8): partly tagged" if m >= 0.3 else f"WEAK (r2 < 0.3): the SNP peak does NOT tag this {what}")
    kind = f"{al - rl:+d} bp"
    txt = (f"Top SNP peaks of the GEA near this candidate's {what} ({ch}:{pos:,} {kind}), from genes/convergence/"
           f"{os.path.relpath(TOPF, HERE)}\n(top 5 SNP peaks per climate axis, >= 100 kb apart; tile_cr50{lib.VSUF} SNP scan, "
           f"raw LFMM p; panel {lib.PANEL}). Written {datetime.date.today()} by genes/convergence/top_snp_ld.py.\n"
           f"r2 = founder LD ({len(fu)} founders, those called at both) between the peak SNP and THIS folder's lead {what}"
           f"{' (event union)' if what == 'SV' else ''}.\n\nsummary: {summ}\n\n")
    for x in R.itertuples():
        txt += (f"  {x.axis:<5} rank {x.rank}  SNP {ch}:{x.pos:,}  -log10 p {x.nlp:.2f}"
                f"{'' if x.bonf else ' (below SNP Bonferroni)'}  {x.dist / 1000:.1f} kb from the {what}  r2 "
                f"{'n.a.' if not np.isfinite(x.r2) else f'{x.r2:.2f}'}  SNP gene: {x.gene}\n")
    if os.path.lexists(f): os.remove(f)                       # never in place (hard links / backups)
    open(f, "w").write(txt)
    return f"{len(R)} peaks, max r2 {m:.2f}"


def main(args):
    T = pd.read_csv(TOPF)
    folders = args or sorted(set(DP.dossier_folders().values()))
    for d in folders:
        print(f"{os.path.relpath(d, lib.GENES_DIR)}: {one(d.rstrip('/'), T)}", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
