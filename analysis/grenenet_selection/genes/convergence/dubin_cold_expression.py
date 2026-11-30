#!/usr/bin/env python
"""Does a candidate's expression depend on the variant in the COLD? -- Dubin et al. 2015 (eLife; GEO GSE54680).

RNA-seq of whole rosettes (9-leaf stage) of ~160 Swedish accessions grown at 10 C and at 16 C. The 1001T carrier test
(expr.png) is one standard temperature; this asks whether the carrier difference appears, grows or flips in the cold.

Only 29 founders are in the Dubin set, so the variant is carried to the other Swedish accessions by a PROXY: the 1001G
SNP (data/eqtl/1001gbi) within +-50 kb with the highest r2 to the variant's carrier split in the founders
(carrier_expression_test.carriers_for -- the event union, as expr.png and flowering.png). The proxy is used only at
r2 >= 0.8; its concordance with the true carrier split in the overlapping founders is printed as the check that LD
in Sweden matches LD in the founders.

Phenotypes: log2(CPM + 1) at 10 C, at 16 C, and the cold response (10 C - 16 C, accessions grown at both). CPM from
raw counts (library = all counts in the sample's table). An accession with 0 counts for the gene is kept at 0 (rule of
2026-10-13: a raw 0 is real non-expression).
Tests per phenotype, as flowering_time_test:
  raw     Mann-Whitney, proxy genotype
  LMM     kinship LMM (flowering_time_test.LMM); kinship from ~50k genome-wide 1001G SNPs in these accessions
  p_emp   the same LMM on those genome-wide SNPs at matched carrier-like frequency (+-0.1): share at least as strong

Usage: PY dubin_cold_expression.py SYM|FOLDER [...]   -> <candidate folder>/cold_expression.{png,pdf,csv}
Data: data/dubin2015/raw/GSM*_s<accession>_<10C|16C>_expression_table.txt.gz (GSE54680, downloaded 2026-10-12).
env: kmate (+ gwas_tools plink2). Compute node, a few minutes (the genome-wide SNP set is cached).
"""
import os, re, sys, json, gzip, subprocess
import numpy as np, pandas as pd, pysam
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import plot_theme as TH                                          # noqa: E402
import carrier_expression_test as CT                             # noqa: E402
from flowering_time_test import LMM                              # noqa: E402
from dapseq_binding import find_folder                           # noqa: E402

TH.apply()
PROJ = CT.PROJ
DUB = f"{PROJ}/data/dubin2015/raw"
BFILE = f"{PROJ}/data/eqtl/1001gbi"
PLINK2 = "/global/home/users/tbellg/miniforge3/envs/gwas_tools/bin/plink2"
OUT = f"{HERE}/results/dubin_cold"
FOUNDERS = f"{PROJ}/analysis/grenenet_selection/r1_sv_negative_selection/results/sv_adaptive/founder_burden.csv"
WIN, R2_MIN, MAF_MIN, FREQ_TOL, N_BG = 50_000, 0.8, 0.05, 0.10, 50_000


def dubin_files():
    out = {}
    for f in sorted(os.listdir(DUB)):
        m = re.search(r"_s(\d+)_(1[06]C)_expression_table", f)
        if m: out[(int(m.group(1)), m.group(2))] = f"{DUB}/{f}"
    return out


def dubin_expression(genes, files):
    """{temp: DataFrame accession x gene of log2(CPM + 1), 0 counts kept as 0}"""
    rows = {"10C": {}, "16C": {}}
    for (acc, t), f in files.items():
        x = pd.read_csv(f, sep="\t", comment="#", header=None, names=["gene", "raw", "rpkm"], usecols=[0, 1])
        lib = x.raw.sum()
        x["G"] = x.gene.str.upper()
        x = x[x.G.isin(genes)].set_index("G").raw
        rows[t][acc] = (x / lib * 1e6).reindex(genes)
    out = {}
    for t, d in rows.items():
        E = pd.DataFrame(d).T
        out[t] = np.log2(E + 1)
    return out


def plink_raw(stem, extra):
    if not os.path.exists(f"{stem}.raw"):
        r = subprocess.run([PLINK2, "--bfile", BFILE, *extra, "--export", "A", "--out", stem], capture_output=True, text=True)
        if r.returncode: raise RuntimeError(r.stderr[-600:])
    R = pd.read_csv(f"{stem}.raw", sep=r"\s+")
    G = R.iloc[:, 6:].astype(float)
    G.index = R.IID.astype(int)
    G = G.where(G != 1)                                    # inbred: a heterozygous call is an error -> missing
    return G / 2.0


def background(dubin_ids):
    os.makedirs(OUT, exist_ok=True)
    keep = f"{OUT}/dubin_ids.txt"
    pd.DataFrame({"f": sorted(dubin_ids), "i": sorted(dubin_ids)}).to_csv(keep, sep="\t", header=False, index=False)
    B = plink_raw(f"{OUT}/bg", ["--keep", keep, "--snps-only", "--thin-count", str(N_BG * 20), "--seed", "1",
                                "--maf", "0.05", "--geno", "0.2"])
    Z = B - B.mean()
    Z = (Z / B.std().replace(0, np.nan)).fillna(0)
    K = Z.to_numpy() @ Z.to_numpy().T / Z.shape[1]
    return B, pd.DataFrame(K, index=B.index, columns=B.index)


def proxy(c, car, ref, keep_ids, dubin_ids):
    ch = int(c["chrom"].replace("Chr", ""))
    lo, hi = max(1, int(c["pos"]) - WIN), int(c["pos"]) + WIN
    keep = f"{OUT}/keep_{c['sym']}.txt"
    pd.DataFrame({"f": sorted(keep_ids), "i": sorted(keep_ids)}).to_csv(keep, sep="\t", header=False, index=False)
    # cached per panel version AND lead window (1001G genotypes are panel-independent, but the window follows the lead:
    # a lead that moved must never reuse another window)
    W = plink_raw(f"{OUT}/win_{c['sym']}{CT.lib.VSUF}_{ch}_{lo}_{hi}", ["--keep", keep, "--chr", str(ch), "--from-bp", str(lo), "--to-bp", str(hi)])
    fo = [a for a in W.index if a in car or a in ref]
    g = pd.Series([1.0 if a in car else 0.0 for a in fo], index=fo)
    du = [a for a in W.index if a in dubin_ids]
    best = (None, 0.0, 0.0)
    for s in W.columns:
        xd = W.loc[du, s]                                  # must be usable in the Swedish accessions too
        if xd.notna().mean() < 0.8 or not (MAF_MIN <= xd.mean() <= 1 - MAF_MIN): continue
        x = W.loc[fo, s]; ok = x.notna()
        if ok.sum() < 30 or not (MAF_MIN <= x[ok].mean() <= 1 - MAF_MIN): continue
        r = np.corrcoef(x[ok], g[ok])[0, 1]
        if np.isfinite(r) and r * r > best[1]: best = (s, r * r, r)
    if best[0] is None: return None
    s, r2, r = best
    pg = W[s] if r > 0 else 1 - W[s]                      # 1 = carrier-like allele
    return dict(snp=s, r2=r2, n_founders=len(fo), geno=pg)


def run(arg, E, B, K, F):
    if os.path.isdir(arg):
        folder = os.path.abspath(arg); sym = os.path.basename(folder.rstrip("/")).split("_")[-1]
    else:
        folder, sym = find_folder(arg), arg
    c = json.load(open(f"{folder}/candidate.json")); c["sym"] = sym
    gene = c["gene"].upper()
    vf = pysam.VariantFile(CT.lib.panel_vcf(c["chrom"]))              # the panel version's VCF (KMATE_PANEL)
    car, ref = CT.carriers_for(vf, c["chrom"], sym, int(c["pos"]), int(c["ref_len"]), int(c["alt_len"]))
    P = proxy(c, car, ref, set(F) | set(B.index), set(B.index))
    print(f"=== {sym} ({gene}) {c['chrom']}:{int(c['pos']):,}  founders: {len(car)} carriers / {len(ref)} non-carriers")
    if P is None or P["r2"] < R2_MIN:
        print(f"  no 1001G SNP within {WIN // 1000} kb tags the variant at r2 >= {R2_MIN} "
              f"(best {0 if P is None else P['r2']:.2f}) -- proxy test not run")
    ph = {"10C": E["10C"][gene], "16C": E["16C"][gene]}
    both = ph["10C"].index.intersection(ph["16C"].index)
    ph["cold_response"] = (ph["10C"].reindex(both) - ph["16C"].reindex(both))
    # direct check: the founders that are in the Dubin set, true carrier split
    rows, res, fres = [], {}, {}
    why = (f"no 1001G SNP within {WIN // 1000} kb tags the variant (best r² {0 if P is None else P['r2']:.2f})"
           if P is None or P["r2"] < R2_MIN else "")
    for name, y in ph.items():
        y = y.dropna()
        dc = [a for a in y.index if a in car]; dr = [a for a in y.index if a in ref]
        fres[name] = dict(y=y.reindex(dc + dr).to_numpy(), g=np.r_[np.ones(len(dc)), np.zeros(len(dr))], ids=dc + dr)
        p_dir = stats.mannwhitneyu(y[dc], y[dr]).pvalue if len(dc) >= 3 and len(dr) >= 3 else np.nan
        row = dict(sym=sym, gene=gene, phenotype=name, founders_in_dubin_car=len(dc), founders_in_dubin_ref=len(dr),
                   founders_median_car=y[dc].median() if dc else np.nan, founders_median_ref=y[dr].median() if dr else np.nan,
                   p_founders_mw=p_dir)
        if P is not None and P["r2"] >= R2_MIN:
            ids = [a for a in y.index if a in K.index and pd.notna(P["geno"].get(a, np.nan))]
            g = P["geno"].reindex(ids).to_numpy(); yy = y.reindex(ids).to_numpy()
            if min(g.sum(), (g == 0).sum()) < 5:
                print(f"  {name:13s} proxy {P['snp']} (r2 {P['r2']:.2f}) is near-monomorphic in these Swedish accessions "
                      f"({int(g.sum())} carrier-like / {int((g == 0).sum())}) -- proxy test not run")
                row.update(proxy_snp=P["snp"], proxy_r2_founders=P["r2"], n_car_like=int(g.sum()), n_ref_like=int((g == 0).sum()))
                why = (f"proxy {P['snp']} (r² {P['r2']:.2f}) is not usable here: {int(g.sum())} carrier-like / "
                       f"{int((g == 0).sum())} other accessions with expression")
                rows.append(row); continue
            m = LMM(yy, K.loc[ids, ids].to_numpy())
            beta, p = m.test(g)
            Gb = B.reindex(ids)
            f = Gb.mean(axis=0)
            # match on either allele: plink counts the major allele at most SNPs, and the LMM p is the same either way
            near = (np.abs(f - g.mean()) <= FREQ_TOL) | (np.abs((1 - f) - g.mean()) <= FREQ_TOL)
            Gb = Gb.loc[:, near & (Gb.notna().mean(axis=0) >= 0.8)]
            Gb = Gb.fillna(Gb.mean(axis=0))
            pb = np.array([m.test(Gb[s].to_numpy())[1] for s in Gb.columns]); pb = pb[np.isfinite(pb)]
            emp = (np.sum(pb <= p) + 1) / (len(pb) + 1)
            conc = [(P["geno"].get(a), 1.0 if a in car else 0.0) for a in y.index if a in car or a in ref]
            conc = [x == t for x, t in conc if pd.notna(x)]
            row.update(proxy_snp=P["snp"], proxy_r2_founders=P["r2"], proxy_concordance_dubin_founders=np.mean(conc) if conc else np.nan,
                       n_car_like=int(g.sum()), n_ref_like=int((g == 0).sum()),
                       median_car_like=np.median(yy[g == 1]), median_ref_like=np.median(yy[g == 0]),
                       p_mannwhitney=stats.mannwhitneyu(yy[g == 1], yy[g == 0]).pvalue,
                       lmm_beta=beta, p_lmm=p, h2_null=m.h2, n_background=len(pb), p_emp=emp)
            res[name] = dict(y=yy, g=g, ids=ids)
            print(f"  {name:13s} proxy {P['snp']} (r2 {P['r2']:.2f}, concordance in Dubin founders "
                  f"{row['proxy_concordance_dubin_founders']:.2f}): carrier-like {int(g.sum())} median {row['median_car_like']:.2f} | "
                  f"other {int((g == 0).sum())} median {row['median_ref_like']:.2f} | MW p {row['p_mannwhitney']:.2g} | "
                  f"LMM beta {beta:+.2f}, p {p:.2g} | p_emp {emp:.3f} (vs {len(pb):,} SNPs)")
        print(f"  {name:13s} founders in Dubin: carriers {len(dc)} vs {len(dr)}, medians "
              f"{row['founders_median_car']:.2f} vs {row['founders_median_ref']:.2f}, MW p {p_dir:.2g}")
        rows.append(row)
    if os.path.lexists(f"{folder}/cold_expression.csv"): os.remove(f"{folder}/cold_expression.csv")   # never in place
    pd.DataFrame(rows).to_csv(f"{folder}/cold_expression.csv", index=False)
    if res:
        figure(sym, gene, car, ref, res, f"{folder}/cold_expression",
               ("other", "carrier-like"), f"{sym}: proxy {P['snp']} (r² {P['r2']:.2f} in founders); ringed = founders")
    else:
        if not any(len(r["y"]) for r in fres.values()):
            why = f"{gene} has 0 reads in every Dubin sample (not quantified)"
        figure(sym, gene, car, ref, fres, f"{folder}/cold_expression", ("non-carriers", "carriers"),
               f"{sym}: founders in the Dubin set only, true carrier split -- {why}")
    print(f"  wrote {folder}/cold_expression.{{png,pdf,csv}}")


def pfmt(p):
    return "n.a." if not np.isfinite(p) else (f"{p:.2g}" if p >= 1e-3 else f"{p:.1e}")


def figure(sym, gene, car, ref, res, out, labels, note):
    names = {"10C": "log2(CPM + 1), 10 °C", "16C": "log2(CPM + 1), 16 °C", "cold_response": "cold response, 10 °C − 16 °C"}
    fig, ax = plt.subplots(1, len(res), figsize=(4.0 * len(res), 4.0), gridspec_kw=dict(wspace=0.45))
    ax = np.atleast_1d(ax)
    rng = np.random.default_rng(0)
    for i, (k, r) in enumerate(res.items()):
        a = ax[i]
        for x, v, col in [(0, 0.0, TH.FAINT), (1, 1.0, TH.ACCENT)]:
            sel = r["g"] == v
            if sel.sum() == 0: continue
            a.boxplot([r["y"][sel]], positions=[x], widths=0.45, showfliers=False,
                      medianprops=dict(color=TH.LABEL, lw=1.4), boxprops=dict(color=TH.MUTED),
                      whiskerprops=dict(color=TH.MUTED), capprops=dict(color=TH.MUTED))
            jit = x + rng.uniform(-0.14, 0.14, sel.sum())
            a.scatter(jit, r["y"][sel], s=10, color=col, alpha=0.6, edgecolor="none", zorder=3)
            fd = np.array([(a_ in car) or (a_ in ref) for a_ in np.array(r["ids"])[sel]])
            a.scatter(jit[fd], r["y"][sel][fd], s=26, facecolor="none", edgecolor=TH.LABEL, lw=0.8, zorder=4)
        a.set_xticks([0, 1])
        a.set_xticklabels([f"{labels[0]}\n(n={int((r['g'] == 0).sum())})", f"{labels[1]}\n(n={int(r['g'].sum())})"])
        a.set_xlim(-0.6, 1.6); a.set_ylabel(names[k])
        if k == "cold_response": a.axhline(0, color=TH.MUTED, lw=0.8)
        TH.grid_only(a, "y")
        TH.panel(a, "ABC"[i], {"10C": "10 °C", "16C": "16 °C", "cold_response": "response"}[k], y=1.10)
        y1, y0 = r["y"][r["g"] == 1], r["y"][r["g"] == 0]
        pm = stats.mannwhitneyu(y1, y0).pvalue if (len(y1) >= 2 and len(y0) >= 2) else np.nan
        TH.note(a, f"Mann-Whitney p = {pfmt(pm)}", x=0.98, y=0.99, ha="right", color=TH.LABEL)
    TH.note(ax[0], note, y=-0.22)
    for ext in ("png", "pdf"):
        CT.lib.save_unlinked(fig, f"{out}.{ext}", dpi=170, bbox_inches="tight")
    plt.close(fig)


def main(args):
    files = dubin_files()
    ids = {a for a, _ in files}
    # the founder ids (FOUNDERS no longer exists: founder_burden.csv was retired); the panel's own founder list otherwise
    F = (pd.read_csv(FOUNDERS, usecols=["founder"]).founder.astype(int).tolist() if os.path.exists(FOUNDERS) else
         [int(x) for x in np.load(f"{CT.lib.var_pa_prefix('Chr1')}.meta.npz", allow_pickle=True)["founders"]])
    genes = []
    for arg in args:
        folder = os.path.abspath(arg) if os.path.isdir(arg) else find_folder(arg)
        genes.append(json.load(open(f"{folder}/candidate.json"))["gene"].upper())
    E = dubin_expression(genes, files)
    print(f"Dubin: {len(E['10C'])} accessions at 10 C, {len(E['16C'])} at 16 C; founders among them "
          f"{len(ids & set(F))}")
    B, K = background(ids)
    print(f"background: {B.shape[1]:,} genome-wide 1001G SNPs in {B.shape[0]} Dubin accessions\n")
    for arg in args:
        run(arg, E, B, K, F)


if __name__ == "__main__":
    main(sys.argv[1:])
