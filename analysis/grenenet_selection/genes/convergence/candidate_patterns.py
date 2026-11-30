#!/usr/bin/env python
"""Patterns across the non-SNP GEA hits that a hand-made theme grouping could miss.

Units and hits: gea_hit_landscape.csv.gz (every tested SV event and short indel; MNPs set aside as in gea_go_enrichment.py;
hit = raw LFMM Bonferroni on any of the 22 axes). Variant -> gene and the background follow gea_go_enrichment.py: genes
carrying >= 1 tested unit of the same classes, the same assignment rule, the same deciles of tested-unit count for the
load-matched p, the same 200 kb loci.

themes   Chosen GO terms (no 500-gene ceiling, which drops e.g. response to abscisic acid from gea_go_enrichment.py) x
         {all hits, SV hits, hits on each of the 7 climate clusters}. One-sided Fisher, load-matched p, BH over the table.
families Gene families from the TAIR symbols, nonsnp hits against the nonsnp background, same tests.
sharing  Do hits on DIFFERENT chromosomes share carrier founders more than matched non-hits? r2 between units, minor allele
         coded 1, pairwise complete, pairs jointly called in >= MIN_JOINT founders. Background: non-hit tested units
         matched on class, kind and MAF decile, N_REP draws. Linked pairs are excluded by construction, so r2 here is
         founder-set sharing, not LD. Also the connected components of hits at r2 >= COMP_R2 across chromosomes.
founders Fraction of hit minor alleles each founder carries (among those called in it) against the same draws.
home     Reviewed leads on a bio axis: does the carriers' home climate on that axis predict the sign of the garden gradient?

Exploratory, candidates only; no p-value here feeds the candidate list. env: kmate. Run through sbatch.
Writes results{VSUF}/candidate_patterns_{themes,families,sharing,components,founders,home}.csv.
"""
import os, sys, gzip, re
import numpy as np, pandas as pd
from scipy.stats import fisher_exact, spearmanr, binomtest
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))
sys.path.insert(0, HERE); sys.path.insert(0, f"{HERE}/v2")
import lib                                                       # noqa: E402
import gea_go_enrichment as GE                                   # noqa: E402
import units as UN                                               # noqa: E402

RES = lib.CONV_RESULTS
REVIEW = f"{HERE}/review_sheets/audit/gene_ranking.csv"
N_RESAMPLE = 2000
N_REP = 50
MIN_JOINT = 100
COMP_R2 = 0.8
SEED = 0

CLUSTERS = {"bio1": "bio1 bio5 bio9 bio10 bio11", "bio7": "bio2 bio4 bio6 bio7 pc2", "bio16": "bio12 bio13 bio16 bio19",
            "bio17": "bio14 bio15 bio17 bio18 pc1", "bio3": "bio3", "bio8": "bio8", "pc3": "pc3"}   # axis_clusters.py, 7 at |r| >= 0.6
THEMES = {"GO:0009737": "ABA response", "GO:0009738": "ABA signalling", "GO:0009845": "seed germination",
          "GO:0010162": "seed dormancy", "GO:0009909": "regulation of flower development", "GO:0010048": "vernalization",
          "GO:0009408": "heat", "GO:0009409": "cold", "GO:0009414": "water deprivation", "GO:0009651": "salt",
          "GO:0010118": "stomatal movement", "GO:0006952": "defense", "GO:0015979": "photosynthesis",
          "GO:0009642": "light intensity", "GO:0006790": "sulfur metabolism", "GO:0019760": "glucosinolate metabolism",
          "GO:0010167": "nitrate response", "GO:0016036": "phosphate starvation", "GO:0009734": "auxin signalling",
          "GO:0007623": "circadian rhythm"}
FAMILIES = {"WRKY": r"^WRKY\d", "MYB": r"^MYB\d", "NAC": r"^(A?NAC\d)", "MADS": r"^(AGL\d|MAF\d|SVP$|FLC$|SEP\d|SOC1$)",
            "AP2/ERF": r"^(ERF\d|RAP2|DREB|CBF\d)", "bZIP": r"^(BZIP\d|ABI5$|ABF\d|AREB|DPBF)", "bHLH": r"^BHLH\d",
            "homeobox": r"^(ATHB|HB-?\d|WOX\d|BLH\d|KNAT\d)", "cysteine-rich RLK": r"^CRK\d", "F-box": r"^(FBL\d|FBX|SKP\d|SDC$)",
            "P450": r"^CYP\d", "AT-hook": r"^AHL\d", "TCP": r"^TCP\d", "SPL": r"^SPL\d", "ABC": r"^(ABC[A-G]\d|PDR\d|PGP\d|MRP\d)",
            "MATE": r"^DTX\d", "LTP": r"^(LTP|LTPG)\d?", "Ca sensor/kinase": r"^(CML\d|CPK\d|CIPK\d|CBL\d|CAM\d)",
            "SAUR": r"^SAUR\d", "U-box": r"^PUB\d", "GST": r"^GST", "HSP/HSF": r"^(HSP|HSF)"}


def tested():
    U = pd.read_csv(f"{RES}/gea_hit_landscape.csv.gz",
                    usecols=["unit", "chrom", "pos", "ref_len", "alt_len", "MAF", "cls", "kind", "hit", "hit_axes"])
    U = U[U.kind.isin(["deletion", "insertion"])].reset_index(drop=True)
    U["genes"], U["in_body"] = GE.assign_genes(U)
    U["hit_axes"] = U.hit_axes.fillna("")
    return U


def weights(bg, hits, ntest):
    """P(gene is hit | decile of tested-unit count), as gea_go_enrichment.enrich."""
    nt = pd.Series({g: ntest.get(g, 0) for g in bg})
    dec = pd.qcut(nt.rank(method="first"), 10, labels=False)
    rate = pd.Series([g in hits for g in bg], index=bg).groupby(dec).mean()
    w = dec.map(rate).to_numpy(float)
    return w / w.sum()


def test_sets(name, hit_genes, bg, ntest, member_sets, gpos, rng):
    """One row per (name, label) in member_sets: label -> set of genes. Background bg (list)."""
    bgs = set(bg); hits = set(hit_genes) & bgs
    N, n = len(bg), len(hits)
    if n == 0:
        return []
    w = weights(bg, hits, ntest)
    idx = {g: i for i, g in enumerate(bg)}
    draws = [rng.choice(N, n, replace=False, p=w) for _ in range(N_RESAMPLE)]
    rows = []
    for label, gl in member_sets.items():
        mem = gl & bgs
        k = len(mem & hits)
        if len(mem) == 0:
            continue
        p = fisher_exact([[k, n - k], [len(mem) - k, N - n - len(mem) + k]], alternative="greater")[1]
        mask = np.zeros(N, bool); mask[[idx[g] for g in mem]] = True
        null = np.array([mask[d].sum() for d in draws])
        hg = sorted(mem & hits)
        rows.append(dict(set=name, label=label, term_size=len(mem), hits=k, n_hit_genes=n, n_background=N,
                         expected=len(mem) * n / N, fold=k / (len(mem) * n / N), p=p,
                         p_load_matched=(1 + (null >= k).sum()) / (1 + N_RESAMPLE), n_loci=GE.loci(hg, gpos) if hg else 0,
                         hit_genes=";".join(hg)))
    return rows


def gene_symbols():
    agi = re.compile(r"\bAT[1-5MC]G\d{5}\b", re.I)
    S = {}
    with gzip.open(f"{GE.CACHE}/tair.gaf.gz", "rt") as f:
        for line in f:
            if line.startswith("!"): continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 11: continue
            names = [c[2]] + c[10].split("|")
            for g in {m.upper() for m in agi.findall("|".join([c[1], c[2], c[9], c[10]]))}:
                S.setdefault(g, set()).update(x.upper() for x in names if x)
    return S


def minor_coded(car, cal):
    """units x founders float: 1 = carries the minor allele among called, 0 = not, NaN = not called."""
    X = car.astype(float); X[~cal] = np.nan
    af = np.nanmean(X, axis=0)
    flip = af > 0.5
    X[:, flip] = 1 - X[:, flip]
    return X


def pair_r2(X):
    """units x units r2, pairwise complete, and the joint called counts. X: founders x units (NaN = not called)."""
    M = (~np.isnan(X)).astype(np.float32); Z = np.nan_to_num(X).astype(np.float32)
    n = M.T @ M
    sx = Z.T @ M; sy = sx.T
    sxy = Z.T @ Z
    sxx = (Z * Z).T @ M; syy = sxx.T
    with np.errstate(divide="ignore", invalid="ignore"):
        cov = sxy - sx * sy / n
        vx = sxx - sx * sx / n; vy = syy - sy * sy / n
        r2 = cov * cov / (vx * vy)
    return r2, n


def sharing(X, chrom):
    r2, n = pair_r2(X)
    keep = np.triu(chrom[:, None] != chrom[None, :], 1) & (n >= MIN_JOINT) & np.isfinite(r2)
    v = r2[keep]
    return dict(n_units=X.shape[1], n_pairs=int(v.size), mean_r2=float(v.mean()), frac_r2_025=float((v >= .25).mean()),
                frac_r2_05=float((v >= .5).mean()), frac_r2_08=float((v >= COMP_R2).mean())), r2, n, keep


def main():
    rng = np.random.default_rng(SEED)
    U = tested()
    print(U.groupby("cls").agg(tested=("hit", "size"), hits=("hit", "sum")).to_string(), flush=True)
    E = U.explode("genes").dropna(subset=["genes"])
    gpos = lib.load_genes().drop_duplicates("gene").set_index("gene")[["chrom", "start"]]
    T = GE.load_obo(f"{GE.CACHE}/go-basic.obo"); A = GE.ancestors(T); GO = GE.gene_go(T, A)
    for t in THEMES:
        assert t in T, t
        print(t, THEMES[t], "=", T[t]["name"], flush=True)
    term_genes = {THEMES[t]: {g for g, s in GO.items() if t in s} for t in THEMES}

    # themes: all, SV, and per climate cluster (hits on that cluster against the same non-SNP background)
    univ = sorted(set(E.genes) & set(GO)); ntest = E.groupby("genes").size().to_dict()
    rows = test_sets("nonsnp", set(E[E.hit].genes), univ, ntest, term_genes, gpos, rng)
    Es = E[E.cls == "sv"]
    rows += test_sets("sv", set(Es[Es.hit].genes), sorted(set(Es.genes) & set(GO)), Es.groupby("genes").size().to_dict(),
                      term_genes, gpos, rng)
    Ei = E[E.cls == "smallindel"]
    rows += test_sets("smallindel", set(Ei[Ei.hit].genes), sorted(set(Ei.genes) & set(GO)), Ei.groupby("genes").size().to_dict(),
                      term_genes, gpos, rng)
    for cl, axes in CLUSTERS.items():
        ax = set(axes.split())
        h = E[E.hit & E.hit_axes.map(lambda s: bool(ax & set(s.split(","))))]
        rows += test_sets(f"cluster_{cl}", set(h.genes), univ, ntest, term_genes, gpos, rng)
    R = pd.DataFrame(rows); R["q"] = GE.bh(R.p); R["q_load_matched"] = GE.bh(R.p_load_matched)
    R.sort_values("p").to_csv(f"{RES}/candidate_patterns_themes.csv", index=False)

    # families
    S = gene_symbols()
    fam = {f: {g for g, names in S.items() if any(re.match(p, x) for x in names)} for f, p in FAMILIES.items()}
    uf = sorted(set(E.genes) & set(S))
    F = pd.DataFrame(test_sets("nonsnp", set(E[E.hit].genes), uf, ntest, fam, gpos, rng))
    Fs = pd.DataFrame(test_sets("sv", set(Es[Es.hit].genes), sorted(set(Es.genes) & set(S)), Es.groupby("genes").size().to_dict(), fam, gpos, rng))
    F = pd.concat([F, Fs], ignore_index=True); F["q"] = GE.bh(F.p); F["q_load_matched"] = GE.bh(F.p_load_matched)
    F.sort_values("p").to_csv(f"{RES}/candidate_patterns_families.csv", index=False)

    # sharing and founders: hits against matched non-hits; one carrier matrix for every unit drawn
    U["maf_bin"] = pd.qcut(U.MAF, 10, labels=False, duplicates="drop")
    strata = U.groupby(["cls", "kind", "maf_bin"]).indices
    hits = U.index[U.hit].to_numpy()
    rev = pd.read_csv(REVIEW, low_memory=False).dropna(subset=["unit"])
    rev["unit"] = rev.unit.astype(np.int64)
    leads = U.index[U.unit.isin(rev.unit)].to_numpy()
    print(f"hits {len(hits):,}; reviewed leads found among tested units {len(leads)} of {len(rev)}", flush=True)
    nonhit = U.hit.to_numpy()

    def matched(ix):
        out = []
        for key, g in U.loc[ix].groupby(["cls", "kind", "maf_bin"]):
            pool = strata[key]; pool = pool[~nonhit[pool]]
            out.append(rng.choice(pool, len(g), replace=len(pool) < len(g)))
        return np.concatenate(out)

    reps = {"hits": [matched(hits) for _ in range(N_REP)], "leads": [matched(leads) for _ in range(N_REP)]}
    need = np.unique(np.concatenate([hits, leads, *reps["hits"], *reps["leads"]]))
    print(f"carrier matrix for {need.size:,} units", flush=True)
    UN._cache["U"] = dict(np.load(UN.UNITS_NPZ, allow_pickle=True))   # an NpzFile re-reads its arrays from disk on every member_rows() call
    founders, car, cal = UN.carrier_matrix(U.unit.to_numpy()[need].tolist())
    pos = {i: j for j, i in enumerate(need)}
    X_all = minor_coded(car, cal)
    chrom = U.chrom.to_numpy()

    def Xof(ix):
        return X_all[:, [pos[i] for i in ix]]

    def carried(X):
        return np.nanmean(X, axis=1)

    out = []; fc = {}
    for name, ix in (("hits", hits), ("leads", leads)):
        st, r2, n, keep = sharing(Xof(ix), chrom[ix])
        null = pd.DataFrame([sharing(Xof(d), chrom[d])[0] for d in reps[name]])
        for m in ("mean_r2", "frac_r2_025", "frac_r2_05", "frac_r2_08"):
            out.append(dict(set=name, metric=m, observed=st[m], null_mean=null[m].mean(), null_lo=null[m].quantile(.025),
                            null_hi=null[m].quantile(.975), p_emp=(1 + (null[m] >= st[m]).sum()) / (1 + N_REP),
                            n_units=st["n_units"], n_pairs=st["n_pairs"]))
        fc[name] = (carried(Xof(ix)), np.stack([carried(Xof(d)) for d in reps[name]]))
        if name == "hits":
            A2 = coo_matrix((keep & (r2 >= COMP_R2)).astype(int))
            nc, lab = connected_components(A2 + A2.T, directed=False)
            C = U.loc[ix, ["unit", "chrom", "pos", "cls", "kind", "MAF", "hit_axes"]].copy(); C["comp"] = lab
            C["genes"] = U.loc[ix, "genes"].map(lambda g: ";".join(g))
            sz = C.groupby("comp").agg(n_units=("unit", "size"), n_chrom=("chrom", "nunique"))
            big = sz[sz.n_units >= 3].sort_values("n_units", ascending=False)
            C[C.comp.isin(big.index)].sort_values(["comp", "chrom", "pos"]).to_csv(f"{RES}/candidate_patterns_components.csv", index=False)
            print("components with >= 3 hits across chromosomes:", len(big), big.head(10).to_dict("index"), flush=True)
    pd.DataFrame(out).to_csv(f"{RES}/candidate_patterns_sharing.csv", index=False)

    # founders
    fcl = lib.founder_climate(); ids = pd.Series(founders).astype(int)
    Fo = pd.DataFrame({"founder": ids.to_numpy(), "bio1": fcl.bio1.reindex(ids).to_numpy(), "bio12": fcl.bio12.reindex(ids).to_numpy(),
                       "bio15": fcl.bio15.reindex(ids).to_numpy()})
    for name, (obs, null) in fc.items():
        Fo[f"{name}_carried"] = obs; Fo[f"{name}_null"] = null.mean(0); Fo[f"{name}_z"] = (obs - null.mean(0)) / null.std(0, ddof=1)
    Fo.sort_values("hits_z", ascending=False).to_csv(f"{RES}/candidate_patterns_founders.csv", index=False)

    # home climate of the ALT carriers (u_r is the correlation of the ALT carriers' frequency) against the garden gradient
    H = rev[rev.u_axis.astype(str).str.startswith("bio")].copy()
    H = H[H.unit.isin(U.unit[need])]
    k = {u: j for j, u in enumerate(U.unit.to_numpy()[need])}
    hr = []
    for r in H.itertuples():
        j = k[r.unit]; c = fcl[r.u_axis].reindex(ids).to_numpy(float)
        a, b = c[car[:, j] & cal[:, j]], c[~car[:, j] & cal[:, j]]
        if len(a) >= 3 and len(b) >= 3:
            hr.append(dict(symbol=r.symbol, unit=r.unit, axis=r.u_axis, garden_r=r.u_r, home_diff_sd=(np.nanmean(a) - np.nanmean(b)) / np.nanstd(c)))
    Hr = pd.DataFrame(hr); Hr.to_csv(f"{RES}/candidate_patterns_home.csv", index=False)
    con = int((np.sign(Hr.garden_r) == np.sign(Hr.home_diff_sd)).sum())
    print(f"home: {len(Hr)} leads, concordant {con} ({binomtest(con, len(Hr), .5).pvalue:.3g}), "
          f"spearman {spearmanr(Hr.garden_r, Hr.home_diff_sd)}", flush=True)
    print("done", flush=True)


if __name__ == "__main__":
    main()
