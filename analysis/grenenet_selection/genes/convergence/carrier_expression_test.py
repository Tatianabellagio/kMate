#!/usr/bin/env python
"""Does carrying the variant change the gene's expression or splicing? -- tested on the
variant itself, in the founders that have both a panel genotype and 1001T expression.

The SNP cis-eQTL reads expression at a tagging SNP, which fails exactly where our variants
are interesting (GPX6: no founder r2; PGIP1: the eQTL sits on another haplotype). For
large-effect variants the direct contrast works even with few carriers -- RLM3's deletion
carriers have ~0 counts against a median of 167.

Per variant (split panel records merged, as everywhere else):
  gene level     Mann-Whitney on CPM, carriers vs called non-carriers, accessions at exactly
                 0 CPM KEPT (a raw 0 is real non-expression, not missing data; detected() is the
                 identity); median CPM in each group; fraction of carriers / non-carriers at 0 CPM
  isoform level  for multi-isoform genes, logit(isoform / sum of isoforms) per accession,
                 bottom 5% of total expression masked (as the upstream sQTL); min p over
                 isoforms, Bonferroni-corrected within the gene
  lineage control  the SAME carrier split tested on 300 random expressed genes. Carriers
                 often share ancestry, and ancestry alone shifts expression genome-wide;
                 `p_emp` = fraction of control genes differing at least as strongly. Only
                 a difference that beats the control is attributable to the variant.

Writes results{lib.VSUF}/carrier_expression_test.csv (KMATE_PANEL; reads results{lib.VSUF}/expression_test_variants.csv).
env: kmate. Compute node, a few minutes.
"""
import os, sys
import numpy as np, pandas as pd, pysam
from scipy.stats import mannwhitneyu
from scipy.special import logit
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))
import lib                                                       # noqa: E402
OUT = lib.CONV_RESULTS                                           # results{lib.VSUF} (KMATE_PANEL)
PROJ = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
EQ = f"{PROJ}/data/eqtl"
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))
import lib                                                       # noqa: E402
MIN_N = 3


def carriers(vf, ch, pos, rl, al):
    size = al - rl
    tol = max(10, int(abs(size) * 0.05)) if abs(size) > 50 else 0
    car, cal = set(), set()
    for r in vf.fetch(ch, pos - 1, pos):
        if r.pos != pos:
            continue
        for a in r.alts or ():
            s = len(a) - len(r.ref)
            if np.sign(s) != np.sign(size) or abs(s - size) > tol:
                continue
            for smp in vf.header.samples:
                g = r.samples[smp].get("GT", (None,))[0]
                if g is not None:
                    cal.add(int(smp))
                if g == 1:
                    car.add(int(smp))
    return car, cal - car


_EV = {}


def event_member_keys(sym, pos, al):
    """(pos, ref_len, alt_len) of every member allele when `sym`'s resolved lead (results/candidates/<sym>.json)
    is this variant and a multi-allele Truvari EVENT, else None."""
    import json
    f = f"{OUT}/candidates/{sym}.json"
    if not os.path.exists(f):
        return None
    c = json.load(open(f))
    if not (c.get("event") and c.get("unit") is not None and int(c["pos"]) == int(pos) and int(c["alt_len"]) == int(al)):
        return None
    if not _EV:
        sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))
        import lib
        _EV["I"] = np.load(f"{lib.AF_STORE}/index_nonsnp.npz", allow_pickle=True)
        _EV["U"] = np.load(f"{lib.SV_ADAPTIVE}/nonsnp_event_units.npz",
                           allow_pickle=True)
    I, U = _EV["I"], _EV["U"]
    u = int(c["unit"]); rows = U["indices"][U["indptr"][u]:U["indptr"][u + 1]]
    return sorted({(int(I["pos"][i]), int(I["ref_len"][i]), int(I["alt_len"][i])) for i in rows})


def carriers_for(vf, ch, sym, pos, rl, al):
    """carriers() for a record, or for the UNION of an event's member alleles (project rule: SVs are analysed as
    Truvari events). Carrier = carries ANY member; non-carrier = called at any member and carries none."""
    mem = event_member_keys(sym, pos, al)
    if not mem:
        return carriers(vf, ch, pos, rl, al)
    car, called = set(), set()
    for mp, mrl, mal in mem:
        c, r = carriers(vf, ch, mp, mrl, mal)
        car |= c; called |= c | r
    return car, called - car


def mw(a, b):
    a, b = a[np.isfinite(a)], b[np.isfinite(b)]
    if len(a) < MIN_N or len(b) < MIN_N:
        return np.nan
    return mannwhitneyu(a, b).pvalue


def detected(v):
    """CPM, unchanged: accessions at exactly 0 CPM STAY in every test.

    A raw 0 means the gene is not expressed (confirmed 2026-10-13), not that it was undetectable, so it is evidence
    (a gene-deleting variant whose carriers sit at 0, e.g. RLM3, is the effect itself). Kept as a function so every
    caller shares one rule; NaN (no data for the accession) is the only thing left out. The values are the lab's
    batch-corrected matrix without its NA-below-1-CPM rule (`lib.expression`). Mann-Whitney is rank-based, so CPM or
    log2(CPM + 1) gives the same p."""
    return v


def expression(genes):
    """accession (int) x genes, CPM: the project's one expression rule (`lib.expression`: length-normalised, batch-corrected
    CPM, batch MU dropped, 0 CPM kept, replicates averaged per accession on the CPM scale). Used for the focal
    gene and the lineage-control genes alike, so both sides of every comparison are on the same scale."""
    X = lib.expression(genes=genes).T
    X.index = X.index.astype(int)
    return X


_CTL = {}


def control_matrix():
    """accession x the lineage-control genes (ids from expr_control.csv; values from `expression`)"""
    if "M" not in _CTL:
        _CTL["M"] = expression(pd.read_csv(f"{EQ}/expr_control.csv", usecols=["id"]).id.unique())
    return _CTL["M"]


def main():
    V = pd.read_csv(f"{OUT}/expression_test_variants.csv")
    Ix = pd.read_csv(f"{EQ}/expr_isoforms.csv")
    graw = expression(V.gene.dropna().unique())
    iraw = Ix.pivot_table(index="acc", columns="id", values="value", aggfunc="mean")    # replicate samples averaged
    ctl = control_matrix()
    vfs, rows = {}, []
    for v in V.itertuples():
        f = lib.panel_vcf(v.chrom)                                  # the panel version's VCF
        vf = vfs.setdefault(f, pysam.VariantFile(f))
        car, ref = carriers_for(vf, v.chrom, v.sym, int(v.pos), int(v.ref_len), int(v.alt_len))
        out = dict(sym=v.sym, gene=v.gene, chrom=v.chrom, pos=v.pos, ref_len=v.ref_len,
                   alt_len=v.alt_len, src=v.src, mode=v.mode,
                   carriers_panel=len(car), ref_panel=len(ref))
        if v.gene not in graw.columns:                      # raw CPM keeps genes silent everywhere (0 CPM is data)
            out["status"] = "gene not in 1001T"; rows.append(out); continue
        r_all = graw[v.gene]
        r = detected(r_all)                                  # accessions at exactly 0 CPM stay; their share is reported
        cc = [a for a in r.index if a in car and np.isfinite(r[a])]
        rr = [a for a in r.index if a in ref and np.isfinite(r[a])]
        out.update(n_car_expr=len(cc), n_ref_expr=len(rr),
                   med_raw_car=r.reindex(cc).median(), med_raw_ref=r.reindex(rr).median(),
                   frac_car_zero=float((r.reindex(cc) == 0).mean()) if cc else np.nan,
                   frac_ref_zero=float((r.reindex(rr) == 0).mean()) if rr else np.nan,
                   fold=(r.reindex(cc).median() + 1) / (r.reindex(rr).median() + 1))
        out["p_gene"] = mw(r.reindex(cc).values, r.reindex(rr).values)
        # lineage control on the same split
        if len(cc) >= MIN_N and len(rr) >= MIN_N:
            pc = np.array([mw(ctl[c].reindex(cc).values, ctl[c].reindex(rr).values)
                           for c in ctl.columns])
            pc = pc[np.isfinite(pc)]
            out["ctl_frac_p05"] = float((pc < 0.05).mean())
            out["p_emp"] = float((np.sum(pc <= out["p_gene"]) + 1) / (len(pc) + 1)) \
                if np.isfinite(out["p_gene"]) else np.nan
        # isoform ratios
        iso = [c for c in iraw.columns if c.rsplit(".", 1)[0] == v.gene]
        if len(iso) >= 2 and len(cc) >= MIN_N:
            X = iraw[iso]; tot = X.sum(1)
            X = X[tot > tot.quantile(0.05)]
            R = logit((X.div(X.sum(1), axis=0)).clip(0.01, 0.99))
            ps = {c: mw(R[c].reindex(cc).values, R[c].reindex(rr).values) for c in iso}
            ps = {k: p for k, p in ps.items() if np.isfinite(p)}
            if ps:
                k = min(ps, key=ps.get)
                out.update(n_isoforms=len(iso), iso_best=k,
                           p_iso=min(1.0, ps[k] * len(iso)))
        out["status"] = "tested" if np.isfinite(out.get("p_gene", np.nan)) else \
            f"too few carriers / non-carriers with expression ({len(cc)} / {len(rr)})"
        rows.append(out)
    D = pd.DataFrame(rows)
    D.to_csv(f"{OUT}/carrier_expression_test.csv", index=False)
    print(D.status.value_counts().to_string())


if __name__ == "__main__":
    main()
