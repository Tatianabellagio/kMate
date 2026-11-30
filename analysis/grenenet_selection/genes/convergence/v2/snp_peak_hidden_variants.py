#!/usr/bin/env python
"""Do the strongest SNP peaks of the GEA hide an SV / short indel that the call-rate floor kept out of the scan?

The production GEA (tile_cr50) tests only records called in >= 116 of 231 founders (50%). SVs and short indels are called far less
often than SNPs (memory sv-panel-support-asymmetry), so a SNP peak can be the shadow of a non-SNP variant that was never tested:
GPX6 is the worked case -- its 1,164 bp promoter deletion and the SNPs tagging it are called only in the 78 assembly founders.

For every SNP peak (Bonferroni SNP records over the 22 axes, merged within 10 kb, lead = lowest p) this lists every non-SNP variant
within +-WIN of the peak that FAILED the floor, with its founder LD to the lead SNP:

  unit           (event_id = arch3_event_map bubble for SVs; rep_col = panel column of the representative member, the key the
                 v2 unit map uses) short indel (<= 50 bp) = one record; SV (> 50 bp) = Truvari EVENT (arch3_event_map.npz; called / carrier = any member,
                 the production rule) -- an event whose union passes the floor WAS tested and is not "hidden"
  below floor    founders called < 116 (n_called stored; n_called == 78 = the assembly-only set)
  LD             r2 and D' between the lead SNP and the variant over the founders called at BOTH (n_both); carriers = ALT present
  old scan       the pre-floor run (_superseded_pre_cr50/lfmm, no call-rate floor, allele level) DID test many of these: best -log10 p over
                 the 22 axes, its axis, and the axes where it cleared that run's Bonferroni. Context only -- the pre-floor p of a low-call
                 record is the inflated class (callrate_calibration.py), which is why the floor exists.
  location       in a gene (CDS / UTR / intron, TAIR10 models) or promoter (<= 1 kb upstream of the TSS), else nearest gene + distance

Per peak, also the best non-SNP variant that PASSED the floor (tested), so a hidden variant can be read against what was tested.
Lead SNP: the tile tables carry no allele, so at a multiallelic SNP position (1% of rows) the panel record whose founder frequency is
closest to the GEA MAF is used and `lead_multiallelic` is set.

Out: genes/convergence/results/snp_peak_hidden_variants/{snp_peaks.csv, hidden_variants.csv}
env: kmate. Compute node (~32 GB).
"""
import os, sys
import numpy as np, pandas as pd, scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__)); CONV = os.path.dirname(HERE)
GS = os.path.abspath(os.path.join(CONV, "..", ".."))
sys.path.insert(0, GS)
import lib                                                                  # noqa: E402

MA = f"{GS}/r2_gea_nonsnp/phase1_replication/results/multiaxis"
TILE, OLD = f"{MA}/tile_cr50", f"{MA}/_superseded_pre_cr50/lfmm"
EVMAP = f"{GS}/r1_sv_negative_selection/results/sv_adaptive/arch3_event_map.npz"
OUT = f"{CONV}/results/snp_peak_hidden_variants"
AXES = [f"bio{i}" for i in range(1, 20)] + ["pc1", "pc2", "pc3"]
FLOOR, MERGE, WIN, SV_BP, PROM = 116, 10_000, 20_000, 50, lib.PROM_BP


def snp_peaks():
    rows = []
    for ax in AXES:
        d = pd.read_csv(f"{TILE}/lfmm_snp_gen9_{ax}.csv", usecols=["chrom", "pos", "MAF", "pval"])
        d = d[d.MAF > 0.05]; bar = -np.log10(0.05 / len(d))
        d = d.assign(nlp=-np.log10(d.pval.clip(lower=1e-300)), axis=ax)
        rows.append(d[d.nlp > bar][["chrom", "pos", "MAF", "nlp", "axis"]])
        print(f"  {ax}: {len(rows[-1])} Bonferroni SNP records", flush=True)
    S = pd.concat(rows)
    rec = S.groupby(["chrom", "pos"]).agg(nlp=("nlp", "max"), MAF=("MAF", "first"),
                                         axes=("axis", lambda a: ",".join(x for x in AXES if x in set(a)))).reset_index()
    best = S.sort_values("nlp").groupby(["chrom", "pos"]).tail(1).set_index(["chrom", "pos"]).axis
    rec["best_axis"] = [best[(c, p)] for c, p in zip(rec.chrom, rec.pos)]
    rec = rec.sort_values(["chrom", "pos"]).reset_index(drop=True)
    pid, cur, pch, pend = [], -1, None, -np.inf
    for r in rec.itertuples():
        if r.chrom != pch or r.pos - pend > MERGE:
            cur += 1
        pend, pch = r.pos, r.chrom; pid.append(cur)
    rec["peak"] = pid
    P = rec.groupby("peak").agg(chrom=("chrom", "first"), start=("pos", "min"), end=("pos", "max"), n_sig_snps=("pos", "size"),
                                sig_axes=("axes", lambda a: ",".join(x for x in AXES if x in {y for s in a for y in s.split(",")}))).reset_index()
    lead = rec.loc[rec.groupby("peak").nlp.idxmax()].set_index("peak")
    P["lead_pos"] = lead.pos.reindex(P.peak).values; P["lead_nlp"] = lead.nlp.reindex(P.peak).values
    P["lead_MAF"] = lead.MAF.reindex(P.peak).values; P["lead_best_axis"] = lead.best_axis.reindex(P.peak).values
    P["n_axes"] = P.sig_axes.str.count(",") + 1
    return P.sort_values("lead_nlp", ascending=False).reset_index(drop=True)


def old_scan():
    """Pre-floor allele-level p for every sv / smallindel record: best -log10 p over axes, its axis, the axes over that run's bar."""
    parts = []
    for cls in ("sv", "smallindel"):
        for ax in AXES:
            d = pd.read_csv(f"{OLD}/lfmm_{cls}_gen9_{ax}.csv", usecols=["chrom", "pos", "ref_len", "alt_len", "MAF", "pval"])
            d = d[d.MAF > 0.05]; bar = -np.log10(0.05 / len(d))
            d = d.assign(nlp=-np.log10(d.pval.clip(lower=1e-300)), axis=ax, sig=lambda x: x.nlp > bar)
            parts.append(d[["chrom", "pos", "ref_len", "alt_len", "nlp", "axis", "sig"]])
    O = pd.concat(parts)
    k = ["chrom", "pos", "ref_len", "alt_len"]
    best = O.sort_values("nlp").groupby(k).tail(1).rename(columns={"nlp": "old_best_nlp", "axis": "old_best_axis"})[k + ["old_best_nlp", "old_best_axis"]]
    sig = O[O.sig].groupby(k).axis.apply(lambda a: ",".join(x for x in AXES if x in set(a))).rename("old_sig_axes").reset_index()
    return best.merge(sig, on=k, how="left").set_index(k)


def gene_tables():
    g = pd.read_csv(lib.TAIR10_GENES_TE, sep="\t", header=None, comment="#",
                    names=["chrom", "src", "feat", "start", "end", "score", "strand", "frame", "attr"])
    g = g[g.chrom.isin(lib.CHROMS)]
    g["gene"] = g.attr.str.extract(r"(?:ID|Parent)=([^;,]+)")[0].str.replace(r"\.\d+$", "", regex=True).str.upper()
    genes = g[g.feat == "gene"][["chrom", "start", "end", "strand", "gene"]]
    feats = g[g.feat.isin(["CDS", "five_prime_UTR", "three_prime_UTR", "exon"])][["chrom", "start", "end", "feat", "gene"]]
    return genes, feats


def locate(ch, a, b, genes, feats):
    """a..b = the variant's reference span (pos .. pos+ref_len-1)."""
    gg = genes[(genes.chrom == ch) & (genes.end >= a) & (genes.start <= b)]
    if len(gg):
        ff = feats[(feats.chrom == ch) & (feats.end >= a) & (feats.start <= b) & feats.gene.isin(gg.gene)]
        reg = "CDS" if (ff.feat == "CDS").any() else "UTR" if ff.feat.str.contains("UTR").any() else \
              "exon" if (ff.feat == "exon").any() else "intron"
        return ";".join(gg.gene), reg, 0
    c = genes[genes.chrom == ch]
    tss = np.where(c.strand == "+", c.start, c.end)
    up = np.where(c.strand == "+", tss - b, a - tss)                      # > 0: variant lies upstream of the TSS
    dist = np.minimum((c.start - b).abs(), (a - c.end).abs()).to_numpy()
    i = int(np.argmin(dist)); prom = (up > 0) & (up <= PROM)
    if prom.any():
        j = int(np.argmin(np.where(prom, up, np.inf)))
        return c.gene.iloc[j], "promoter", int(up[j])
    return c.gene.iloc[i], "intergenic", int(dist[i])


def ld(x, y):
    """r2 and D' for two 0/1 vectors."""
    pa, pb = x.mean(), y.mean()
    if pa in (0, 1) or pb in (0, 1):
        return np.nan, np.nan
    D = (x * y).mean() - pa * pb
    r2 = D ** 2 / (pa * (1 - pa) * pb * (1 - pb))
    dmax = min(pa * (1 - pb), (1 - pa) * pb) if D > 0 else min(pa * pb, (1 - pa) * (1 - pb))
    return r2, abs(D) / dmax if dmax > 0 else np.nan


def main():
    os.makedirs(OUT, exist_ok=True)
    print("SNP peaks ...", flush=True)
    P = snp_peaks(); print(f"{len(P)} SNP peaks from {P.n_sig_snps.sum()} Bonferroni SNP records", flush=True)
    print("pre-floor scan ...", flush=True)
    O = old_scan()
    genes, feats = gene_tables()
    EM = np.load(EVMAP)
    H, peak_rows = [], []
    for ch, Pc in P.groupby("chrom"):
        base = f"{lib.PROJ}/panel/arch3/{ch.lower()}/var_pa_231_arch3_{ch.lower()}"
        meta = np.load(f"{base}.meta.npz", allow_pickle=True)
        pos = meta["pos"].astype(np.int64); rl = meta["ref_len"].astype(np.int64); al = meta["alt_len"].astype(np.int64)
        vp = sp.load_npz(f"{base}.var_pa.npz").tocsc(); vc = sp.load_npz(f"{base}.var_called.npz").tocsc()
        r2e = pd.Series(EM[f"{ch}_bubble"], index=EM[f"{ch}_rec"])
        members = {int(k): np.asarray(v) for k, v in r2e.groupby(r2e.values).groups.items()}     # event -> all member records
        col = lambda m, j: m[:, j].toarray().ravel() > 0
        for p in Pc.itertuples():
            lo, hi = p.start - WIN, p.end + WIN
            w = np.where((pos >= lo) & (pos <= hi))[0]
            # lead SNP record
            cand = w[(pos[w] == p.lead_pos) & (rl[w] == 1) & (al[w] == 1)]
            if not len(cand):
                peak_rows.append({**p._asdict(), "status": "lead SNP not in panel"}); continue
            fr = [col(vp, j).sum() / max(col(vc, j).sum(), 1) for j in cand]
            fr = [min(f, 1 - f) for f in fr]
            jl = cand[int(np.argmin([abs(f - p.lead_MAF) for f in fr]))]
            sa, sc = col(vp, jl), col(vc, jl)
            nonsnp = w[~((rl[w] == 1) & (al[w] == 1)) & ~((rl[w] == al[w]) & (rl[w] > 1))]      # indels + SVs (MNPs excluded)
            units = {}
            for j in nonsnp:
                size = int(al[j] - rl[j])
                if abs(size) > SV_BP and j in r2e.index:
                    units.setdefault(("sv", int(r2e[j])), []).append(j)
                elif abs(size) <= SV_BP and size != 0:
                    units.setdefault(("indel", int(j)), []).append(j)
            best_tested = (np.nan, None)
            for (kind, uid), js in units.items():
                if kind == "sv":                                   # event = union over ALL its member records, not only those in the window
                    js = list(members[uid])
                car = np.zeros(vp.shape[0], bool); cal = np.zeros(vp.shape[0], bool)
                for j in js:
                    car |= col(vp, j); cal |= col(vc, j)
                ncal = int(cal.sum())
                both = cal & sc
                r2, dp = ld(sa[both].astype(float), car[both].astype(float)) if both.sum() >= 10 else (np.nan, np.nan)
                if ncal >= FLOOR:
                    if np.isfinite(r2) and not (r2 <= best_tested[0]):
                        best_tested = (r2, js[0])
                    continue
                if not (np.isfinite(r2) and r2 >= 0.2):
                    continue
                jr = min(js, key=lambda j: abs(pos[j] - p.lead_pos))             # representative: member nearest the lead
                a, b = int(pos[jr]), int(pos[jr] + rl[jr] - 1)
                gname, reg, gdist = locate(ch, a, b, genes, feats)
                ok = [O.loc[(ch, int(pos[j]), int(rl[j]), int(al[j]))] for j in js if (ch, int(pos[j]), int(rl[j]), int(al[j])) in O.index]
                ob = max(ok, key=lambda r: r.old_best_nlp) if ok else None
                n_car = int(car.sum())
                H.append(dict(peak=p.peak, chrom=ch, lead_pos=p.lead_pos, lead_nlp=p.lead_nlp, peak_axes=p.sig_axes,
                              kind=kind, event_id=uid if kind == "sv" else -1, rep_col=int(jr), n_records=len(js), pos=int(pos[jr]), ref_len=int(rl[jr]), alt_len=int(al[jr]),
                              size=int(al[jr] - rl[jr]), dist_to_lead=int(pos[jr] - p.lead_pos),
                              n_called=ncal, assembly_only=ncal == 78, n_carriers=n_car,
                              freq_called=n_car / ncal if ncal else np.nan, n_both=int(both.sum()), r2_lead=r2, dprime_lead=dp,
                              gene=gname, region=reg, gene_dist=gdist,
                              old_best_nlp=ob.old_best_nlp if ob is not None else np.nan,
                              old_best_axis=ob.old_best_axis if ob is not None else None,
                              old_sig_axes=ob.old_sig_axes if ob is not None else None))
            peak_rows.append({**p._asdict(), "status": "ok", "lead_multiallelic": len(cand) > 1,
                              "lead_n_called": int(sc.sum()), "best_tested_nonsnp_r2": best_tested[0]})
        print(f"  {ch} done", flush=True)
    Hd = pd.DataFrame(H)
    PK = pd.DataFrame(peak_rows)
    if len(Hd):
        top = Hd.sort_values("r2_lead", ascending=False).groupby("peak").head(1).set_index("peak")
        PK["n_hidden_r2_0.5"] = PK.peak.map(Hd[Hd.r2_lead >= 0.5].groupby("peak").size()).fillna(0).astype(int)
        PK["n_hidden_r2_0.8"] = PK.peak.map(Hd[Hd.r2_lead >= 0.8].groupby("peak").size()).fillna(0).astype(int)
        for c in ("kind", "pos", "size", "r2_lead", "n_called", "gene", "region", "old_best_nlp", "old_sig_axes"):
            PK[f"best_hidden_{c}"] = PK.peak.map(top[c])
        Hd = Hd.sort_values(["lead_nlp", "r2_lead"], ascending=[False, False])
    PK.to_csv(f"{OUT}/snp_peaks.csv", index=False); Hd.to_csv(f"{OUT}/hidden_variants.csv", index=False)
    ok = PK[PK.status == "ok"]
    print(f"\npeaks {len(PK)} | with a hidden non-SNP variant r2 >= 0.8: {(ok['n_hidden_r2_0.8'] > 0).sum()}, >= 0.5: "
          f"{(ok['n_hidden_r2_0.5'] > 0).sum()} | best TESTED non-SNP r2 >= 0.8: {(ok.best_tested_nonsnp_r2 >= 0.8).sum()}")
    print(f"hidden rows (r2 >= 0.2): {len(Hd)}; SV {int((Hd.kind == 'sv').sum())}, indel {int((Hd.kind == 'indel').sum())}; "
          f"assembly-only {int(Hd.assembly_only.sum())}")
    print(f"wrote {OUT}/snp_peaks.csv, hidden_variants.csv")


if __name__ == "__main__":
    main()
