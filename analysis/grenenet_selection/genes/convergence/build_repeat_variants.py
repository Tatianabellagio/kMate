#!/usr/bin/env python
"""Repeat-copy-number variants among the significant non-SNP hits, and the LEA / ELIP families.

Two questions:

1. Which significant non-SNP variants (SV insertions + deletions, small indels; MNPs excluded as
   substitutions) ADD OR REMOVE COPIES OF A TANDEM REPEAT UNIT, and where -- in a coding sequence
   (repeat-encoded protein segments change length), an intron / UTR, or a promoter?
   A variant is a repeat-copy change when its changed segment (ALT vs REF, common prefix/suffix
   trimmed) matches the reference sequence immediately beside it: for an insertion, the
   inserted bases equal the adjacent bases; for a deletion, the deleted bases are repeated
   right next to the deletion. Matching is >= MIN_ID identity over the segment against either
   flank (covering left- and right-shifted representations). The unit is the segment's smallest
   internal period.

2. LEA / ELIP. Is any significant variant of the non-SNP pool (small indels, MNPs, SVs -- SNPs
   were not part of this pool) inside or within FLANK bp of an LEA or
   ELIP family gene? The set is the 59-gene list of the earlier LEA/ELIP analyses (51
   Hundertmark & Hincha LEA + 8 ELIP-family; see lea_elip_genes()).

Every record at a pooled (chrom,pos,ref_len,alt_len) is used (split haplotype records). Site
effects come from build_sv_hit_dossier.tx_effect on every transcript.

Env: kmate (bcftools, Bio, network for UniProt). Compute node, a few minutes.
Writes results/repeat_variants.csv (every non-SNP hit record, repeat call + site effect),
repeat_variants_loci.csv (one row per locus), lea_elip_genes.csv, lea_elip_hits.csv.
"""
from __future__ import annotations
import os, subprocess, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sv_content as SC                                          # noqa: E402
import build_sv_hit_dossier as DS                                # noqa: E402

OUT = f"{HERE}/results"
PROJ = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
BCF = "/global/home/users/tbellg/miniforge3/envs/kmate/bin/bcftools"
K4 = ["chrom", "pos", "ref_len", "alt_len"]
MIN_ID = 0.90
FLANK = 2000


# ------------------------------------------------------------------------------------------------
def pool_alleles(V: pd.DataFrame) -> pd.DataFrame:
    """REF/ALT of every panel record matching a pooled (chrom,pos,ref_len,alt_len)."""
    rows = []
    for ch, g in V.groupby("chrom"):
        reg = f"{OUT}/_regions_{ch}.txt"
        g[["chrom", "pos"]].drop_duplicates().to_csv(reg, sep="\t", header=False, index=False)
        vcf = f"{PROJ}/panel/arch3/{ch.lower()}/merged_231_{ch.lower()}_final.vcf.gz"
        out = subprocess.run([BCF, "query", "-R", reg, "-f", "%CHROM\t%POS\t%REF\t%ALT\n", vcf],
                             capture_output=True, text=True, check=True).stdout
        os.remove(reg)
        for line in out.splitlines():
            c, p, r, a = line.split("\t")
            rows.append((c, int(p), len(r), len(a), r.upper(), a.upper()))
    A = pd.DataFrame(rows, columns=K4 + ["REF", "ALT"]).drop_duplicates()
    A = A.merge(V[K4].drop_duplicates(), on=K4)
    A["rec_id"] = A.chrom + ":" + A.pos.astype(str) + ":" + A.groupby(K4).cumcount().astype(str)
    return A


def trim(ref, alt):
    """-> (offset of the changed segment in REF, deleted part, inserted part)."""
    i = 0
    while i < min(len(ref), len(alt)) and ref[i] == alt[i]:
        i += 1
    j = 0
    while j < min(len(ref), len(alt)) - i and ref[-1 - j] == alt[-1 - j]:
        j += 1
    return i, ref[i:len(ref) - j], alt[i:len(alt) - j]


def period(s, min_match=0.9):
    a = np.frombuffer(s.encode(), dtype=np.uint8)
    for p in range(1, len(a) // 2 + 1):
        if (a[:-p] == a[p:]).mean() >= min_match:
            return p
    return len(a)


def ident(a, b):
    if len(a) != len(b) or not a:
        return 0.0
    return float((np.frombuffer(a.encode(), np.uint8) == np.frombuffer(b.encode(), np.uint8)).mean())


def repeat_call(r, ref):
    """Is the changed segment a copy of the reference sequence immediately beside it?"""
    return repeat_call_raw(ref[r.chrom], r.pos, r.REF, r.ALT)


def repeat_call_raw(chrom, pos, REF, ALT):
    off, dele, ins = trim(REF, ALT)
    seg = ins if len(ins) > len(dele) else dele
    kind = "insertion" if len(ins) > len(dele) else "deletion"
    if len(ins) and len(dele):
        kind = "complex(" + kind + ")"
    n = len(seg)
    if n == 0:
        return dict(kind="none", seg_len=0, repeat_copy_change=False)
    start = pos - 1 + off                       # 0-based: first base after the shared prefix
    left = chrom[max(0, start - n):start]                         # the n bases before the change
    right = chrom[start + len(dele):start + len(dele) + n]        # the n bases after it
    best = max(ident(seg, left), ident(seg, right))
    # no rotation step: a true copy-number change always equals the bases right beside it in one
    # of its two representations; rotating the unit only adds phase-broken false positives
    unit = period(seg)
    # copies of the unit already in the reference flank (right side, up to 50 units)
    u = seg[:unit]
    copies = 0
    look = chrom[start + len(dele):start + len(dele) + unit * 50]
    while copies < 50 and ident(look[copies * unit:(copies + 1) * unit], u) >= MIN_ID:
        copies += 1
    return dict(kind=kind, seg_len=n, seg=seg if n <= 2000 else seg[:2000] + "...", unit_len=unit,
                unit=u if unit <= 300 else u[:300] + "...", n_units_changed=round(n / unit, 2),
                flank_id=round(best, 3), ref_copies_right=copies,
                repeat_copy_change=best >= MIN_ID)


# ------------------------------------------------------------------------------------------------
def locus_rows(X: pd.DataFrame) -> pd.DataFrame:
    """Collapse records to loci: repeat_copy_change = any record; all_complex = every record
    complex; other columns from the first record (maf = max)."""
    X = X.copy()
    X["repeat_copy_change"] = X.repeat_copy_change.fillna(False).astype(bool)
    X["_cx"] = X.kind.astype(str).str.startswith("complex")
    g = X.groupby(K4, sort=False)
    out = g.first().reset_index()
    out["repeat_copy_change"] = g.repeat_copy_change.any().values
    out["all_complex"] = g._cx.all().values
    if "maf" in X:
        out["maf"] = g.maf.max().values
    return out.drop(columns="_cx")


def in_cds_vec(df, in_cds):
    out = np.zeros(len(df), bool)
    for ch, g in df.groupby("chrom"):
        out[df.index.get_indexer(g.index)] = in_cds(ch, g.pos.to_numpy())
    return out


LEA_ELIP_BED = f"{OUT}/lea_elip_ref/lea_elip.flank2kb.bed"


def lea_elip_genes() -> pd.DataFrame:
    """The 59-gene LEA/ELIP set of the earlier LEA/ELIP analyses (arabidopsismaster
    data/LEA_ELIP_genes_arabidopsis.tsv, via lea_elip_sv/lea_elip.flank2kb.bed on Drive):
    the 51 Hundertmark & Hincha (2008) LEA genes + 8 ELIP-family genes. The LEA/ELIP cell-type
    report uses 57 of them -- all but SEP1/SEP2 -- flagged in `in_57`."""
    G = pd.read_csv(LEA_ELIP_BED, sep="\t", header=None,
                    names=["chrom", "fstart", "fend", "gene", "family", "name", "bstart", "bend"])
    G["in_57"] = ~G.name.str.startswith("SEP")
    return G[["gene", "family", "name", "in_57"]]


def cds_mask_fn(tx):
    """chrom -> sorted merged CDS intervals; returns in_cds(chrom, pos array)."""
    iv = {}
    for t in tx.values():
        iv.setdefault(t["chrom"], []).extend(t["cds"])
    merged = {}
    for c, v in iv.items():
        v.sort(); m = []
        for s_, e_ in v:
            if m and s_ <= m[-1][1] + 1:
                m[-1][1] = max(m[-1][1], e_)
            else:
                m.append([s_, e_])
        merged[c] = (np.array([x[0] for x in m]), np.array([x[1] for x in m]))

    def in_cds(chrom, pos):
        st, en = merged.get(chrom, (np.array([0]), np.array([-1])))
        j = np.searchsorted(st, pos + 1, side="right") - 1   # first changed base is pos+1
        return (j >= 0) & (en[np.maximum(j, 0)] >= pos + 1)
    return in_cds


def background(ref, in_cds) -> pd.DataFrame:
    """Every panel indel/SV record with seed-mix (p0) MAF > 0.05 -- the testable set, approximately
    (the GEA filtered on its own MAF) -- repeat-called, one row per RECORD."""
    idx = np.load(f"{DS.lib.AF_STORE}/index_nonsnp.npz", allow_pickle=True)
    p0 = np.load(f"{DS.lib.AF_STORE}/p0_nonsnp.npy")
    ich = idx["chrom"].astype(str)
    parts = []
    for ch in SC.CHROMS:
        m = np.load(f"{PROJ}/panel/arch3/{ch.lower()}/var_pa_231_arch3_{ch.lower()}.meta.npz", allow_pickle=True)
        rl = m["ref_len"].astype(np.int64); al = m["alt_len"].astype(np.int64)
        ns = np.where((rl != 1) | (al != 1))[0]
        sel = np.where(ich == ch)[0]
        assert len(sel) == len(ns) and (idx["pos"][sel] == m["pos"][ns]).all()
        pp = p0[sel]; maf = np.minimum(pp, 1 - pp)
        ok = (np.nan_to_num(maf) > 0.05) & (rl[ns] != al[ns])      # GEA used MAF > 0.05
        keep = ns[ok]
        refs, alts, pos = m["ref"][keep], m["alt"][keep], m["pos"][keep].astype(np.int64)
        rows = [repeat_call_raw(ref[ch], int(p), str(r_).upper(), str(a).upper())
                for p, r_, a in zip(pos, refs, alts)]
        d = pd.DataFrame(rows)
        d["chrom"] = ch; d["pos"] = pos; d["ref_len"] = rl[keep]; d["alt_len"] = al[keep]
        d["in_cds"] = in_cds(ch, pos)
        d["maf"] = maf[ok]
        parts.append(d)
        print(f"  background {ch}: {len(d):,} testable indel/SV records", flush=True)
    B = pd.concat(parts, ignore_index=True)
    B["size"] = (B.alt_len - B.ref_len).abs()
    B["vclass"] = np.where(B["size"] > 50, "sv", "smallindel")          # as build_gea_pool.py
    return B


def main():
    V = pd.read_csv(f"{OUT}/variants_classified.csv")
    V["chrom"] = V.chrom.str.replace("^chr", "Chr", regex=True)
    NS = V[V.vclass.isin(["sv", "smallindel"])].copy()
    print(f"{len(NS)} non-SNP indel/SV hit loci ({(NS.vclass == 'sv').sum()} SV, {(NS.vclass == 'smallindel').sum()} small indel)")
    A = pool_alleles(NS)
    print(f"  {len(A)} panel records at those loci")
    ref = SC.load_ref()
    iv, tx, by_gene = DS.load_tair_features()
    RC = pd.DataFrame([repeat_call(r, ref) for r in A.itertuples()], index=A.index)
    A = pd.concat([A, RC], axis=1)
    EF = pd.DataFrame([DS.site_effect(r, r.ALT, ref, iv, tx, by_gene) for r in A.itertuples()], index=A.index)
    A = pd.concat([A, EF], axis=1)
    A = A.merge(NS[K4 + ["vclass", "in_gea", "in_gwas", "gea_best_axis", "gea_nlp", "gwas_n_gardens",
                         "tier", "gene", "nearest_gene", "dist_to_gene"]], on=K4, how="left")
    A.to_csv(f"{OUT}/repeat_variants.csv", index=False)

    # one row per locus: repeat change if ANY record is; effect from the most severe record
    A["_sev"] = A.site_feature.map(DS.SEVERITY).fillna(0)
    Lr = (A.sort_values(["repeat_copy_change", "_sev"], ascending=False).groupby(K4, sort=False).first().reset_index())
    Lr["n_rec"] = Lr.set_index(K4).index.map(A.groupby(K4).size())
    Lr["rep_records"] = Lr.set_index(K4).index.map(A.groupby(K4).repeat_copy_change.sum())
    # same per-locus rule as the background: repeat if ANY record is, complex only if ALL are
    agg = locus_rows(A[K4 + ["kind", "repeat_copy_change"]])
    Lr = Lr.drop(columns=["repeat_copy_change"]).merge(
        agg[K4 + ["repeat_copy_change", "all_complex"]], on=K4, how="left")
    Lr.drop(columns="_sev").to_csv(f"{OUT}/repeat_variants_loci.csv", index=False)

    # gene function for every gene hit in a coding sequence, UTR or intron
    genes = sorted({g for g in Lr.loc[Lr.site_feature != "", "site_effect_gene"] if str(g).startswith("AT")})
    gf = f"{OUT}/repeat_variants_genes.csv"
    if not (os.path.exists(gf) and set(pd.read_csv(gf).gene) >= set(genes)):
        sys.path.insert(0, f"{DS.GEA}/r2_gea_nonsnp/phase1_replication")
        import annotate_genes_tair_uniprot as AG
        AG.annotate(genes).to_csv(gf, index=False)
    rep = Lr[Lr.repeat_copy_change.fillna(False).astype(bool)]
    print(f"\nrepeat-copy changes: {len(rep)}/{len(Lr)} loci "
          f"({100*len(rep)/len(Lr):.0f}%); by class: {rep.vclass.value_counts().to_dict()}")
    print(pd.crosstab(Lr.site_feature.replace('', '(intergenic)'), Lr.repeat_copy_change).to_string())

    # ---- background: are repeat-copy changes enriched among the hits? --------------------
    in_cds = cds_mask_fn(tx)
    bgf = f"{OUT}/repeat_variants_background_v2.csv.gz"
    if os.path.exists(bgf):
        B = pd.read_csv(bgf)
    else:
        B = background(ref, in_cds); B.to_csv(bgf, index=False)
    B = locus_rows(B)                              # one row per locus, same rule as the hits
    Lr["in_cds"] = in_cds_vec(Lr, in_cds)
    Lr["size"] = (Lr.alt_len - Lr.ref_len).abs()
    Lr["inframe"] = Lr["size"] % 3 == 0
    B["inframe"] = B["size"] % 3 == 0
    # same universe on both sides: hits that are themselves in the testable set (founder MAF >= 0.05)
    Lr["in_background"] = Lr.set_index(K4).index.isin(B.set_index(K4).index)
    print(f"\nhits inside the testable background set: {int(Lr.in_background.sum())}/{len(Lr)} "
          f"(the rest have seed-mix p0 MAF <= 0.05; {int((~Lr.in_background & Lr.in_gwas.astype(bool)).sum())} of them are GWAS hits)")
    Lr["maf"] = Lr.set_index(K4).index.map(B.set_index(K4).maf)
    Hh = Lr[~Lr.all_complex & Lr.in_background]
    Bb = B[~B.all_complex]
    print("\n== repeat-copy change: hits vs testable background (loci, complex excluded) ==")
    from scipy.stats import fisher_exact
    for lab, hm, bm in [("all", slice(None), slice(None)),
                        ("small indel", Hh.vclass == "smallindel", Bb.vclass == "smallindel"),
                        ("SV", Hh.vclass == "sv", Bb.vclass == "sv"),
                        ("in CDS", Hh.in_cds, Bb.in_cds),
                        ("in CDS, in-frame", Hh.in_cds & Hh.inframe, Bb.in_cds & Bb.inframe),
                        ("1 bp", Hh["size"] == 1, Bb["size"] == 1),
                        ("2-49 bp", Hh["size"].between(2, 49), Bb["size"].between(2, 49))]:
        h, b = Hh[hm], Bb[bm]
        a = int(h.repeat_copy_change.fillna(False).astype(bool).sum())
        c = int(b.repeat_copy_change.fillna(False).astype(bool).sum())
        p = fisher_exact([[a, len(h) - a], [c, len(b) - c]])[1]
        print(f"{lab:<18} hits {a}/{len(h)} ({100*a/max(len(h),1):.0f}%)   background {c:,}/{len(b):,} "
              f"({100*c/max(len(b),1):.0f}%)   Fisher p {p:.2g}")
    Lr.drop(columns="_sev", errors="ignore").to_csv(f"{OUT}/repeat_variants_loci.csv", index=False)
    print(f"hits in CDS: {int(Hh.in_cds.sum())}/{len(Hh)} ({100*Hh.in_cds.mean():.1f}%);  background "
          f"{int(Bb.in_cds.sum()):,}/{len(Bb):,} ({100*Bb.in_cds.mean():.1f}%)")

    # ---- LEA / ELIP ------------------------------------------------------------------------
    G = lea_elip_genes()
    GG = DS.lib.load_genes()
    G = G.merge(GG[["gene", "chrom", "start", "end", "strand"]].drop_duplicates("gene"), on="gene", how="left")
    G.to_csv(f"{OUT}/lea_elip_genes.csv", index=False)
    print(f"\nLEA/ELIP set: {len(G)} genes ({(G.family == 'LEA').sum()} LEA, {(G.family == 'ELIP').sum()} ELIP); "
          f"{G.chrom.isna().sum()} without TAIR10 coordinates")
    hits = []
    for g in G.dropna(subset=["chrom"]).itertuples():
        m = V[(V.chrom == g.chrom) & (V.pos >= g.start - FLANK) & (V.pos <= g.end + FLANK)]
        for v in m.itertuples():
            d = 0 if g.start <= v.pos <= g.end else min(abs(v.pos - g.start), abs(v.pos - g.end))
            hits.append(dict(gene=g.gene, family=g.family, name=g.name, in_57=g.in_57, chrom=v.chrom,
                             pos=v.pos, ref_len=v.ref_len, alt_len=v.alt_len, vclass=v.vclass,
                             dist=d, in_gea=v.in_gea, in_gwas=v.in_gwas, gea_nlp=v.gea_nlp,
                             gea_best_axis=v.gea_best_axis, gwas_n_gardens=v.gwas_n_gardens, tier=v.tier))
    H = pd.DataFrame(hits)
    if len(H):
        H = H.merge(Lr[K4 + ["repeat_copy_change", "unit_len", "n_units_changed", "site_feature",
                             "protein_effect", "isoform_effects"]], on=K4, how="left")
    H.to_csv(f"{OUT}/lea_elip_hits.csv", index=False)
    pd.set_option("display.width", 300); pd.set_option("display.max_colwidth", 80)
    print(f"significant variants within {FLANK} bp of an LEA/ELIP gene: {len(H)}")
    if len(H):
        print(H.to_string(index=False))


if __name__ == "__main__":
    main()
