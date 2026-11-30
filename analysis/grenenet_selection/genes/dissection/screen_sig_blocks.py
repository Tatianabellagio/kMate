#!/usr/bin/env python
"""Functional-context screen of every significant SV / small-indel / non-SNP GEA
block-lead variant, judged AT THE VARIANT'S OWN POSITION (not the block's
attributed genes).

Motivation (the CARK lesson)
----------------------------
A clq0.9 tiling+merge block can be attributed to a gene its lead variant does not
touch: for the sparse SV class, `merge_small_blocks` chains empty blocks backward,
so the WZA unit balloons to tens of kb and the causal-candidate SV can sit in a
gene desert far from the block's overlapping genes (see genes_expl/README.md,
CARK8/9 <- a 5.1 kb insertion ~29 kb away, r²≤0.05 to CARK). A distal, unlinked SV
has no obvious functional handle. So to find REAL candidates we ask, per
significant lead variant: does IT physically fall in a gene body (CDS / UTR /
intron), a promoter (≤1 kb upstream, strand-aware), a TE, or intergenic space?
The answer is the project's one location rule (`lib.locate`, shared with the SV catalogue and the burden models):
an SV by its two flanking bases (read from `sv_event_catalog.csv` for v2 units), anything else by its REF span;
TAIR10 gene models without the TE-derived "genes". `classify` only maps it to this screen's tier names.

Significance set
----------------
Union over cls in {sv, smallindel, nonsnp} x axis in {bio1..19, pc1} of the
per-class genome-wide Bonferroni (0.05/n, MAF>0.05) block-LEAD hits from the raw
LFMM p in tile_cr50 (production: MAF 0.05 + call rate 0.50, SVs as events). NB: raw uncalibrated p (matches the
newpeak dotgrid); treat as a candidate net, not a calibrated hit list.

Outputs (genes_expl/):
  sig_block_functional_screen.csv   one row per unique lead variant: position,
     class(es), best axis/nlp, n_axes, MAF, genomic context (tier + gene +
     sub-region + strand + distance), promoter/TE flags, block tagging-artifact
     flag (block-span genes != variant gene), + gene annotation for genic/promoter.
env: kmate.  Run on a compute node (GFF parse + optional API annotation).
"""
from __future__ import annotations
import os, sys, importlib.util as ilu
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))
import lib
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(HERE)),
                                "r2_gea_nonsnp", "phase1_replication", "multiaxis"))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "blocks"))

# 2026-10-01: the re-run GEA (MAF 0.05 + founder call rate 0.50; SV/non-SNP on
# truvari events). The pre-filter dir was wza_in_clq09_tile.
WZAIN = f"{lib.GEA}/r2_gea_nonsnp/phase1_replication/results/multiaxis/tile_cr50{lib.VSUF}"
AXES = [f"bio{i}" for i in range(1, 20)] + ["pc1"]
CLASSES = ["sv", "smallindel", "nonsnp"]
TE_ABOVE_PROMOTER = True                       # project-wide default (2026-10-01). Set False (the NEW candidate list,
                                               # 2026-10-02) to let a promoter call win over a TE overlap; `te_overlap` is
                                               # recorded either way.
PROM_BP = lib.PROM_BP                          # the project-wide promoter window (read only: it is lib's)
PROXIMAL_BP = 5000                             # "near a gene" cutoff


# ------------------------------------------------------------------ significance
def sig_leads():
    rows = []
    for cls in CLASSES:
        for ax in AXES:
            f = f"{WZAIN}/lfmm_{cls}_gen9_{ax}.csv"
            if not os.path.exists(f):
                continue
            d = pd.read_csv(f)
            d = d[(d.MAF > 0.05) & d.block.notna() & (d.block != "")].copy()
            if not len(d):
                continue
            d["nlp"] = -np.log10(d.pval.clip(lower=1e-300))
            bonf = -np.log10(0.05 / len(d))
            L = d.loc[d.groupby("block")["nlp"].idxmax()]      # block lead
            sig = L[L.nlp > bonf]
            for _, r in sig.iterrows():
                rows.append((cls, ax, r.block, int(r.unit), r.chrom, int(r.pos), int(r.ref_len),
                             int(r.alt_len), float(r.MAF), float(r.nlp)))
    C = pd.DataFrame(rows, columns=["cls", "axis", "block", "unit", "chrom", "pos",
                                    "ref_len", "alt_len", "MAF", "nlp"])
    # dedup to unique unit (chrom, pos, ref_len, alt_len is not a key: 14% of non-SNP records share one)
    key = ["unit"]
    g = C.sort_values("nlp", ascending=False).groupby(key)
    out = g.first().reset_index()[key + ["chrom", "pos", "ref_len", "alt_len", "MAF"]]
    out["size"] = (out.alt_len - out.ref_len).abs()
    out["vclass"] = np.where(out["size"] == 0, "snp",
                             np.where(out["size"] > 50, "sv", "smallindel"))
    out["best_axis"] = g["axis"].first().values
    out["best_nlp"] = g["nlp"].max().values
    out["n_axes"] = g["axis"].nunique().values
    out["sig_classes"] = g["cls"].apply(lambda s: ",".join(sorted(set(s)))).values
    out["block"] = g["block"].first().values                  # block of strongest hit
    return out.sort_values("best_nlp", ascending=False).reset_index(drop=True)


# ------------------------------------------------------------------ gene models
def load_gff():
    """(genes, {cds, u5, u3, exon}, TEs) of the project's gene models (`lib.gene_models`: TAIR10 without the TE-derived
    "genes"), for callers that draw or scan features. Locating a variant is `classify`, i.e. `lib.locate`."""
    g = lib.gene_models()
    G = lib.location_genes()[["chrom", "start", "end", "strand", "gene"]].copy()
    par = g.attr.str.extract(r"Parent=([^;,]+)")[0].str.split(".").str[0]
    sub = {k: g.loc[g.feat == f, ["chrom", "start", "end"]].assign(gene=par[g.feat == f]).reset_index(drop=True)
           for k, f in (("cds", "CDS"), ("u5", "five_prime_UTR"), ("u3", "three_prime_UTR"), ("exon", "exon"))}
    TE = g.loc[g.feat == "transposable_element", ["chrom", "start", "end"]].reset_index(drop=True)
    return G, sub, TE


# ------------------------------------------------------------------ classify
TIER = {"CDS": "1_CDS", "UTR": "2_UTR", "promoter": "3_promoter", "intron": "5_intron", "TE": "6_TE"}
UNITS_NPZ = f"{lib.SV_ADAPTIVE}/nonsnp_event_units.npz"           # the panel version's event layer (KMATE_PANEL)
CATALOG = f"{lib.SV_ADAPTIVE}/sv_event_catalog.csv"


def sv_flanks(C):
    """flank_left / flank_right of every row (NaN where not needed): given as columns, else for v2 `unit`s read from the
    SV catalogue for SV events (`{chrom}|{rec0}`, the event's first record) and computed from the representative record's
    alleles for the other units located by their flanks (REF or ALT > 50 bp, `lib.located_by_flanks`); else None (then
    `ref` / `alt` columns must be given)."""
    if {"flank_left", "flank_right"} <= set(C.columns):
        return C.flank_left.to_numpy(), C.flank_right.to_numpy()
    if "unit" not in C.columns:
        return None, None
    U = np.load(UNITS_NPZ, allow_pickle=True)
    u = C.unit.to_numpy(np.int64)
    key = C.chrom.astype(str).to_numpy() + "|" + U["rec0"][u].astype(str)
    F = pd.read_csv(CATALOG, usecols=["key", "flank_left", "flank_right"]).set_index("key").reindex(key)
    L, R = F.flank_left.to_numpy(dtype=float, copy=True), F.flank_right.to_numpy(dtype=float, copy=True)   # written below
    need = lib.located_by_flanks(C.ref_len, C.alt_len)
    event = np.abs(U["dlen"][u]) > lib.SV_MIN_BP
    assert not np.isnan(L[need & event]).any(), f"{int(np.isnan(L[need & event]).sum())} SV event units are not in the catalogue"
    rest = np.flatnonzero(need & ~event)                         # long replacements: one record per unit
    if rest.size:
        sys.path.insert(0, os.path.join(lib.GEA, "genes", "convergence", "v2"))
        import units as V2U
        A = V2U.rep_alleles(u[rest])
        L[rest], R[rest] = lib.flanks(A.pos.to_numpy(), A.ref.tolist(), A.alt.tolist())
    return L, R


def classify(C):
    """Where each variant sits, by the project's location rule (`lib.locate`), in this screen's columns:
    tier (1_CDS 2_UTR (UTR or a non-coding transcript's exon) 3_promoter 5_intron 6_TE, intergenic split into 7_proximal_intergenic <= PROXIMAL_BP from a gene and
    8_gene_desert), region (UTR as 5'UTR / 3'UTR / non-coding exon), gene (the gene the location refers to), strand (its strand),
    te_overlap (a located position touches a reference TE, whatever wins), nearest_gene / dist_to_gene, prom_genes (every
    promoter it sits in, nearest TSS first; divergent pairs share upstream DNA), n_prom_genes, prom_gene_nearest_tss,
    loc_lo / loc_hi (the positions located: an SV's two flanking bases, else the REF span).
    Needs chrom, pos, ref_len, alt_len, and for SVs flank_left / flank_right, ref / alt, or a v2 `unit` column.
    TE_ABOVE_PROMOTER = False: the promoter call outranks a TE overlap (the v2 candidate list)."""
    fl, fr = sv_flanks(C)
    ref, alt = (C.ref.to_numpy(), C.alt.to_numpy()) if fl is None and {"ref", "alt"} <= set(C.columns) else (None, None)
    L = lib.locate(C.chrom, C.pos, C.ref_len, C.alt_len, ref, alt, fl, fr, promoter_first=not TE_ABOVE_PROMOTER)
    T = lib.location_layers_touched(C.chrom, C.pos, C.ref_len, C.alt_len, ref, alt, fl, fr)
    G = lib.location_genes()
    gm = lib.gene_models()
    u5 = lib.merged_intervals(gm.query("feat == 'five_prime_UTR'")); u3 = lib.merged_intervals(gm.query("feat == 'three_prime_UTR'"))
    ch, lo, hi = C.chrom.to_numpy(object), L.lo.to_numpy(), L.hi.to_numpy()
    sv = lib.located_by_flanks(C.ref_len, C.alt_len)                   # located by its two flanks
    at = lambda iv: np.where(sv, lib.hit_intervals(iv, ch, lo, lo) | lib.hit_intervals(iv, ch, hi, hi), lib.hit_intervals(iv, ch, lo, hi))
    is5, is3 = at(u5), at(u3)
    nearest = np.full(len(C), "", dtype=object); dist = np.full(len(C), np.nan)
    for c in np.unique(ch):                        # nearest gene to the located span (flank to flank for an SV)
        g = G[G.chrom == c]; st, en, gn = g.start.to_numpy(), g.end.to_numpy(), g.gene.to_numpy()
        for i in np.flatnonzero(ch == c):
            d0 = np.maximum.reduce([st - hi[i], lo[i] - en, np.zeros(len(st), np.int64)])
            j = int(np.argmin(d0)); nearest[i], dist[i] = gn[j], d0[j]
    loc = L.location.to_numpy()
    tier = np.array([TIER.get(x, "") for x in loc], dtype=object)
    ig = loc == "intergenic"
    tier[ig] = np.where(dist[ig] <= PROXIMAL_BP, "7_proximal_intergenic", "8_gene_desert")
    region = np.where(loc == "UTR", np.where(is5, "5'UTR", np.where(is3, "3'UTR", "non-coding exon")), loc)
    strand = L.gene.map(G.drop_duplicates("gene").set_index("gene").strand).fillna("").to_numpy()
    C = C.copy()
    C["tier"] = tier; C["region"] = region; C["gene"] = L.gene.to_numpy(); C["strand"] = strand
    C["te_overlap"] = T["TE"]; C["nearest_gene"] = nearest; C["dist_to_gene"] = dist
    C["prom_genes"] = L.prom_genes.str.replace(";", ",").to_numpy()
    C["n_prom_genes"] = [0 if not v else v.count(";") + 1 for v in L.prom_genes]
    C["prom_gene_nearest_tss"] = [v.split(";")[0] for v in L.prom_genes]
    C["loc_lo"], C["loc_hi"] = lo, hi             # the positions located: an SV's two flanks, else the REF span
    return C, G


# ------------------------------------------------------------ block tagging flag
def block_span_genes(C, G):
    """Genes overlapping each block's TILING span (the dotgrid attribution) -> flag
    when the variant's own gene is NOT among them (CARK-type merge artifact)."""
    import blocks_tiling as bt
    spans = {}
    for ch in lib.CHROMS:
        b = bt.load_blocks(0.9, ch)
        ends = b.end_pos.to_numpy(np.int64)
        for i in range(len(b)):
            lo = 1 if i == 0 else int(ends[i - 1]) + 1
            hi = int(ends[i]) if i < len(b) - 1 else 10**9
            spans[f"{ch}_{i}"] = (ch, lo, hi)
    battr, flag = [], []
    for _, r in C.iterrows():
        sp = spans.get(r.block)
        if sp is None:
            battr.append(""); flag.append(False); continue
        ch, lo, hi = sp
        gs = G[(G.chrom == ch) & (G.end >= lo) & (G.start <= hi)].gene.tolist()
        battr.append(";".join(gs))
        # artifact: block attributes gene(s) but the variant's own gene is not among
        # them (CARK-type — the lead variant sits outside the block's genes)
        flag.append(bool(gs) and (r.gene not in gs))
    C = C.copy()
    C["block_span_genes"] = battr
    C["block_gene_mismatch"] = flag
    return C


# ------------------------------------------------------------ gene annotation
def annotate(C):
    annp = os.path.join(os.path.dirname(HERE), "phase1_replication",
                        "annotate_genes_tair_uniprot.py")
    spec = ilu.spec_from_file_location("ann_tu", annp)
    mod = ilu.module_from_spec(spec); spec.loader.exec_module(mod)
    want = sorted(set(C.loc[C.tier.isin(["1_CDS", "2_UTR", "3_promoter",
                                         "4_exon_noncoding", "5_intron"]), "gene"])
                  - {""})
    print(f"annotating {len(want)} candidate genes ...", flush=True)
    A = mod.annotate(want).set_index("gene")
    for col in ("symbol", "protein_name", "categories"):
        C[col] = C["gene"].map(A[col]) if col in A else ""
    return C


def main():
    C = sig_leads()
    print(f"unique significant lead variants: {len(C)} "
          f"({(C.vclass=='sv').sum()} sv, {(C.vclass=='smallindel').sum()} indel)")
    C, G = classify(C)
    C = block_span_genes(C, G)
    C = annotate(C)
    C = C.sort_values(["tier", "best_nlp"], ascending=[True, False])
    cols = ["unit", "chrom", "pos", "ref_len", "alt_len", "size", "vclass", "sig_classes",
            "best_axis", "best_nlp", "n_axes", "MAF", "tier", "region", "gene",
            "symbol", "protein_name", "categories", "strand", "te_overlap",
            "nearest_gene", "dist_to_gene", "prom_genes", "n_prom_genes",
            "prom_gene_nearest_tss", "block", "block_span_genes",
            "block_gene_mismatch"]
    out = f"{HERE}/sig_block_functional_screen{lib.VSUF}.csv"
    C[cols].to_csv(out, index=False)
    print(f"wrote {out}")
    print("\ntier counts (all classes):")
    print(C.tier.value_counts().sort_index().to_string())
    print("\ntier x SV only:")
    print(C[C.vclass == "sv"].tier.value_counts().sort_index().to_string())


if __name__ == "__main__":
    main()
