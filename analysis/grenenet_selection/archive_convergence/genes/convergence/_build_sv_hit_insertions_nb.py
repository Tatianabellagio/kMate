#!/usr/bin/env python
"""Build+execute the notebook: the significant SV insertions -- cargo vs background, and what each is.

Merges what used to be sv_hit_cargo.ipynb (hits vs background) and sv_hit_dossier.ipynb (per locus).
Load-only from build_sv_cargo.py / build_sv_hit_dossier.py / build_sv_hit_annotation.py outputs in
genes/convergence/results. Content class and TE columns come from the project's one source
(sv_event_gcargo.csv `cls`; graffite/sv_repeat_class_records.csv), via sv_content.record_content.
`basic` env, compute node.
"""
import os
import nbformat as nbf
from nbformat.v4 import new_notebook, new_markdown_cell, new_code_cell
from nbconvert.preprocessors import ExecutePreprocessor

HERE = os.path.dirname(os.path.abspath(__file__))
GEA = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = f"{GEA}/notebooks/sv_hit_insertions.ipynb"

md_title = r"""# The significant SV insertions: what they carry, and what each one is

The gene layers under `genes/` ask of every GEA/GWAS hit: **does it disrupt or flank a TAIR10 gene?**
For a *deletion* that is the whole question -- its content is TAIR10 sequence. For an *insertion* it
is half the question: the inserted sequence is absent from TAIR10, so an insertion with no gene handle
at its site could still carry a gene copy, a transposable element, or sequence new to the species.

This notebook takes the **193 SV insertions among the 3,019 pooled GEA+GWAS hits** (181 GEA, 12
GWAS-only) and answers both halves:

- **Sections 1-5 -- is what they carry unusual?** Each hit is compared with the ~10.7k insertions
  common enough to have been tested, on content class, raw descriptions, landing site and position.
- **Sections 6-12 -- what is each one?** Locus by locus: the identity of the inserted sequence, the
  consequence at its landing site (every transcript), the gene's function, and how well the panel
  supports the call.

## One source for what an insertion carries

Content is **not** classified here. It is read from the SV work in `r1_sv_negative_selection`, the
single source the whole project uses (`sv_content.record_content`):

| source | what it gives |
|---|---|
| **content class** (`sv_event_gcargo.csv`, column `cls`; `_sv_gcargo_classes.py`) | 8 classes per Truvari SV event, from TE content x gene content -- the class used throughout (`content_class`) |
| **TE classification of the allele** (`graffite/sv_repeat_class_records.csv`; `_te_classify.py`: RepeatMasker `-s` with the RepBase *A. thaliana* library on the whole ALT allele) | per record: `span_te` (fraction of the allele masked as TE), `cargo` (te_full >= 0.8 / te_most >= 0.5 / te_partial >= 0.2 / te_trace > 0 / non_te), `top_family`, `top_superfamily`, `top_div` (% divergence from the consensus), `n_te_families`, GraffiTE's TSD call |
| **genes carried in a carrier assembly** (`asm_genes/`, Liftoff TAIR10 genes inside the placed insertion, with their relation to the site: local_dup / dispersed_dup / relocated / allelic / organellar; Helixer-only models in `helixer_only_proteins.csv`) | which Col-0 gene, if any, the insertion carries, and whether that gene also sits elsewhere |

A record maps to its class through its event: record -> `event_key` -> representative record (`rep_key`)
-> `cls`. The event's TE content is its representative record's.

Two further descriptions are **evidence only** -- they never move a locus between classes:

| source | question it answers |
|---|---|
| **carrier-assembly annotation** (the insertion lifted back into an assembly that carries it: Helixer genes, Liftoff-projected Col-0 genes, TRASH satellites, repeat compartments; bp-level) | what is annotated where this sequence actually sits? |
| **the TAIR10 flank** (blastn vs +/-5 kb around the site) | is it simply one more copy of the sequence beside it? |

And five annotation layers on the hits only (`build_sv_hit_annotation.py`): structural signatures at
the insertion point in the carrier, mmseqs recurrence against all 172k panel insertions, blastx against
the UniProt proteome, the landing site in the carrier's own gene models, and Tandem Repeat Finder. They
add the `LAYERS:` line on each card. Section 6 reports what each delivers.

Two rules matter for reading the class:

- **A gene class needs a carried gene**: a TAIR10 gene with >= 50% of its CDS inside the insertion in a
  carrier assembly (the TE's own genes never count), or a carrier-only Helixer gene whose protein's best
  match is a non-TE Col-0 gene. **Gene-BODY overlap is not cargo**: an insertion sitting in an intron is
  inside a gene model because the gene spans the intron -- that is where it landed, not what it carries.
- **An insertion not placed in any carrier assembly has no gene call** (`gene_called` = False) and is
  classified by TE content alone, so for those loci "no gene" means "gene content unknown".

## Per-locus detail (sections 6-12), from `build_sv_hit_dossier.py`

The sequence itself (GC, dustmasker low-complexity, tandem period), the carrier assembly at bp level,
and the TAIR10 landing site **for every transcript of every gene the changed span touches** -- for
coding changes the full mutant protein, for introns the distance to the splice site -- plus gene
function from TAIR GO + UniProt.

## Two facts about the panel that the join depends on (verified in `build_sv_cargo.py`)

1. **One insertion is usually several arch3 records.** At a hit position the panel carries a median 3
   (max 29) records with identical `(pos, ref_len, alt_len)` but *different* ALT sequences -- the same
   insertion on different founder haplotypes, split by internal SNPs, each carried by a disjoint founder
   subset. One row per locus is used throughout (majority content class over the split records,
   best-record evidence); the loci whose records disagree are listed in section 5.
2. **`af_store/index_nonsnp` is exactly the panel's non-SNP records in panel order**, so a record ordinal
   maps to one af_store row with no four-field-key ambiguity.

## What "background" means here

The GEA ran at MAF > 0.05 per record, so the comparison set is every insertion locus with at least one
record at minor-allele frequency >= 0.05 -- **~10,700 "eligible" loci** (exact count printed below; it
includes the hits that pass the cut) -- collapsed the same way as the hits. The rare insertions (57.5%
are private to one founder) are deliberately not the comparator: they are larger (median ~1.1 kb vs
~230 bp) and could never have been hits."""

code_setup = r'''import os, re
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from scipy import stats
plt.rcParams.update({'figure.dpi':110,'font.size':8,'axes.linewidth':0.6})
pd.set_option("display.width", 320); pd.set_option("display.max_colwidth", 400); pd.set_option("display.max_rows", 400)

GEA = os.path.abspath(".."); R = f"{GEA}/genes/convergence/results"
K4 = ["chrom","pos","ref_len","alt_len"]
# approximate TAIR10 centromere midpoints (Mb); pericentromere = within 2.5 Mb
CEN = {"Chr1":15.086,"Chr2":3.607,"Chr3":13.587,"Chr4":3.956,"Chr5":11.725}
CHRLEN = {"Chr1":30.43,"Chr2":19.70,"Chr3":23.46,"Chr4":18.59,"Chr5":26.98}
# content class: sv_event_gcargo.csv `cls`, in its display order, with the colours of
# sv_insertion_cargo_repeatmasker.ipynb
CONTENT = ["TE","partial TE","known gene + TE","unannotated gene + TE",
           "known gene, no TE","unannotated gene, no TE","simple repeat","nothing identified"]
CCOL = {"known gene + TE":"#5E7F46","known gene, no TE":"#1F3315","unannotated gene + TE":"#D48241",
        "unannotated gene, no TE":"#C9A227","TE":"#B04A00","partial TE":"#E8BE97",
        "simple repeat":"#8C8C8C","nothing identified":"#BDBDBD"}
GENE_CLASSES = ["known gene + TE","unannotated gene + TE","known gene, no TE","unannotated gene, no TE"]
# TE span of the allele: graffite/sv_repeat_class_records.csv `cargo`
CARGO = ["te_full","te_most","te_partial","te_trace","non_te"]
KCOL = {"te_full":"#B04A00","te_most":"#D17A3A","te_partial":"#E8BE97","te_trace":"#F3DDC6","non_te":"0.6"}
SITES = ["CDS","intron","UTR / ncRNA exon","other genic","promoter (<2 kb)","intergenic","TE gene","pseudogene","TE region","gene desert"]
SCOL = dict(zip(SITES, ["#D55E00","#E69F00","#F0E442","#999933","#009E73","#56B4E9","#CC79A7","#AA4499","#882255","0.6"]))
ZERO = "0.6"

def style(ax, axis="both"):
    ax.set_axisbelow(True); ax.grid(color="0.88", lw=0.7, axis=axis)
    for sp in ax.spines.values(): sp.set_visible(False)
def note(ax, txt, loc=(0.03,0.93), **kw):
    ax.annotate(txt, xy=loc, xycoords="axes fraction", fontsize=8, color="0.3", **kw)
def pfmt(p): return f"{p:.1e}" if p < 1e-4 else f"{p:.3f}"
def boolcol(df, cols):
    for c in cols:
        if c in df: df[c] = df[c].astype(str).str.lower().eq("true")
    return df

# one row per hit locus: the dossier table already carries every column of sv_hit_cargo.csv
D = pd.read_csv(f"{R}/sv_hit_dossier.csv", keep_default_na=False)
for c in ["size","n_rec","n_content","n_events","freq_sum","span_te","span_simple","top_div","gea_nlp",
          "dist_to_gene","gwas_n_gardens","gc","dust_frac","max_trash","max_flank_adj","max_helixer_cds",
          "max_liftoff_cds","n_called","n_carriers","n_genes_hit"]:
    D[c] = pd.to_numeric(D[c], errors="coerce")
D = boolcol(D, ["gene_handle","helixer_hit","liftoff_hit","trash_hit","repeat_hit","in_gea","in_gwas",
                "carrier_evidence","gene_called"])
D["cen_dist"] = [abs(p/1e6 - CEN[c]) for c, p in zip(D.chrom, D.pos)]
D["peri"] = D.cen_dist <= 2.5
D["tier"] = D.tier.replace("", "none")
D["test"] = np.where(D.in_gea, "GEA", "GWAS-only")

# the annotation layers (build_sv_hit_annotation.py), hits only. Added as ANNOTATION: they never
# change content_class. Colliding columns -- `rec_*` (the dossier's are the per-record GEA replay, the
# layer's are mmseqs recurrence) and the TE columns (same source, dossier = locus majority/median) --
# keep the dossier's copy; only new columns are taken.
A = pd.read_csv(f"{R}/sv_hit_annotation_loci.csv", keep_default_na=False)
D = D.merge(A.drop(columns=[c for c in A.columns if c in D.columns and c not in K4]), on=K4, how="left")
for c in ["top_family_frac","n_te_families","tsd_len","str_ltr_len","str_tir_len","str_tsd_len","str_polyA",
          "rec_n_loci","rec_n_chrom","rec_n_records","rec_top_id","prot_aa","prot_pident","prot_frac_aa",
          "trf_period","trf_copies","trf_pct_match","trf_span","car_hx_frac","car_hx_cds_frac",
          "car_lo10_frac","car_lo12_frac"]:
    D[c] = pd.to_numeric(D[c], errors="coerce")
D["prot_is_te"] = D.prot_is_te.astype(str).eq("True")
D["has_te"] = D.span_te > 0                   # any TE sequence in the allele (RepBase masking)
D["simple_only"] = ~D.has_te & (D.span_simple > 0)
D["recurs"] = D.rec_n_loci > 1
MIN_REAL_TSD = 4                             # below this a flanking direct repeat is chance (see s.6)
D["real_tsd"] = D.str_tsd_len >= MIN_REAL_TSD
D["graffite_tsd"] = D.tsd_status.astype(str).eq("PASS")
L = D                                        # the comparison sections read it as `L`

BG = pd.read_csv(f"{R}/sv_insertion_loci_background.csv", keep_default_na=False)
for c in ["size","n_rec","freq_max","maf_max","freq_sum","span_te","n_called"]:
    BG[c] = pd.to_numeric(BG[c], errors="coerce")
BG = boolcol(BG, ["helixer_hit","liftoff_hit","trash_hit","repeat_hit","gene_called"])
BG["cen_dist"] = [abs(p/1e6 - CEN[c]) for c, p in zip(BG.chrom, BG.pos)]
E = BG[BG.maf_max >= 0.05].copy()            # eligible for the MAF>0.05 GEA
print(f"loci without an event class (records outside the Truvari event map): "
      f"hits {int((D.content_class=='').sum())}, eligible {int((E.content_class=='').sum())}")

def site_cat(r):
    if str(r.site_feature).startswith("CDS"): return "CDS"
    if r.site_gene_type == "TE_gene": return "TE gene"
    if r.site_gene_type == "pseudogene": return "pseudogene"
    if r.site_feature in ("5'UTR","3'UTR","exon(non-coding)"): return "UTR / ncRNA exon"
    if "intron" in str(r.site_feature) or r.site_feature == "splice-region": return "intron"
    if r.site_feature: return "other genic"
    return {"3_promoter":"promoter (<2 kb)","6_TE":"TE region","7_proximal_intergenic":"intergenic",
            "8_gene_desert":"gene desert"}.get(r.tier, "intergenic")
D["site_cat"] = [site_cat(r) for r in D.itertuples()]

def cards(df, extra=()):
    """One block per locus: what it IS, what it DOES, its support, and any caveats."""
    for r in df.sort_values("gea_nlp", ascending=False, na_position="last").itertuples():
        nlp = f"GEA -log10p {r.gea_nlp:.1f} ({r.gea_best_axis})" if np.isfinite(r.gea_nlp) else f"GWAS-only, {r.gwas_n_gardens:.0f} gardens"
        print(f"{r.chrom}:{r.pos:,}   {nlp}   insertion freq {r.freq_sum:.2f}   {r.n_rec:.0f} records   "
              f"{r.n_carriers:.0f} carrier genomes, called in {r.n_called:.0f}/231")
        print(f"   IS    : {r.identity}")
        print(f"   DOES  : {r.consequence}")
        if isinstance(r.annotation, str) and r.annotation and r.annotation != "no signal from any layer":
            print(f"   LAYERS: {r.annotation}")
        for e in extra:
            v = getattr(r, e)
            if v not in ("", None) and not (isinstance(v, float) and np.isnan(v)): print(f"   {e:6}: {v}")
        if r.caveats: print(f"   NOTE  : {r.caveats}")
        print()

print(f"hit insertion loci: {len(D)}  (GEA {int(D.in_gea.sum())}, GWAS-only {int((~D.in_gea).sum())}; "
      f"{int(D.gene_handle.sum())} with a gene handle at the site, {int((~D.gene_handle).sum())} without)")
print(f"records per hit locus: median {D.n_rec.median():.0f}, max {D.n_rec.max():.0f}; "
      f"content class disagrees across split records at {int((D.n_content>1).sum())} loci; "
      f"split records in > 1 SV event at {int((D.n_events>1).sum())}")
print(f"gene content called (placed in a carrier assembly): hits {int(D.gene_called.sum())}/{len(D)}")
print(f"all insertion loci: {len(BG):,}   eligible (any record MAF>=0.05): {len(E):,} "
      f"(of which {int(E.set_index(K4).index.isin(D.set_index(K4).index).sum())} are hits; "
      f"{int((~D.set_index(K4).index.isin(E.set_index(K4).index)).sum())} hits fall below the cut)")
print(f"median size  hits {D['size'].median():,.0f} bp | eligible {E['size'].median():,.0f} | all {BG['size'].median():,.0f}")
'''

md_s1 = r"""## 1. One content class per insertion, hits vs background

The class is read, not built here: `cls` of the insertion's SV event in `sv_event_gcargo.csv`
(`_sv_gcargo_classes.py`), the same class the burden check and `sv_insertion_cargo_repeatmasker.ipynb`
use. It is applied identically to the hits and to every frequency-eligible background locus; a locus
takes the majority class of its split records.

| content class | rule (event = its representative record) |
|---|---|
| `TE` | no carried gene; >= 50% of the allele masked as TE (RepBase) |
| `partial TE` | no carried gene; TE > 0 and < 50% of the allele |
| `known gene + TE` | carries a TAIR10 gene (Liftoff in a carrier assembly, >= 50% of its CDS inside the insertion; the TE's own genes never count) and some TE sequence |
| `unannotated gene + TE` | no TAIR10 gene, but a carrier-only Helixer gene whose protein's best match is a non-TE Col-0 gene; and some TE sequence |
| `known gene, no TE` | as `known gene + TE`, no TE sequence |
| `unannotated gene, no TE` | as `unannotated gene + TE`, no TE sequence |
| `simple repeat` | no gene, no TE; simple repeat / low complexity only |
| `nothing identified` | no gene, no TE, no simple repeat |

Left: hits vs eligible background. Middle: how the TE span of the allele (`cargo`) distributes over the
classes. Right: size by content class."""

code_s1 = r'''fig, ax = plt.subplots(1, 3, figsize=(16, 4.8), gridspec_kw={"width_ratios":[1.3,1,1.2]})
x = np.arange(len(CONTENT)); w = 0.38
style(ax[0], axis="y")
ax[0].bar(x-w/2, [100*(L.content_class==c).mean() for c in CONTENT], w, color=[CCOL[c] for c in CONTENT], alpha=0.95, linewidth=0, label=f"hit loci (n={len(L)})")
ax[0].bar(x+w/2, [100*(E.content_class==c).mean() for c in CONTENT], w, color=[CCOL[c] for c in CONTENT], alpha=0.35, linewidth=0, label=f"eligible loci (n={len(E):,})")
ax[0].set_xticks(x); ax[0].set_xticklabels(CONTENT, fontsize=7.5, rotation=25, ha="right")
from matplotlib.patches import Patch
ax[0].set_ylabel("% of insertion loci")
ax[0].set_ylim(0, 1.25 * max(100*max((L.content_class==c).mean(), (E.content_class==c).mean()) for c in CONTENT))
ax[0].legend(handles=[Patch(color="0.35", alpha=0.95, label=f"hit loci (n={len(L)})"),
                      Patch(color="0.35", alpha=0.35, label=f"eligible loci (n={len(E):,})")],
             frameon=False, fontsize=7.5, loc="upper center", ncol=2)
tab = np.array([[(L.content_class==c).sum() for c in CONTENT], [(E.content_class==c).sum() for c in CONTENT]])
tab = tab[:, tab.sum(0) > 0]
chi = stats.chi2_contingency(tab)
note(ax[0], f"composition, chi-square p = {pfmt(chi[1])}", loc=(0.35,0.86))

style(ax[1], axis="y")
ct = pd.crosstab(L.cargo, L.content_class).reindex(index=CARGO, columns=CONTENT).fillna(0)
sh = (ct.T / ct.sum(1).replace(0, np.nan)).T.fillna(0) * 100
bot = np.zeros(len(CARGO))
for u in CONTENT:
    ax[1].bar(np.arange(len(CARGO)), sh[u].values, bottom=bot, width=0.7, color=CCOL[u], linewidth=0)
    bot += sh[u].values
for i, n in enumerate(ct.sum(1)): ax[1].text(i, 101, f"n={int(n)}", ha="center", fontsize=7, color="0.3")
ax[1].set_xticks(np.arange(len(CARGO))); ax[1].set_xticklabels(CARGO, fontsize=7.5, rotation=20, ha="right")
ax[1].set_ylabel("% of hit loci in that TE-span bin"); ax[1].set_ylim(0, 108)
ax[1].set_xlabel("TE span of the allele, majority record (hit loci)")

style(ax[2], axis="x")
for i, u in enumerate(CONTENT):
    v = np.log10(L.loc[L.content_class==u, "size"])
    ax[2].scatter(v, np.full(len(v), i) + np.random.default_rng(i).uniform(-0.25, 0.25, len(v)),
                  s=14, color=CCOL[u], alpha=0.85, linewidth=0)
    if len(v): ax[2].plot([v.median()]*2, [i-0.35, i+0.35], color="0.2", lw=1.2)
ax[2].axvline(3, color=ZERO, lw=0.8, ls=":")
ax[2].set_yticks(range(len(CONTENT))); ax[2].set_yticklabels(CONTENT, fontsize=7.5); ax[2].invert_yaxis()
ax[2].set_xlabel("log10 insertion size (bp), hit loci")
note(ax[2], "bar = median; dotted = 1 kb", loc=(0.55,0.03))
fig.tight_layout(); plt.show()

print(f"{'':26}{'hits':>6}{'%':>7}{'eligible %':>12}{'Fisher p':>10}")
for c in CONTENT:
    a, b = int((L.content_class==c).sum()), int((E.content_class==c).sum())
    p = stats.fisher_exact([[a, len(L)-a], [b, len(E)-b]])[1]
    print(f"{c:<26}{a:>6}{100*a/len(L):>6.1f}%{100*b/len(E):>11.1f}%{pfmt(p):>10}")
print("\nTE span of the allele -> content class, hit loci (counts):"); print(ct.astype(int).to_string())
L["peri"] = L.cen_dist <= 2.5
print("\n% pericentromeric (within 2.5 Mb), hit loci:"); print((100*L.groupby("content_class").peri.mean()).reindex(CONTENT).round(0).to_string())

pd.set_option("display.width", 250)
cols = ["chrom","pos","size","tier","site_gene","content_class","copied_gene","asm_lo_genes","asm_lo_relation",
        "liftoff","span_te","gea_nlp","freq_sum"]
for u in GENE_CLASSES:
    t = L[L.content_class==u].sort_values("gea_nlp", ascending=False)
    print(f"\n{u}: {len(t)} hit loci"); print(t[cols].round(3).to_string(index=False))
'''

md_s2 = r"""## 2. The same comparison against a matched background

Hits differ from the eligible background in ways that also shift content class: they are more
frequent, more often pericentromeric (where TE insertions concentrate) and more often called in
only part of the panel. Here each hit is matched to background loci (hits removed) in the same
stratum of insertion frequency (quintile) x size (quintile) x pericentromeric (yes/no) x panel
support (called in < half of the 231 genomes, yes/no). Expected shares are the stratum-weighted
background shares; the band is the 2.5-97.5% range of 1,000 resampled matched sets. With 193 loci
over 8 classes, only shifts of several percentage points per class are detectable -- "no
difference" here means "no large difference"."""

code_s2 = r'''K4 = ["chrom","pos","ref_len","alt_len"]
Eo = E[~E.set_index(K4).index.isin(L.set_index(K4).index) & (E.content_class != "")].copy()
for df in (L, Eo):
    df["n_called"] = pd.to_numeric(df.n_called, errors="coerce")
    df["peri"] = df.cen_dist <= 2.5
    df["low_support"] = df.n_called < 231 / 2
fq = np.quantile(Eo.freq_sum.dropna(), [0.2, 0.4, 0.6, 0.8]); sq = np.quantile(Eo["size"], [0.2, 0.4, 0.6, 0.8])
for df in (L, Eo):
    df["stratum"] = (pd.Series(np.searchsorted(fq, df.freq_sum.fillna(0)), index=df.index).astype(str) + "|"
                     + pd.Series(np.searchsorted(sq, df["size"]), index=df.index).astype(str)
                     + "|" + df.peri.astype(str) + "|" + df.low_support.astype(str))
pool = {k: g.content_class.to_numpy() for k, g in Eo.groupby("stratum")}
Lm = L[L.stratum.isin(pool) & (L.content_class != "")]
print(f"hits with a non-empty background stratum: {len(Lm)}/{len(L)}")
w = Lm.stratum.value_counts()
exp = sum(w[k] * pd.Series(pool[k]).value_counts(normalize=True).reindex(CONTENT).fillna(0) for k in w.index) / w.sum()
rng = np.random.default_rng(1)
sims = np.array([pd.Series(np.concatenate([rng.choice(pool[k], n) for k, n in w.items()])).value_counts(normalize=True)
                 .reindex(CONTENT).fillna(0).to_numpy() for _ in range(1000)])
obs = Lm.content_class.value_counts(normalize=True).reindex(CONTENT).fillna(0)
M = pd.DataFrame({"hits_%": 100*obs, "matched_expected_%": 100*exp,
                  "band_lo_%": 100*np.quantile(sims, 0.025, axis=0), "band_hi_%": 100*np.quantile(sims, 0.975, axis=0)}, index=CONTENT)
M["outside_band"] = (M["hits_%"] < M["band_lo_%"]) | (M["hits_%"] > M["band_hi_%"])
cnt = Lm.content_class.value_counts().reindex(CONTENT).fillna(0).to_numpy()
e_cnt = exp.to_numpy() * len(Lm)
keep = e_cnt >= 5
chi = stats.chisquare(np.append(cnt[keep], cnt[~keep].sum()), np.append(e_cnt[keep], e_cnt[~keep].sum()))
print(M.round(1).to_string())
print(f"\nmatched goodness-of-fit chi-square p = {pfmt(chi.pvalue)} (classes with expected < 5 pooled)")
tab = np.array([[(L.content_class==c).sum() for c in CONTENT],[(E.content_class==c).sum() for c in CONTENT]])
print(f"unmatched (section 1) chi-square p = {pfmt(stats.chi2_contingency(tab[:, tab.sum(0) > 0])[1])}")
print(f"\nhit loci not placed in any carrier assembly (gene content unknown, classed by TE alone): "
      f"{int((~L.gene_called).sum())}")
'''


md_s3 = r"""## 3. The same question asked of the raw descriptions

Before the combined class: the same comparison on the raw descriptions. Left: how much of the allele
is TE (`cargo` of `graffite/sv_repeat_class_records.csv`: te_full >= 80%, te_most >= 50%,
te_partial >= 20%, te_trace > 0, non_te). Middle: the any-overlap carrier annotation flags (evidence,
not a class). Right: insertion size."""

code_s3 = r'''fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
w = 0.38; x = np.arange(len(CARGO))
style(ax[0], axis="y")
hv = [100*(L.cargo==c).mean() for c in CARGO]; ev = [100*(E.cargo==c).mean() for c in CARGO]
ax[0].bar(x-w/2, hv, w, color=[KCOL[c] for c in CARGO], alpha=0.95, label="hit loci (n=%d)"%len(L), linewidth=0)
ax[0].bar(x+w/2, ev, w, color=[KCOL[c] for c in CARGO], alpha=0.35, label="eligible loci (n=%s)"%f"{len(E):,}", linewidth=0)
ax[0].set_xticks(x); ax[0].set_xticklabels(CARGO, fontsize=7.5, rotation=20, ha="right")
ax[0].set_ylabel("% of insertion loci"); ax[0].legend(frameon=False, fontsize=7.5, loc="center")
tab = np.array([[(L.cargo==c).sum() for c in CARGO], [(E.cargo==c).sum() for c in CARGO]])
chi = stats.chi2_contingency(tab[:, tab.sum(0) > 0])
note(ax[0], f"composition, chi-square p = {pfmt(chi[1])}", loc=(0.22,0.93))

style(ax[1], axis="y")
feats = [("helixer_hit","Helixer\nde novo gene"),("liftoff_hit","Liftoff\nknown Col-0 gene"),
         ("trash_hit","TRASH\nsatellite"),("repeat_hit","repeat\ncompartment")]
xx = np.arange(len(feats))
ax[1].bar(xx-w/2, [100*L[c].mean() for c,_ in feats], w, color="#0072B2", alpha=0.95, label="hit loci", linewidth=0)
ax[1].bar(xx+w/2, [100*E[c].mean() for c,_ in feats], w, color="#0072B2", alpha=0.35, label="eligible loci", linewidth=0)
ax[1].set_xticks(xx); ax[1].set_xticklabels([l for _,l in feats], fontsize=7.5)
ax[1].set_ylabel("% of loci whose lifted sequence overlaps the track"); ax[1].legend(frameon=False, fontsize=7.5, loc="center right")
ps = []
for c,_ in feats:
    a, b = int(L[c].sum()), int(E[c].sum())
    ps.append(stats.fisher_exact([[a, len(L)-a],[b, len(E)-b]])[1])
ax[1].set_ylim(0, max(max(100*L[c].mean(), 100*E[c].mean()) for c,_ in feats) * 1.35)
note(ax[1], "Fisher p: " + ", ".join(f"{l.split(chr(10))[0]} {pfmt(p)}" for (_,l),p in zip(feats, ps)), loc=(0.03,0.95))

style(ax[2])
bins = np.linspace(1.7, 4.5, 36)
ax[2].hist(np.log10(E["size"]), bins=bins, density=True, color="0.7", alpha=0.6, label="eligible loci", linewidth=0)
ax[2].hist(np.log10(L["size"]), bins=bins, density=True, histtype="step", color="#0072B2", lw=1.8, label="hit loci")
ax[2].axvline(3, color=ZERO, lw=0.8, ls=":")
ax[2].set_xlabel("log10 insertion size (bp)"); ax[2].set_ylabel("density"); ax[2].legend(frameon=False, fontsize=7.5)
mw = stats.mannwhitneyu(L["size"], E["size"]).pvalue
note(ax[2], f"median {L['size'].median():,.0f} vs {E['size'].median():,.0f} bp; MWU p = {pfmt(mw)}\n"
            f"dotted = 1 kb; {int((L['size']>=1000).sum())} hit loci above it", loc=(0.35,0.85))
fig.tight_layout(); plt.show()

print(f"{'':18}{'hits':>8}{'eligible':>10}")
for c in CARGO: print(f"{c:<18}{100*(L.cargo==c).mean():>7.1f}%{100*(E.cargo==c).mean():>9.1f}%")
for c,l in feats: print(f"{l.replace(chr(10),' '):<18}{100*L[c].mean():>7.1f}%{100*E[c].mean():>9.1f}%")
print(f"{'gene called':<18}{100*L.gene_called.mean():>7.1f}%{100*E.gene_called.mean():>9.1f}%")
'''

md_s4 = r"""## 4. What the insertion carries, by where it landed

Each bar is one placement tier from the gene screen (`build_functional_variants.py`), ordered from
inside a gene (left) to nowhere near one (right); the dotted line separates the tiers with a gene handle
from those without. Bar colour is the content class of the inserted sequence. The no-gene-handle tiers
are the ones the gene screen could not evaluate -- this is the first look at what they contain.

Two things to keep in mind when reading the gene classes in the genic tiers: a carried TAIR10 gene can
be the very gene the insertion sits in (`asm_lo_relation` = allelic / local_dup), which says the
insertion carries a piece of its own site, not a new gene; and `nothing identified` is mostly short
sequence, where neither the RepBase masking nor a carrier gene model has much to work with."""

code_s4 = r'''TIERS = ["1_CDS","2_UTR","4_exon_noncoding","5_intron","3_promoter","6_TE","7_proximal_intergenic","8_gene_desert"]
fig, ax = plt.subplots(figsize=(9, 4.8))
style(ax, axis="y")
ct = pd.crosstab(L.tier, L.content_class).reindex(index=TIERS, columns=CONTENT).fillna(0)
n_t = ct.sum(1); sh = (ct.T / n_t.replace(0, np.nan)).T.fillna(0) * 100
bot = np.zeros(len(TIERS))
for c in CONTENT:
    ax.bar(np.arange(len(TIERS)), sh[c].values, bottom=bot, width=0.7, color=CCOL[c], alpha=0.9, label=c, linewidth=0)
    bot += sh[c].values
for i, (t, n) in enumerate(n_t.items()):
    ax.text(i, 101, f"n={int(n)}", ha="center", fontsize=7, color="0.3")
ax.axvline(4.5, color=ZERO, lw=0.8, ls=":")
ax.set_xticks(np.arange(len(TIERS))); ax.set_xticklabels(TIERS, fontsize=7.5, rotation=25, ha="right")
ax.set_ylabel("% of hit loci in that tier"); ax.set_ylim(0, 108)
ax.legend(frameon=False, fontsize=7.5, ncol=4, loc="upper center", bbox_to_anchor=(0.5,-0.22))
ax.annotate("<- gene handle at the site", xy=(4.4, 1.04), xycoords=("data", "axes fraction"), ha="right", fontsize=8, color="0.3", annotation_clip=False)
ax.annotate("no gene handle ->", xy=(4.6, 1.04), xycoords=("data", "axes fraction"), ha="left", fontsize=8, color="0.3", annotation_clip=False)
fig.tight_layout(); plt.show()

print("site tier x content class (counts):"); print(ct.astype(int).to_string())

lo = L[L.liftoff_hit].copy()
lo["lift_genes"] = lo.liftoff.str.split(",").apply(lambda v: [x.split("_")[0] for x in v])
lo["other"] = [",".join(sorted(set(g) - {s})) for s, g in zip(lo.gene.astype(str), lo.lift_genes)]
print(f"\nLiftoff gene overlaps: {len(lo)} loci; {int((lo.other=='').sum())} are only the insertion's own site gene "
      f"(site context restated, not cargo). The {int((lo.other!='').sum())} that include a different gene:")
print(lo.loc[lo.other!="", ["chrom","pos","size","content_class","top_family","gene","other","asm_lo_relation","freq_sum"]].to_string(index=False))

pd.set_option("display.width", 250)
cols = ["chrom","pos","size","n_rec","freq_sum","tier","nearest_gene","dist_to_gene","content_class",
        "top_family","top_superfamily","span_te","helixer_hit","liftoff","asm_lo_genes","gea_best_axis","gea_nlp","gwas_n_gardens"]
big = L[L["size"]>=1000].sort_values("size", ascending=False)
print(f"\nall {len(big)} hit loci >= 1 kb -- the only ones large enough to carry a gene-sized element "
      f"({int((big.content_class=='TE').sum())} TE, {int(big.has_te.sum())} with any TE sequence):")
print(big[cols].round(3).to_string(index=False))
'''

md_s5 = r"""## 5. Where the hit insertions sit in the genome, and the loci whose records disagree

One row per chromosome; every point is a hit insertion locus, coloured by content class. The grey band is
+/- 2.5 Mb around the approximate TAIR10 centromere midpoint. Points above the chromosome line have a
gene handle at the site; points below do not."""

code_s5 = r'''fig, ax = plt.subplots(figsize=(14, 5.2))
style(ax, axis="x")
chroms = list(CEN)
for i, ch in enumerate(chroms):
    y = len(chroms) - 1 - i
    ax.add_patch(plt.Rectangle((CEN[ch]-2.5, y-0.4), 5, 0.8, color="0.93", zorder=0, linewidth=0))
    ax.plot([0, CHRLEN[ch]], [y, y], color="0.82", lw=5, solid_capstyle="round", zorder=1)
    ax.plot([CEN[ch]], [y], marker="|", color="0.4", ms=16, mew=1.5, zorder=2)
    s = L[L.chrom==ch]
    for h, dy in ((True, 0.17), (False, -0.17)):
        t = s[s.gene_handle==h]
        ax.scatter(t.pos/1e6, np.full(len(t), y+dy), s=26, color=[CCOL.get(c, "white") for c in t.content_class],
                   alpha=0.9, linewidth=0, zorder=3)
ax.set_yticks(range(len(chroms))); ax.set_yticklabels(chroms[::-1])
ax.set_xlabel("position (Mb)"); ax.set_xlim(-0.5, 31); ax.set_ylim(-0.7, len(chroms)-0.3)
for c in CONTENT: ax.scatter([], [], color=CCOL[c], s=26, label=c)
ax.legend(frameon=False, fontsize=7.5, loc="lower center", bbox_to_anchor=(0.5, -0.26), ncol=4)
note(ax, "above the line = gene handle at the site, below = none;  grey band = +/-2.5 Mb around the approximate centromere", loc=(0.30,0.96))
fig.tight_layout(); plt.show()

L["peri"] = L.cen_dist <= 2.5
print("hit loci within 2.5 Mb of a centromere, by content class:")
t = pd.crosstab(L.content_class, L.peri).reindex(index=CONTENT, columns=[False, True]).fillna(0).astype(int)
t.columns = ["arm", "pericentromeric"]; t["% pericentromeric"] = (100*t.pericentromeric/(t.sum(1).replace(0, np.nan))).round(0)
print(t.to_string())
print(f"\noverall: hits with gene handle {100*L.loc[L.gene_handle,'peri'].mean():.0f}% pericentromeric, "
      f"without {100*L.loc[~L.gene_handle,'peri'].mean():.0f}%, eligible background {100*(E.cen_dist<=2.5).mean():.0f}%")
print("\nTE families (RepBase) among pericentromeric TE hits:")
print(L.loc[L.peri & (L.content_class=="TE"), "top_family"].replace("","?").value_counts().head(10).to_string())

mixed = L[(L.n_content > 1) | (L.n_events > 1)]
print(f"\n{len(mixed)} hit loci whose split records disagree on the content class or fall in more than one SV "
      f"event (one row per locus is used everywhere above; the per-record table is results/sv_hit_cargo_records.csv):")
print(mixed[["chrom","pos","size","n_rec","n_events","content_all","top_family_all","content_class","tier","gea_nlp"]].round(2).to_string(index=False))
print(f"\nloci with no trusted lift-back in any record (carrier CDS / TRASH / organellar evidence unmeasured): "
      f"{int((~L.carrier_evidence).sum())}")
'''


md_s6 = r"""## 6. What each hit is, and where it landed

Content class (what the inserted sequence is), split by where it landed. The landing site is the
most severe effect over **all transcripts** of the gene(s) at the site.

### What the annotation layers deliver, and what they do not

The TE columns are the production classification itself (section 1 sources); the other layers are run
on the hits only. Counts per class are printed below the figure.

| layer | delivers |
|---|---|
| **TE classification** (`span_te`, `top_family`, `top_superfamily`, `top_div`, `n_te_families`; RepBase masking of the whole allele) | how much of the allele is TE, which family dominates it, and its divergence from the RepBase **consensus** (a proxy for age; lower = younger). It does not say how much of the element is present: `span_te` is a fraction of the allele, not of the element. |
| **GraffiTE TSD** (`tsd_status`, `tsd_len`) | a target-site duplication found by GraffiTE's own search -- which only tests indel-typed, single-copy, near-full-length candidates, so `not_tested` is not evidence of absence. |
| **mmseqs recurrence** (`rec_*`) | sequence that recurs at another panel insertion locus -- the only handle that works on sequence no library names. |
| **TRF** (`trf_*`) | a tandem array in the inserted sequence. |
| **blastx** (`prot_*`) | a protein hit, including TE-encoded proteins (gag/pol/transposase) -- protein evidence, not a class. |
| **carrier landing site** (`car_*`) | the carrier's own gene models at the site for the lifted records; see the caveat in section 14 -- coverage is still measured over the whole lifted allele. |
| **structural signatures** (`str_*`) | **almost nothing, and that is the finding.** Not one of the 1,008 records carries a terminal direct repeat (LTR pair) or a terminal inverted repeat of any length. |

**Target-site duplications from our own flank search are at chance below 4 bp.** The raw search reports
a flanking direct repeat at 103/951 records (10.8%), but permuting the flanks *between* records
reproduces that rate exactly (null 10.3%, 95% range 8.3-11.8%, p = 0.32) -- most calls are 2 bp, which
a random pair of flanks matches about one time in sixteen. Only **TSD >= 4 bp** sits above the null
(2.4% observed vs 1.1%, p = 0.005), so that is the threshold used everywhere below. It leaves **4 loci**,
not 22. GraffiTE's TSD call is reported next to it as an independent check.

Layer output is attached as annotation: the `LAYERS:` summary on each card. **No locus changes content
class because of it.**"""

code_s6 = r'''fig, ax = plt.subplots(figsize=(11, 4.6))
style(ax, axis="x")
ct = pd.crosstab(D.content_class, D.site_cat).reindex(index=CONTENT[::-1], columns=SITES).fillna(0)
left = np.zeros(len(ct))
for s in SITES:
    ax.barh(np.arange(len(ct)), ct[s], left=left, color=SCOL[s], height=0.7, linewidth=0, label=s)
    left += ct[s].values
for i, n in enumerate(left): ax.text(n + 0.8, i, f"{int(n)}", va="center", fontsize=7.5, color="0.3")
ax.set_xlim(0, max(left.max(), 1) * 1.1)
ax.set_yticks(np.arange(len(ct))); ax.set_yticklabels(ct.index)
ax.set_xlabel("hit insertion loci")
ax.legend(frameon=False, fontsize=7, loc="upper left", bbox_to_anchor=(1.0, 1.0), title="landing site", title_fontsize=7.5)
fig.tight_layout(); plt.show()
print(ct.astype(int).to_string())

print("\n--- annotation layers, by content class (annotation only: class is unchanged) ---")
lay = D.groupby("content_class").agg(
    n=("chrom","size"), te_seq=("has_te","sum"), simple_only=("simple_only","sum"),
    recurs=("recurs","sum"), tandem_TRF=("trf_period", lambda s: int((s>0).sum())),
    prot_TE=("prot_is_te","sum"), tsd4=("real_tsd","sum"), graffite_tsd=("graffite_tsd","sum"),
    med_span_te=("span_te","median"), med_div=("top_div","median")).reindex(CONTENT).dropna(how="all")
icol = [c for c in lay.columns if not c.startswith("med_")]       # medians stay NaN where there is no TE call
lay[icol] = lay[icol].fillna(0).astype(int)
print(lay.round(2).to_string(na_rep="-"))
print(f"\nterminal direct repeats: {int((D.str_ltr_len>0).sum())}/{len(D)}    terminal inverted repeats: "
      f"{int((D.str_tir_len>=10).sum())}/{len(D)}    TSD >= {MIN_REAL_TSD} bp: {int(D.real_tsd.sum())}/{len(D)} "
      f"(any length, incl. chance: {int((D.str_tsd_len>0).sum())});  GraffiTE TSD PASS: {int(D.graffite_tsd.sum())} "
      f"(tested {int(D.tsd_status.isin(['PASS','FAIL']).sum())})")
print(f"no signal from any layer: {int((D.annotation=='no signal from any layer').sum())}/{len(D)}")
'''

md_s7 = r"""## 7. The insertions that change a coding sequence

For every transcript of every gene the changed REF span touches, the whole mutant CDS is translated
and compared with the reference protein (changes wholly inside one CDS exon), or the coding bases
removed are counted (changes that cross an exon boundary or delete a whole CDS). The locus shows its
most severe transcript; `isoform_effects` lists all. Labels: `truncating` = the protein ends earlier
than the reference; `frameshift` = frame changes but the protein is not shorter; `in-frame` = residues
added/removed, no new stop; `altered` = a new stop inside the inserted bases leaves the protein the
reference length. **Read each card with its support line**: several of these rest on a panel call
made in only a third of the genomes, or on a rare GWAS-only allele. The translation was checked on the UBQ3 insertion, which comes out as
exactly one ubiquitin monomer (MQIFVKTLTGK...LRLRGG). `stop_records` = records of the locus whose
own ALT gives a premature stop."""

code_s7 = r'''c = D[D.site_feature.astype(str).str.startswith("CDS")]
print(c.site_feature.value_counts().to_string()); print()
cards(c, extra=("truncating_records","wt_context","mut_context","ins_peptide","isoform_effects"))
'''


md_s8 = r"""## 8. Tandem expansions -- an extra copy of the sequence right beside it

Not a class: evidence that holds whatever the class. The insertion is >= 50% covered by TAIR10
sequence within 50 bp of the site (blastn against +/-5 kb) -- one more unit of whatever is already
there. Each card carries its content class; when the unit is inside a gene, the consequence line says
what that does."""

code_s8 = r'''t = D[D.max_flank_adj>=0.5]
print(f"{len(t)} hit loci that are an extra copy of the adjacent sequence; by content class:")
print(t.content_class.value_counts().reindex(CONTENT).dropna().astype(int).to_string()); print()
cards(t, extra=("content_class","ins_seq"))
'''

md_s9 = r"""## 9. Insertions that carry a gene

The four gene classes. `known gene`: a TAIR10 gene, projected by Liftoff into a carrier assembly, has
>= 50% of its CDS inside the placed insertion (`asm_lo_genes`), with its relation to the insertion's
own site (`asm_lo_relation`: `allelic` / `local_dup` = the insertion carries (part of) its own site
gene or a neighbour; `dispersed_dup` / `relocated` = a gene from elsewhere in the genome; `organellar`).
`unannotated gene`: no TAIR10 gene, but a carrier-only Helixer model whose protein's best match is a
non-TE Col-0 gene (`helixer_only_proteins.csv`). An **orphan** Helixer model has no Liftoff (Col-0) gene
overlapping it. `+ TE` = the allele also carries TE sequence."""

code_s9 = r'''for u in GENE_CLASSES:
    print(f"=== {u} ===\n")
    cards(D[D.content_class==u], extra=("asm_lo_genes","asm_lo_relation","copied_gene_fn","c_helixer_orphan","c_liftoff_genes"))
'''

md_s10 = r"""## 10. Transposable elements

The `TE` class: no carried gene and >= 50% of the allele masked as TE by the RepBase library. Family
and superfamily are the production call (`top_family`, `top_superfamily`: the family covering most of
the allele, and its RepeatMasker class). Left: superfamily by landing site. Right: size by superfamily.

### How old, and how complete?

A recent transposition leaves a near-identical copy of the element with a target-site duplication;
an old insertion of TE-derived sequence leaves a diverged one, usually without. Two measures speak to
it here, both from the production masking:

- **`top_div`**, the divergence of the dominant family's hits from the RepBase **consensus** -- a true
  consensus, so it is a proxy for age (still noisiest for short fragments, where the aligner has little
  to work with).
- **`span_te`**, how much of the allele is TE. This is *not* how much of the element is present: a
  fully TE allele can still be a small piece of a large element.

Their distributions, the GraffiTE TSD calls, terminal repeats, TE-encoded proteins and panel
recurrence are printed below the figures. Recurrence across independent insertion sites is what
mobile sequence looks like even when each copy is a degraded fragment."""

code_s10 = r'''T = D[D.content_class=="TE"].copy()
T["top_superfamily"] = T.top_superfamily.replace({"": "?"})
SF = T.top_superfamily.value_counts().index.tolist()
fig, ax = plt.subplots(1, 2, figsize=(14, 4.2))
style(ax[0], axis="x")
ct = pd.crosstab(T.top_superfamily, T.site_cat).reindex(index=SF[::-1], columns=[s for s in SITES if s in set(T.site_cat)]).fillna(0)
left = np.zeros(len(ct))
for s in ct.columns:
    ax[0].barh(np.arange(len(ct)), ct[s], left=left, color=SCOL[s], height=0.7, linewidth=0, label=s); left += ct[s].values
ax[0].set_yticks(np.arange(len(ct))); ax[0].set_yticklabels(ct.index); ax[0].set_xlabel("TE hit loci")
ax[0].legend(frameon=False, fontsize=7, loc="lower right", title="landing site", title_fontsize=7.5)
style(ax[1], axis="x")
for i, sf in enumerate(SF[::-1]):
    v = np.log10(T.loc[T.top_superfamily==sf, "size"])
    ax[1].scatter(v, np.full(len(v), i) + np.random.default_rng(i).uniform(-0.2,0.2,len(v)), s=16, color=CCOL["TE"], alpha=0.8, linewidth=0)
ax[1].set_yticks(range(len(SF))); ax[1].set_yticklabels(SF[::-1]); ax[1].set_xlabel("log10 insertion size (bp)")
ax[1].axvline(3, color="0.6", lw=0.8, ls=":")
note(ax[1], "dotted = 1 kb", loc=(0.80,0.08))
fig.tight_layout(); plt.show()

# age and TE span of the TE calls (production masking)
t = T[T.top_div.notna()]
fig, ax = plt.subplots(1, 2, figsize=(11, 3.4))
for a in ax: style(a)
ax[0].hist(t.top_div, bins=np.arange(0, 36, 2.5), color=CCOL["TE"], linewidth=0)
if len(t): ax[0].axvline(t.top_div.median(), color="0.25", lw=1, ls="--")
ax[0].set_xlabel("% divergence of the dominant family from its RepBase consensus"); ax[0].set_ylabel("TE hit loci")
note(ax[0], f"median {t.top_div.median():.1f}%\n{int((t.top_div<2).sum())} loci < 2%", loc=(0.55, 0.72))
ax[1].hist(T.span_te, bins=np.arange(0.5, 1.025, 0.025), color=CCOL["TE"], linewidth=0)
ax[1].set_xlabel("fraction of the allele masked as TE"); ax[1].set_ylabel("TE hit loci")
note(ax[1], f"median {T.span_te.median():.2f}\n{int((T.cargo=='te_full').sum())} te_full (>= 0.8)", loc=(0.05, 0.72))
fig.tight_layout(); plt.show()
print(f"TE loci: {len(T)};  with a divergence: {len(t)};  recur at another panel locus: {int(T.recurs.sum())};  "
      f"tandem array: {int((T.trf_period>0).sum())};  TE protein: {int(T.prot_is_te.sum())};  "
      f"terminal repeats: {int((T.str_ltr_len>0).sum())};  TSD >= {MIN_REAL_TSD} bp: {int(T.real_tsd.sum())};  "
      f"GraffiTE TSD PASS: {int(T.graffite_tsd.sum())} of {int(T.tsd_status.isin(['PASS','FAIL']).sum())} tested")
print(f"pericentromeric (<= 2.5 Mb): {int((T.cen_dist<=2.5).sum())}/{len(T)};  >= 1 kb: {int((T['size']>=1000).sum())};  "
      f"inside a TAIR10 TE gene: {int((T.site_cat=='TE gene').sum())};  within 2 kb upstream of a gene: {int((T.site_cat=='promoter (<2 kb)').sum())}")
print("\nTE loci in or next to protein-coding genes (CDS / intron / UTR / promoter):\n")
cards(T[T.site_cat.isin(["CDS","intron","UTR / ncRNA exon","promoter (<2 kb)"])])
print("\nall other TE loci (TE regions, TE genes, intergenic, pericentromere):\n")
rest = T[~T.site_cat.isin(["CDS","intron","UTR / ncRNA exon","promoter (<2 kb)"])]
print(rest.sort_values("gea_nlp", ascending=False)[["chrom","pos","size","top_family","top_superfamily","span_te","top_div","n_te_families","tsd_status","rec_n_loci","site_cat","nearest_gene","dist_to_gene","gea_nlp","freq_sum","caveats"]].round(2).to_string(index=False))
'''

md_s11 = r"""## 11. Partial TE and simple repeats

`partial TE`: no carried gene, and TE sequence covering less than half of the allele -- TE-derived
sequence inside something else, which says the inserted sequence contains a repeat, not that the
insertion is a transposition. `simple repeat`: no gene and no TE, but simple repeat / low-complexity
sequence (`(ATTTAA)n`, `A-rich` and the like), which says what the sequence is made of, not where it
came from. Satellite arrays (TRASH) and organellar / rDNA compartments in the carrier, where present,
are on each card as evidence."""

code_s11 = r'''for u in ["partial TE","simple repeat"]:
    print(f"=== {u} ===\n"); cards(D[D.content_class==u], extra=("top_family_all",))
rf = D[D.content_class.isin(["partial TE","simple repeat"])]
print("--- this group, by TE span (annotation only; class unchanged) ---")
print(rf.sort_values("span_te", ascending=False)[
    ["chrom","pos","size","content_class","top_family","top_superfamily","span_te","top_div","span_simple",
     "max_trash","max_organellar","rec_n_loci","nearest_gene"]
].round(2).to_string(index=False))
'''

md_s12 = r"""## 12. Nothing identified -- no TE, no simple repeat, no carried gene

Sequence present in the carriers and absent from Col-0 that neither the RepBase masking nor a carrier
gene model can name. At short lengths "nothing identified" is low power, not new sequence. An insertion
that was not placed in any carrier assembly has no gene call at all, so for those "no gene" means
"gene content unknown" (counted below). Listed by where they landed, because for these the landing site
is the only handle.

The layers that can still say something are recurrence (sequence that turns up at several independent
insertion sites across the panel is mobile whatever it is), TRF and blastx; the loci any of them speaks
to are listed last."""

code_s12 = r'''U = D[D.content_class=="nothing identified"]
print(f"{len(U)} loci; size median {U['size'].median():.0f} bp (IQR {U['size'].quantile(.25):.0f}-{U['size'].quantile(.75):.0f}); "
      f"GC median {100*U.gc.median():.0f}%; dust >= 50%: {int((U.dust_frac>=0.5).sum())}; >= 500 bp: {int((U['size']>=500).sum())}; "
      f"not placed in a carrier (gene content unknown): {int((~U.gene_called).sum())}")
print(U.site_cat.value_counts().to_string())
print()
print(f"recurs at another panel locus: {int(U.recurs.sum())};  tandem array: {int((U.trf_period>0).sum())};  "
      f"protein hit: {int((U.prot_aa>0).sum())}")
print()
print(U.sort_values(["site_cat","gea_nlp"], ascending=[True, False])[["chrom","pos","size","gc","dust_frac","gene_called","rec_n_loci","trf_period","site_cat","consequence","gea_nlp","freq_sum","caveats"]].round(2).to_string(index=False))
print("\n--- the loci any layer speaks to ---")
print(U[U.recurs | (U.trf_period>0) | (U.prot_aa>0)].sort_values("rec_n_loci", ascending=False)[
    ["chrom","pos","size","rec_n_loci","rec_n_chrom","trf_period","trf_copies","prot_best","site_cat","nearest_gene"]
].round(2).to_string(index=False))
'''

md_s13 = r"""## 13. The full table

Every locus, strongest GEA first; GWAS-only loci at the end. Columns: content class, identity, and
consequence as above; `n_rec` = arch3 records (haplotypes) at the locus; `top_family` / `span_te` /
`top_div` are the production TE classification, `rec_n_loci` the recurrence layer."""

code_s13 = r'''full = D.sort_values(["test","gea_nlp"], ascending=[True, False])[
    ["chrom","pos","size","n_rec","freq_sum","test","gea_nlp","gea_best_axis","content_class",
     "top_family","span_te","top_div","rec_n_loci","identity","consequence","caveats"]]
print(full.round(2).to_string(index=False))
'''

md_close = r"""## 14. Bottom line

**To be rewritten from the regenerated outputs.** The content class here is now the project's single
source (`sv_event_gcargo.csv` `cls`, with the RepBase TE classification of
`graffite/sv_repeat_class_records.csv`); the earlier version of this section summarised a different
classification (a BLAST-vs-TAIR10 class and a TAIR10-family RepeatMasker run), and its class shares,
family counts and age figures no longer apply. The class-level answers -- whether the hits' content
differs from the eligible and matched background (sections 1-3), what the 193 are (sections 6, 8-12) --
are in the printed output above.

### What they do (independent of the content class)

The landing-site consequences (section 7) come from the TAIR10 transcript models and do not depend on
the classification:

- **Most hits change no transcribed base of any gene** (count in section 6).
- **About a dozen change a coding sequence**, plus one replacement allele that deletes whole genes
  (Chr2:5,681,837, a 4.4 kb ALT in place of 4.1 kb of Col-0 containing all of AT2G13623 and AT2G13630):
  - *truncating*: AT1G23250 (peroxygenase-like), GBSS1 (frameshift), AT2G03010 (DUF577, frameshift),
    AT3G24610 (F-box/kelch), AT4G12330 (flavonoid-hydroxylase-like, a 4.6 kb insertion);
  - *in-frame*: one extra ubiquitin unit in UBQ3, two extra 10-aa motifs in PHOX3, WRKY4-like sequence
    in WRKY19 (all three transcripts), F-box sequence in AT5G44220;
  - *frameshift, C-terminus replaced*: AT5G40855, and AT5G23840 (coding only in transcript `.2`);
  - *altered*: AT1G27160, last residue changed then a new stop.
  Section 7 prints the current list; check it against this one after regeneration.
- **How much to trust each coding call varies.** WRKY19, AT5G44220, AT5G40855 and AT5G23840 were
  genotyped in only ~78 of the 231 panel genomes; PHOX3 is a GWAS-only, low-MAC call; several
  truncations rest on 11-25 carrier genomes at ~6-11% frequency. Best supported: UBQ3 (115 carriers,
  frequency 0.60), AT2G03010 (75 carriers, all 7 records truncating), AT1G23250 (called in 226
  genomes). WRKY19 sits in a paralog-rich family, where panel calls are harder.
- **The strongest signal is ambiguous.** Chr4:6,982,683 (a 1.1 kb insertion landing inside the Col-0
  pseudogene AT4G11500, with an orphan Helixer gene model in the carrier) ties at -log10 p 10.9 with
  Chr4:6,978,538 in the same block.

### Caveats

A significant insertion is significant through the founder haplotypes that carry it, so none of these
protein changes is shown to be the causal variant in its block. The content class is an EVENT property
(the Truvari event's representative record); split records of one locus can fall in different events,
and the locus takes the majority (section 5). Insertions not placed in a carrier assembly have no gene
call, so their "no gene" classes mean "gene content unknown". `top_div` is divergence from the RepBase
consensus and is noisiest for short fragments; `span_te` is a fraction of the allele, not of the element.
Carrier coverage fractions are measured over the whole lifted ALT allele, which for replacement records
includes sequence shared with REF. Flanking direct repeats below 4 bp are chance and are not reported
as TSDs. Centromere coordinates are approximate midpoints. 11 of the 12 GWAS-only insertions have
MAC <= 12 (the worst-calibrated stratum); one has MAC 88.

### Not here

The 174 SV *deletions* in the pool remove TAIR10 sequence whose content is fully annotatable
(`deletion_context.csv`) -- the mirror question. Repeat-copy-number variation across all significant
non-SNP hits, and the LEA/ELIP families, are in `repeat_variants.ipynb`."""

nb = new_notebook(cells=[
    new_markdown_cell(md_title),
    new_code_cell(code_setup),
    new_markdown_cell(md_s1),
    new_code_cell(code_s1),
    new_markdown_cell(md_s2),
    new_code_cell(code_s2),
    new_markdown_cell(md_s3),
    new_code_cell(code_s3),
    new_markdown_cell(md_s4),
    new_code_cell(code_s4),
    new_markdown_cell(md_s5),
    new_code_cell(code_s5),
    new_markdown_cell(md_s6),
    new_code_cell(code_s6),
    new_markdown_cell(md_s7),
    new_code_cell(code_s7),
    new_markdown_cell(md_s8),
    new_code_cell(code_s8),
    new_markdown_cell(md_s9),
    new_code_cell(code_s9),
    new_markdown_cell(md_s10),
    new_code_cell(code_s10),
    new_markdown_cell(md_s11),
    new_code_cell(code_s11),
    new_markdown_cell(md_s12),
    new_code_cell(code_s12),
    new_markdown_cell(md_s13),
    new_code_cell(code_s13),
    new_markdown_cell(md_close),
])
ep = ExecutePreprocessor(timeout=3600, kernel_name="basic", startup_timeout=180)
ep.preprocess(nb, {"metadata": {"path": os.path.dirname(OUT)}})
with open(OUT, "w") as f:
    nbf.write(nb, f)
print(f"[built+executed] {OUT}")
