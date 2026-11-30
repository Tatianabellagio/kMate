# cargo — what the significant SV *insertions* carry

The insertion-sequence line of work, kept separate from `genes/` so two agents are not
editing one tree. Scope: the **193 SV insertions** among the pooled GEA+GWAS non-SNP hits.

## Why this is its own thing

`genes/` asks, of every hit, *what does it do to the gene at its site?* For a deletion that
is the whole question — its content is TAIR10 sequence, and the ATAC, eQTL and gene tracks
already describe it. For an insertion it is half the question, and the half that is missing
is the interesting one: **the inserted sequence is absent from TAIR10**, so no ATAC peak, no
1001T eQTL and no gene model covers it. Nothing reference-based can see it. It has to be
described from the sequence itself.

That is also the answer to "can we cross this with ATAC / expression?" — not directly, not
for the inserted sequence. What `plot_insertion_dossier.py` does instead is put the
reference-based tracks (which describe the *landing site*) and the sequence-based tracks
(which describe the *cargo*) in one figure, on two clearly separated coordinate systems.

## Scripts

| script | what it does | writes |
|---|---|---|
| `tfbs_insertion_payload.py` | TF-binding sites FIMO finds in each inserted sequence, each locus against its own dinucleotide-shuffled null; joined to landing context and ATAC | `results/tfbs_payload/payload_{loci,sites,families}.csv` |
| `plot_insertion_dossier.py` | one figure per locus: A–D on the genomic axis, E–F on the inserted sequence's own axis | `results/figures/<locus>__<gene>.{png,pdf}` |
| `run_tfbs_payload.sbatch` | the payload run as a batch job (a detached run does not survive a container restart) | `results/_tfbs_payload_<jobid>.out` |

```
python tfbs_insertion_payload.py --shuffles 100 --procs 16     # or sbatch the wrapper
python plot_insertion_dossier.py --promoters                   # enriched + landed where it counts
python plot_insertion_dossier.py --top 24                      # best empirical p first
python plot_insertion_dossier.py --loci Chr2_18114766,Chr3_10204785
```

## Boundary with `genes/convergence`

That tree belongs to the other line of work. Everything here **reads** from it and writes
nothing into it:

- imported: `sv_content.py`, `tfbs_turnover.py` (FIMO settings and the complexity filters),
  `plot_atac.py` (colours, Bonferroni lines, `load_gea`, `load_eqtl`), `atac_overlap.py`
- read: `results/sv_hit_dossier.csv`, `results/sv_hit_annotation_loci.csv`, `results/gea_pool.csv`,
  `results/functional_variants.csv`, `results/eqtl/cis_eqtl_all.csv`

Outputs stay under `cargo/results/`.

## Reading the figures

Panels A–D are the genomic window (insertion point ± 8 kb) and describe **where it landed**.
Panels E–F are the inserted sequence on its own 0..N axis and describe **what arrived**. The
two axes are not comparable and are deliberately not shared.

- **E** — RepeatMasker fragments with family and divergence, TRF tandem arrays, GC profile.
- **F** — the distinct TF binding **sites** in the inserted sequence, by family. One bar is
  one site; `(n)` after the family name is how many sites it has; the number above a bar is
  how many redundant motifs of that family match that one site. Two things to keep straight:
  - **A FIMO hit count is not a site count.** Every TF in a family binds variants of one
    element, at several offsets, so one stretch of sequence collects dozens of overlapping
    hits. At Chr5:19,636,028 a single 44 bp ABRE draws **59 bZIP hits from 23 motifs**, and
    the locus' 106 hits sit at **6 distinct locations**. Bars are merged for this reason.
  - **Read the caption, not the bars.** Every motif in an inserted sequence is a "gain" by
    construction, and 619 motifs over a few hundred bp return tens of hits by chance, so the
    caption carries the locus' own shuffled expectation and the empirical p. Enrichment ≈ 1
    means the sequence carries exactly what its base composition predicts.

## Traps

- **`b.div` is `Series.div`.** Selecting a row with `.iloc[0]` and reading `.div` returns the
  bound division method, not the divergence. It survives `to_csv` as a repr and
  `to_numeric(errors="coerce").fillna(0)` turns it into a plausible-looking `0.0`. Bitten
  twice: in `build_sv_hit_annotation.py` (its RepeatMasker layer, removed 2026-10-07 in favour of the project's one
  TE classification) and again here. Use `b["div"]`.
- **Tandem repeats with a period > 3 defeat the standard motif filters.** The plant telomere
  unit is the 7-mer `TTTAGGG`/`AAACCCT`, so `tfbs_turnover.repeat_tract` (periods 2–3) lets
  it through and FIMO reports the array as a dense cluster of binding sites. Before
  `long_repeat_tract` was added it was the single largest result in the analysis — SRS at
  22× on one motif, 62% of whose matches are telomeric, plus 38% of MYB_related and 49% of
  Trihelix, all at five pericentromeric Chr1 loci. Same family of error as the CAM5 and
  AT4G13200 lessons, one period longer.
- **The enrichment statistic counts motif hits, not merged sites**, on the observed and the
  shuffled side alike, so the ratio is a fair comparison but the numerator is inflated by
  motif redundancy. Recomputing it on merged sites is the obvious next refinement.
- **`BBR-BPC` enrichment is the GA-repeat artefact**, already documented in
  `genes/convergence/METHODS_FUNCTIONAL_TRACKS.md`. Three motifs, GA-rich matches.
- **FIMO's `motif_id` is the TF's AGI**, not the `Matrix_id`; the `MP00xxx` id arrives as
  `motif_alt_id`. Joining the family table on `Matrix_id` silently gives every hit no family.
- **`fasta-shuffle-letters` names replicates `<id>_shuf_<i>`**, and our locus ids contain
  `_`, so split on `_shuf_`, not on the last underscore.
- **A detached run does not survive a container restart** — it also lands on a new node with
  a fresh allocation. Long jobs go through `sbatch`.

## State

The payload result is a **group-level excess with no locus surviving multiple testing**: 24
of 193 loci at empirical p ≤ 0.05 against 9.7 expected, and BH q ≤ 0.20 retains none. The
median enrichment over all 193 is 0.97, so the null is calibrated. ERF is the one TF family
whose signal is not obviously an artefact (7.8× over 18 loci, 80 distinct motifs, 0%
telomeric) — untested caveat: GCC-box motifs are GC-rich in an AT-rich genome, and the
dinucleotide shuffle controls composition but not clustered GC. Insertion points are in an
ATAC peak at 39/193 loci, and the enriched ones are no more likely to be (5/24).
