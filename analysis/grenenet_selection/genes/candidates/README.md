# Candidate figures, NEW list (v2), panel arch3v2 -- one folder per gene

The new candidate gene list (`convergence/results_arch3v2/candidate_list_v2_events_cr50/`, panel arch3v2; 30 gardens, site 33 excluded): GEA only (no GWAS), LFMM K=16 gen 9,
**raw p**; SVs as Truvari events; MAF >= 0.05; founder call rate >= 50%. A gene is on the list if at least one significant
unit (Bonferroni per class x axis) sits inside it, in its promoter (<= 1 kb), just past its 3' end (<= 1 kb) or within 5 kb.
Being a GEA hit is enough: other evidence is shown, never used to drop a gene. The OLD (pre-floor) figures are in `../archive/figures_pre_cr50_2026-10-11/`.

Built by `convergence/v2/build_catalog.py` (plotting code `convergence/v2/locus_plots.py`); re-run it after the list changes.

## Order (decided 2026-10-04) -- the folder prefix is the rank
1. SV section (genes with an SV hit, > 50 bp) before the small-indel section
2. theme: temperature (thermal stress) / circadian / flowering > oxidative stress > water / light > none
3. functional handle: F1 CDS-disruptive, F2 CDS in-frame, F3 UTR, F4 promoter, F5 downstream, F6 intron, F7 within 5 kb
4. protein grade, 5. extra lines of evidence, 6. gated GEA line, 7. climate clusters, 8. GEA p

## Figures in each folder
- `locus_<axis>.png` -- -log10 p around the gene on that climate axis: non-SNP units green, SNPs grey, dashed lines =
  per-class Bonferroni, the gene's significant unit(s) in red; gene models (target gene red), ATAC peaks, reference TEs.
- `freq_climate.png` -- per-pool allele-frequency change (gen 9 - founders) of each unit against the garden's climate
  (grey = pools, green = site means, red = least-squares line), one panel per unit x significant axis.
- `expression.png` -- the gene's expression in carriers vs non-carriers of each unit (1001 Transcriptomes), with the two
  medians, Mann-Whitney p and the lineage-controlled empirical p.

## Dossier genes -> their dossier folder
Genes with a full dossier keep their own folder wherever it is (`genes/top_candidates_arch3v2/...`, `genes/ranked_arch3v2/...`, any depth;
`../convergence/dossier_paths.py`), and the catalog figures are drawn there (INDEX `path` = the gene's folder, `location`
= the directory holding it); there a folder also holds the 8 dossier figures (locus, locus_zoom, locus_nocall, grid, ribbon, expr, atac, atac_slide; .png+.pdf),
audit.txt / rivals.csv / neighbours.csv and candidate.json when `candidate_dossier.py` has been run for it (INDEX has_dossier / has_audit).
Backups of replaced files: `_old/`.

## INDEX.csv
rank, section, theme, themes, symbol, gene, folder, handle (best unit's tier), class, size, extra_lines (of 4: gated GEA
recurrence, expression, regulatory = ATAC or clean TF-motif change, SNP-blind), gated, clusters, nlp, protein, n_figures, error.

Caveats on every gene: raw uncalibrated p (a candidate net), hits are climate-structured, the 50% call-rate floor removes
loci genotyped only in the 78 assembly founders (FLC is one), themes come from text matching on partial annotation.
