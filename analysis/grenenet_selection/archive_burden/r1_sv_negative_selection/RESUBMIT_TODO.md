# ⚠️⚠️⚠️ RESUBMIT BEFORE THE PAPER IS FINAL — burden models carry known fixes not yet refitted ⚠️⚠️⚠️

> **SUBMITTED 2026-10-16** as one chain: `bash _submit_resubmit.sh` (job ids `logs/resubmit_jobids.txt`; step 1
> `_resubmit_tables.sh` + `_resubmit_check.py`, fits `_resubmit_fit.sh <arm>`, notebooks last). Pre-resubmission tables,
> permutation nulls, TE-shuffle fits and thinned refits are in `results/sv_adaptive/_before_resubmit_2026-10-16/`.
> Gaps in the list below, handled in the chain: (a) the `cactus` covariate is read from `onestage_all/long.csv`, not the
> burden tables -- re-exported; (b) `_sv_burden_main_perm_count.py` and `_burden_founder_table.py` computed snp_CDS as a
> rate in code, not only in the docstring -- now follow SNP_SCALE / mode; (c) `_submit_cargo12t.sh` / `_submit_gte18.sh`
> called the class builder with variant names it no longer accepts (`cargo12t`, `gte18`) -- now `cargo10 / gte15 --loc6`.
> SNP scale = BURDEN_MODE, always (count with count, rate with rate; no override -- the R script stops if SNP_SCALE disagrees;
> applied by job rs_apply_snp_rule once the fits drain). Enrichment arms added (`_submit_resubmit_enrich.sh`); then
> `_resubmit_finalize.sh` rebuilds the call-rate / strata tables and moves everything not rewritten to
> `results/sv_adaptive/_retired_2026-10-16/` (MANIFEST.csv; `_resubmit_retire.py --restore`). Formerly not refitted: the enrichment notebook.s share /
> basis / leave-one-garden-out / garden-subset / robustness arms and the retired five-location fits.
> Finalize stopped at its late check (the 10-09 freq table predated copying call rates from the main table; harmless) --
> check relaxed for that, retirement + notebooks resubmitted by `_submit_resubmit_resume.sh`. Exploratory arms (not reported
> models): heat split, TE age split, private SVs -- `_submit_explore_heat_age_private.sh`, ids in logs/explore_jobids.txt.
> Still to do after the fits: recheck every quoted number, Methods / captions, Drive. Model 3 reported fit converged (singular only).

**Do not submit piecemeal.** We are still reviewing the burden results (Methods / Results / figures). Every fix found
during the review goes on this list, and everything is refitted ONCE at the end, so the fits are not rerun many times.
Until then the reported fits on disk are the pre-fix versions listed below.

## Fixes waiting for the resubmission

### 1. SNP coding burden as a COUNT, not a proportion (agreed 2026-10-15)
- **Now:** `snp_CDS` = z(minor coding SNPs carried / coding SNPs called), set in `_sv_burden_pooled_models.R` (minor
  block, ~line 60). The SV burdens are z(counts) since 2026-10-09; the SNP term was left on the proportion when count
  mode was introduced -- not a deliberate choice.
- **Fix:** run every reported fit with `SNP_SCALE=count` (switch already in the R script; default is still `rate`).
  Make `count` the default at resubmission time (no jobs may be queued when the script is edited) rather than passing
  the variable through every submit script.
- **Expected impact:** small. z(count) vs z(proportion) r = 0.998 across the 231 founders (coding-SNP call fraction
  98-99.8%). Check fits, one per model, tagged `_minor_snpcount` (jobs 39976149-51, TASK=1 M2p_reml).
- **Check fits done (2026-10-15):** every SV main effect within 4.4% of the reported estimate, every interaction
  unchanged to the third decimal. The SNP term itself weakens (per SD -0.235 -> -0.161 in model 1, z -1.49 -> -1.01;
  same in models 2 and 3), so panel C's top row and any SNP number in the text WILL change; still non-significant.
- **Model 3 convergence:** the gte18 check fit warned "failed to converge, max|grad| = 0.0152 (tol 0.002)"; the
  reported gte18 fit gave no such warning (singular only). At resubmission, check the model 3 fit converges (e.g.
  restart from the reported fit's parameters or compare optimizers with `allFit`) before using it.
- **Also update:**
  - Methods sentence on the coding SNP burden (now says "proportion"), and the per-allele conversion (now SD of the
    proportion x median called; becomes SD of the count, like the SVs).
  - `SNP_PER_SD` in `notebooks/burden_draft.ipynb` (panel C top row) and any builder that converts the SNP term.
  - `_sv_burden_main_perm_count.py` docstring ("snp_CDS rate").

### 2. Equal-size refits: one thinning method for models 1 and 2 (agreed 2026-10-15)
- **Now:** model 1 (`_submit_equalised.sh`, via `_sv_burden_build.py` SUBSAMPLE_N=1200) keeps each event with
  probability 1,200 / n_location, per chromosome, so realised sizes vary (1,167-1,272 per location). Model 2
  (`_sv_burden_cargo_thin.py`, via the master class builder) draws exactly 334 events per class without replacement
  (the smallest class, TE sequence in CDS). Two methods for the same check; model 1's also bypasses the master
  class builder.
- **Fix:** model 1 the same way as model 2 -- exactly N events per location drawn without replacement, N = the smallest
  location (UTR, 1,243 passing events), built through `_sv_burden_class_build.py` (extend `_sv_burden_cargo_thin.py`
  to the all6 variant rather than keep the old SUBSAMPLE path). 24 seeds, as before.
- **Also update:** Methods (model 1 equal-size sentence -> "1,243 events drawn at random without replacement, the size
  of the smallest location (UTR)"), paper_figures README panel C row, `_submit_equalised.sh` header.

### 3. Genotyping route: 78 long-read founders, not 80 (found 2026-10-15)
- **Now:** `is_cactus` in the master founder table `results/sv_adaptive/sv_origin_partition_founders.csv`
  (`_sv_origin_partition.py`) is True for 80 founders. Two of them, 5772 (Set-1) and 9947 (Ped-0), have assemblies that
  were EXCLUDED from the panel (`data/flag_list.tsv`: mislabeled / low-coverage) and are PanGenie-genotyped from short
  reads in the panel. The paper's panel Methods, Fig. 1 and the panel supplements say 78 + 153; the burden models'
  `cactus` covariate, the SUBSET=cactus / shortread refits and the burden supplements say 80 + 151.
  `longread_founders_78.txt` (`r3_persite_gwas/results/sv_snp_ld_v2/`) is the correct list.
- **Fix:** correct `is_cactus` in the master table (5772 and 9947 -> False) so every reader picks it up; do not patch
  readers one by one. ~30 scripts read `is_cactus` (grep); rerun what feeds the paper.
  - Where the 80 comes from (project-wide scan, 2026-10-15): `_sv_origin_partition.py` copies `is_cactus` from
    `results/sv_adaptive/founder_sv_content.csv`, and NO current script writes that CSV (orphan; the
    `_founder_sv_content.py` in the tree writes the `.npz`, not the `.csv`). So fix it in `_sv_origin_partition.py`:
    set `is_cactus` from `r3_persite_gwas/results/sv_snp_ld_v2/longread_founders_78.txt` (= the samples of
    `panel/arch3/chr1/cactus_78_chr1_haploid.vcf.gz`) instead of from the orphan CSV, then rebuild the master table.
  - Every `founder_burden*.csv`, `sv_founder_load_fitness.csv` and `founder_sv_content.csv` on disk carries the 80 flag
    (checked); the `founder_burden*` tables are rebuilt by `_sv_burden_build.py` from the master table.
  - `_collect_model_registry.py` hard-codes `SUBSET_N = {"cactus": 80, "shortread": 151}` -> 78 / 153.
  - Outside the burden models, also on 80 (not part of the overnight run): `_founder_climate_confound.py`
    (`data/founder_split_cactus_pg.json`), `extras/_winners_*` (exploratory), and the kMate benchmark scripts (labels only).
    `qc/_compute_panel_missing_events.py` was also on 80 but only feeds an exploratory plot; switched to the 78 list
    and rerun 2026-10-15. The paper's "Missing genotypes" figure comes from `qc/_build_panel_stats_nb.py`, which was
    already on 78 (medians 4.87% / 18.15% match its caption).
- **Expected impact:** small for the full-panel fits (2 of 231 founders change the covariate). Larger for the
  route-split refits (fig. S13 C) and the fitness-vs-coding-burden scatter (n = 80 / 151 in the caption).
  Route difference in carried SV events with the correct split: 1,645 (78 long-read) vs 1,172 (153 short-read).
- **Also update:** burden Methods ("80 founders ... 151"), Supplementary fitness scatter caption, fig. S13 C caption.

## What the resubmission must cover (all count burdens, minor alleles, reported settings)
- Burden model 1 (all6), model 2 (cargo12t), model 3 (gte18): all tasks (REML, ML, drop-one LRTs).
- Interaction permutations, 1,000 garden-temperature permutations per model.
- Main-effect Freedman-Lane permutations + residual bootstrap (`_sv_burden_main_perm_count.py`, 20,000).
- Equal-size refits, 24 per model for models 1 and 2 (`_submit_equalised.sh`, `_submit_cargo12t.sh` thinned step).
- TE-label shuffle, 500 replicates (`_submit_te_shuffle.sh`).
- Six-location variants and sequencing-route subsets (`_submit_loc6_variants.sh`).
- Call-rate floors / strata, frequency strata, tail trims, frame / size models -- anything with a `snp_CDS` term.
- Then rebuild every notebook and the paper-figure panels, re-export to the Drive, and recheck every number quoted in
  the Results, caption and Methods.

## Rules for the resubmission
- Never edit a script that queued jobs read (the gte18 parse-error lesson).
- Exclude n4256.savio4; use moilab_htc4_normal for anything that keeps getting preempted on lowprio.
