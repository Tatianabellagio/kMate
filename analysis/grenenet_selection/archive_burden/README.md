# archive_burden: the burden pipeline before `burden/` (retired 2026-10-17)

Everything here was replaced by the folder `analysis/grenenet_selection/burden/`, which now produces every burden result
in the paper (Fig. 2 and the burden supplements) from one table builder, one model script and one notebook:

| step | `burden/` | replaced here |
|---|---|---|
| coding SNP burden, kinship | `founder_snps.py` | `_sv_burden_build.py` (+ `_sv_burden_onestage_export.py` for kinship.csv) |
| founder, fitness and burden tables | `build_tables.py` | `_sv_burden_build.py`, `_sv_burden_class_build.py`, `_sv_burden_strata.py`, `_sv_burden_cargo_thin.py`, `_burden_founder_table.py` |
| every fit (one line each) | `fits.txt` -> `fit.R` | `_sv_burden_pooled_models.R` and ~70 `_submit_*.sh` / `_resubmit_*` drivers, `_collect_model_registry.py` |
| permutation p, leave-one-out | `tests.py` | `_sv_burden_main_perm_count.py`, `_sv_burden_main_perm.py` |
| Fig. 2E and its matching supplement | `allele_change.py`, `allele_matching.py` | `_sv_matched_excess.py` (+ `sv_excess` in `_sv_te_common.py`, removed) |
| figures | `figures.ipynb` | `notebooks/burden_draft.ipynb`, the `_build_sv_burden_*_nb.py` builders and `notebooks/burden_count/` |
| driver | `run.sh` | `_submit_resubmit*.sh`, `RESUBMIT_TODO.md` (the resubmission it tracked is done) |

`burden/` reproduced the reported numbers of the old pipeline (every table term, every fit to optimiser precision, and
Fig. 2E and its supplement exactly; asserted) before the 2026-10-17 fix of SV location (flanking bases of anchor-padded
records), after which every result was rebuilt. Intended differences: trims cut on counts
instead of rates; the long-read / short-read difference is compared per carried event; fits restart the optimiser when
lme4's gradient check flags them.

The tree mirrors the original: a file's old path is its path here without the `archive_burden/` prefix.
`MANIFEST.csv` lists every file moved (original path, git-tracked or not, what replaced it). Moved with plain `mv`
(not `git mv`), so in git the 49 tracked files show as deleted at the old path and untracked here until committed.

Also here: the exploratory arms of 2026-10-16 (`_explore_fit.sh`, `_submit_explore_heat_age_private.sh`,
`_explore_summary.py`), not reported, read in `burden/README_exploratory_2026-10-16.md`. Their outputs stay in
`r1_sv_negative_selection/results/sv_adaptive/final_models_*`.

These scripts still run from here only with their paths fixed (they locate inputs relative to their own folder);
nothing live imports them.
