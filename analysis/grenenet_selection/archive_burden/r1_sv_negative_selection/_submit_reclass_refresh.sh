#!/bin/bash
# Refresh everything downstream of the content classes after the 2026-10-08 classification change in
# `_sv_gcargo_classes.py`: "some TE" now needs >= 10% of the sequence masked as TE (TE_FLOOR; was > 0) and "simple
# repeat" >= 50% simple-repeat sequence (SIMPLE_MIN; was > 0); `_sv_event_classes.py` adds the `replacement` flag.
# TE content (span_te >= 0.5) did not change, so the cargo model of record, its permutation null and the size /
# continuous / frame variants are untouched (step 1 re-checks that their burden tables are identical).
#
#   step 1 (one job): every derived table that reads the content classes, then the two burden tables that use them
#                     (gte15: any TE / gene / other; gcargo16: gene x TE -- its non-Col-0 table first, which the
#                     minor-allele build checks itself against), then the per-allele table
#   step 2 (arrays):  refit those two models (all tasks: REML, ML, one ML drop per interaction for the LRTs)
#   step 3 (one job): rebuild every notebook that has a builder; a failing builder is logged, the rest go on
# Logs: logs/reclass_{prep,gte15,gcargo16,notebooks}_*.out; per-step status lines start with "STEP".
# Usage (from r1_sv_negative_selection, any node): bash _submit_reclass_refresh.sh
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
H="--account=co_moilab --partition=savio4_htc --qos=moilab_htc4_normal --nodes=1 --ntasks=1 --cpus-per-task=1 --exclude=n0041.savio4"
K=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
B=/global/home/users/tbellg/miniforge3/envs/basic/bin/python
R=/global/home/users/tbellg/miniforge3/envs/r_env/bin/Rscript

PREP=$(sbatch --parsable $H --mem=96G --time=10:00:00 --job-name=reclass_prep -o logs/reclass_prep_%j.out --wrap="
cd $PWD
run() { echo \"STEP \$1: start \$(date +%H:%M)\"; shift; if \"\$@\"; then echo \"STEP ok\"; else echo \"STEP FAILED (exit \$?)\"; fi; }
must() { echo \"STEP \$1: start \$(date +%H:%M)\"; shift; \"\$@\" || { echo \"STEP FAILED -- stopping (the fits need this)\"; exit 1; }; echo \"STEP ok\"; }
run classic_sfs $K _sv_classic_sfs.py
run event_polarity $K _sv_event_polarity.py
for t in '' _rec2 _event2 _eventbench07_2; do run purging_seqclass\$t env SV_TAG=\$t $B _sv_purging_seqclass.py; done
run purging_candidates $B _sv_purging_candidates.py
run insertion_gene_cargo $B _insertion_gene_cargo.py
run cds_genes $B _sv_cds_genes.py
run cds_carrier_expression $B _cds_sv_carrier_expression.py
run main_figures_checks $K _sv_main_figures_checks.py
must check_unchanged_tables $B _sv_burden_class_build.py size10 cont frame
must gte15_table $B _sv_burden_class_build.py gte15 --write
must gcargo16_table_nonCol0 $K _sv_burden_gcargo_build.py      # the minor build checks its event set against this one
must gcargo16_table $K _sv_burden_gcargo_minor_build.py
must allele_table $B _sv_allele_change_table.py
")
G15=$(sbatch --parsable $H --mem=32G --time=12:00:00 --array=0-17 --dependency=afterok:$PREP --job-name=reclass_gte15 \
  -o logs/reclass_gte15_%A_%a.out --wrap="cd $PWD && export POOL_SET=gte15 INTER_SET=all BURDEN_ORIGIN=all ONESTAGE_DIR=onestage_all \
  FINAL_OUT=final_models_cargo BURDEN_FILE=founder_burden_event_gte15_minor.csv CRTAG=_minor BURDEN_MODE=rate \
  EXTRA_FIXED='obio1c + obio1c:bio1c' EXTRA_RE='(0 + obio1c | garden)' RE_DROP=fid TASK=\$SLURM_ARRAY_TASK_ID && $R _sv_burden_pooled_models.R")
G16=$(sbatch --parsable --array=0-18 --dependency=afterok:$PREP -o logs/reclass_gcargo16_%A_%a.out _submit_gcargo_minor.sh)
NB=$(sbatch --parsable $H --mem=64G --time=24:00:00 --dependency=afterany:$G15:$G16 --job-name=reclass_notebooks -o logs/reclass_notebooks_%j.out --wrap="
cd $PWD
for b in _build_sv_allele_change_te_nb.py _build_sv_burden_frame_nb.py _build_sv_burden_size_nb.py _build_sv_burden_size_vs_te_nb.py \
         _build_sv_burden_cargo_nb.py _build_sv_burden_te_gene_nb.py _build_sv_burden_gcargo_nb.py _build_sv_burden_model_nb.py \
         _build_sv_burden_callrate_nb.py _build_sv_burden_cds_vs_rest_nb.py _build_sv_burden_diagnostics_nb.py _build_sv_burden_enrichment_nb.py \
         _build_sv_burden_founder_composition_nb.py _build_sv_burden_overcount_nb.py _build_sv_cds_genes_nb.py _build_context_cascade_nb.py \
         _build_insertion_cargo_rm_nb.py _build_main_fig1_nb.py _build_main_fig2_nb.py _build_sv_main_figures_nb.py \
         _build_sv_purging_fixed_allele_nb.py _build_te_library_supp_nb.py _build_gea_te_nb.py; do
  echo \"STEP \$b: start \$(date +%H:%M)\"
  if $B \$b > logs/reclass_nb_\${b%.py}.log 2>&1; then echo \"STEP ok\"; else echo \"STEP FAILED (see logs/reclass_nb_\${b%.py}.log)\"; fi
done
")
echo "prep $PREP | gte15 fits $G15 | gcargo16 fits $G16 | notebooks $NB"
