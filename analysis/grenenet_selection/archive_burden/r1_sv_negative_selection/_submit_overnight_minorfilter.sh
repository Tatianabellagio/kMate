#!/bin/bash
# Overnight 2026-10-09: rebuild the event set with the MINOR-allele carrier filter (>= 2 minor-allele carriers, call rate
# >= 90%; was >= 2 non-Col-0 carriers, 21 events differ), then every COUNT fit, robustness arm and permutation null the
# count notebooks read -- the count branch brought to the point the rate branch had -- then rebuild the notebooks.
# Free preemptible lane throughout (co_moilab, savio_lowprio, requeued if preempted).
#
#   P1 (one job)  catalog -> gene x TE classes -> event classes -> carriers                       (all must succeed)
#   P2 (array)    burden tables: non-Col-0 0.9 (gcargo check); minor 0.9 / 0.7 / 0.5; strata freq, size, callrate,
#                 tierdens, tiersize                                                                (each must succeed)
#   P3 (one job)  cargo build + export (default, _split, _split2), class variants (size10 cont frame gte15 cdssz10
#                 cargo12t, --write), gcargo (non-Col-0 then minor), TE-label shuffle tables (500 seeds); then non-fatal
#                 figure inputs (main-figure checks, event polarity, classic SFS, variant-count check)
#   FITS (after P3), all BURDEN_MODE=count, CRTAG minor:
#     minor_refit 0-67 (all6, strata, Cactus private strata, panels, trims) | equalised all6 -> share -> basis (chained:
#     they rebuild the same seed tables) | enrichment share + basis | `_submit_count_notebooks.sh` (cargo variants,
#     gene cargo, gte15, cds2 floors, call-rate tiers, overcount/precedence) | call-rate sv6 count arms (18-47) |
#     cargo thinned (cargo10) | `_submit_cargo12t.sh` (fits + thinned) | permutations (all6, cargo10, cargo12t, cds2;
#     1,000 each) | leave-one-garden-out, garden subsets, robustness battery (enrichment) | TE-label shuffle (500)
#   NB (after every fit): the count notebooks, burden_draft (executed in place), and the notebooks that read the event
#     set (main figures, allele change, context cascade, insertion cargo, CDS genes)
# Usage (from r1_sv_negative_selection): bash _submit_overnight_minorfilter.sh   -> job ids in logs/overnight_jobids.txt
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
K=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
B=/global/home/users/tbellg/miniforge3/envs/basic/bin/python
LP="--account=co_moilab --qos=savio_lowprio --requeue"
IDS=logs/overnight_jobids.txt; : > $IDS
log() { echo "$1 $2" | tee -a $IDS; }
MUST='must() { echo "STEP $1: start $(date +%H:%M)"; shift; "$@" || { echo "STEP FAILED -- stopping"; exit 1; }; echo "STEP ok"; }'
RUN='run() { echo "STEP $1: start $(date +%H:%M)"; shift; if "$@"; then echo "STEP ok"; else echo "STEP FAILED (non-fatal)"; fi; }'

# ---------------- P1: event set ----------------
PRE=${PRE:-}                                      # jobs still reading the current tables (afterany:<ids>), if any
P1=$(sbatch --parsable $LP ${PRE:+--dependency=$PRE} --partition=savio4_htc --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=96G --time=12:00:00 \
     --job-name=on_p1_events -o logs/on_p1_events_%j.out --wrap="cd $PWD; $MUST
must catalog $K _sv_event_catalog.py
must gcargo_classes $B _sv_gcargo_classes.py
must event_classes $B _sv_event_classes.py
must carriers $K _sv_event_carriers.py")
log P1 $P1

# ---------------- P2: burden tables (parallel) ----------------
P2=$(sbatch --parsable $LP --partition=savio4_htc --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=96G --time=12:00:00 --array=0-8 \
     --dependency=afterok:$P1 --job-name=on_p2_burden -o logs/on_p2_burden_%A_%a.out --wrap="cd $PWD; set -e
case \$SLURM_ARRAY_TASK_ID in
  0) SV_UNIT=event COUNT=nonref $K _sv_burden_build.py ;;
  1) SV_UNIT=event COUNT=minor $K _sv_burden_build.py ;;
  2) SV_UNIT=event COUNT=minor SV_CALL_MIN=0.7 $K _sv_burden_build.py ;;
  3) SV_UNIT=event COUNT=minor SV_CALL_MIN=0.5 $K _sv_burden_build.py ;;
  4) COUNT=minor STRATUM=freq $K _sv_burden_strata.py ;;
  5) COUNT=minor STRATUM=size $K _sv_burden_strata.py ;;
  6) COUNT=minor STRATUM=callrate SV_CALL_MIN=0.5 MIN_CAR=2 $K _sv_burden_strata.py ;;
  7) COUNT=minor STRATUM=tierdens SV_CALL_MIN=0.5 MIN_CAR=2 $K _sv_burden_strata.py ;;
  8) COUNT=minor STRATUM=tiersize SV_CALL_MIN=0.5 MIN_CAR=2 $K _sv_burden_strata.py ;;
esac
echo DONE")
log P2 $P2

# ---------------- P3: cargo / class / gcargo / shuffle tables ----------------
P3=$(sbatch --parsable $LP --partition=savio4_htc --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=96G --time=12:00:00 \
     --dependency=afterok:$P2 --job-name=on_p3_tables -o logs/on_p3_tables_%j.out --wrap="cd $PWD; $MUST; $RUN
must cargo_build env COUNT=minor $K _sv_burden_cargo_build.py
must cargo_export env COUNT=minor $K _sv_burden_cargo_export.py
must cargo_export_split env COUNT=minor OUTTAG=_split $K _sv_burden_cargo_export.py
must cargo_export_split2 env COUNT=minor OUTTAG=_split2 $K _sv_burden_cargo_export.py
must class_variants $B _sv_burden_class_build.py size10 cont frame gte15 cdssz10 cargo12t --write
must gcargo_nonCol0 $K _sv_burden_gcargo_build.py
must gcargo_minor $K _sv_burden_gcargo_minor_build.py
must te_shuffle_tables $K _sv_burden_te_shuffle_build.py
run variant_counts_check $B _sv_burden_variant_counts.py
run main_figures_checks $K _sv_main_figures_checks.py
run event_polarity $K _sv_event_polarity.py
run classic_sfs $K _sv_classic_sfs.py")
log P3 $P3

# ---------------- FITS (count) ----------------
D="--dependency=afterok:$P3"
F=()
add() { F+=("$2"); log "$1" "$2"; }
add minor_refit_count $(sbatch --parsable $LP $D --partition=savio4_htc --array=0-67 --export=ALL,BURDEN_MODE=count \
    --job-name=on_refit_count -o logs/on_refit_count_%A_%a.out _submit_minor_refit.sh)
EQ1=$(sbatch --parsable $LP $D --partition=savio3_htc --export=ALL,COUNT=minor,BURDEN_MODE=count \
    --job-name=on_eq_count -o logs/on_eq_count_%A_%a.out _submit_equalised.sh); add eq_all6 $EQ1
EQ2=$(sbatch --parsable $LP --dependency=afterany:$EQ1 --partition=savio3_htc --export=ALL,COUNT=minor,BURDEN_MODE=count \
    --job-name=on_eqshare_count -o logs/on_eqshare_count_%A_%a.out _submit_equalised_share.sh); add eq_share $EQ2
EQ3=$(sbatch --parsable $LP --dependency=afterany:$EQ2 --partition=savio3_htc --export=ALL,COUNT=minor,BURDEN_MODE=count \
    --job-name=on_eqbasis_count -o logs/on_eqbasis_count_%A_%a.out _submit_equalised_param.sh); add eq_basis $EQ3
add param_share $(sbatch --parsable $LP $D --partition=savio4_htc --export=ALL,BURDEN_MODE=count,CRTAG=_minor \
    --job-name=on_share_count -o logs/on_share_count_%A_%a.out _submit_param_share.sh)
add param_basis $(sbatch --parsable $LP $D --partition=savio3_htc --export=ALL,BURDEN_MODE=count,CRTAG=_minor \
    --job-name=on_basis_count -o logs/on_basis_count_%A_%a.out _submit_param_enrich.sh)
DEP="afterok:$P3" bash _submit_count_notebooks.sh > logs/on_count_notebooks_ids.txt
while read -r name id part; do add "cnb_$name" "$id"; done < <(grep -E "^[a-z0-9_]+ [0-9]+ " logs/on_count_notebooks_ids.txt)
add callrate_count $(sbatch --parsable $LP $D --partition=savio4_htc --array=18-47 --export=ALL,MT=_minor \
    --job-name=on_callrate_count -o logs/on_callrate_count_%A_%a.out _submit_refit_callrate.sh)
add cargo_thin $(sbatch --parsable $LP $D --partition=savio3_htc --job-name=on_cargo_thin -o logs/on_cargo_thin_%A_%a.out _submit_cargo_thin.sh)
DEP="afterok:$P3" bash _submit_cargo12t.sh > logs/on_cargo12t_ids.txt
for id in $(grep -o "[0-9]\{6,\}" logs/on_cargo12t_ids.txt); do add cargo12t $id; done
add perm_count $(sbatch --parsable $LP $D -o logs/on_perm_count_%A_%a.out _submit_perm_count.sh)
add logo_count $(sbatch --parsable $LP $D --partition=savio3_htc --export=ALL,BURDEN_MODE=count,CRTAG=_minor \
    --job-name=on_logo_count -o logs/on_logo_count_%A_%a.out _submit_logo.sh)
add gsub_count $(sbatch --parsable $LP $D --partition=savio3_htc --export=ALL,BURDEN_MODE=count,CRTAG=_minor \
    --job-name=on_gsub_count -o logs/on_gsub_count_%A_%a.out _submit_garden_subsets.sh)
add robust_count $(sbatch --parsable $LP $D --partition=savio4_htc --export=ALL,BURDEN_MODE=count,CRTAG=_minor \
    --job-name=on_robust_count -o logs/on_robust_count_%A_%a.out _submit_robust_new.sh)
add teshuf_count $(sbatch --parsable $LP $D --partition=savio4_htc --export=ALL,BURDEN_MODE=count \
    --job-name=on_teshuf_count -o logs/on_teshuf_count_%A_%a.out _submit_te_shuffle.sh)

# ---------------- NB: notebooks ----------------
ALL=$(IFS=:; echo "${F[*]}")
NBD=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/notebooks
NB=$(sbatch --parsable $LP --partition=savio4_htc --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=64G --time=24:00:00 \
     --dependency=afterany:$ALL --job-name=on_notebooks -o logs/on_notebooks_%j.out --wrap="cd $PWD; $RUN
for b in _build_sv_burden_model_nb.py _build_sv_burden_enrichment_nb.py _build_sv_burden_cargo_nb.py _build_sv_burden_gcargo_nb.py \
         _build_sv_burden_callrate_nb.py _build_sv_burden_cds_vs_rest_nb.py _build_sv_burden_size_vs_te_nb.py _build_sv_burden_size_nb.py \
         _build_sv_burden_frame_nb.py _build_sv_burden_te_gene_nb.py; do
  run count_\${b%.py} sh -c \"BURDEN_MODE=count $B \$b > logs/on_nb_count_\${b%.py}.log 2>&1\"
done
run burden_draft sh -c \"cd $NBD && /global/home/users/tbellg/miniforge3/envs/basic/bin/jupyter-nbconvert --to notebook --execute --inplace --ExecutePreprocessor.kernel_name=basic --ExecutePreprocessor.timeout=3600 burden_draft.ipynb > $PWD/logs/on_nb_burden_draft.log 2>&1\"
for b in _build_main_fig1_nb.py _build_main_fig2_nb.py _build_sv_main_figures_nb.py _build_sv_allele_change_te_nb.py \
         _build_context_cascade_nb.py _build_insertion_cargo_rm_nb.py _build_sv_cds_genes_nb.py; do
  run \${b%.py} sh -c \"$B \$b > logs/on_nb_\${b%.py}.log 2>&1\"
done")
log NB $NB
echo "submitted; ids in $IDS"
