#!/bin/bash
# Interaction permutation nulls on COUNT burdens (minor alleles), the count counterparts of `_submit_perm_minor.sh` and
# `_submit_perm_cds2.sh` (2026-10-09): each replicate shuffles which temperature belongs to which garden and refits M2p
# REML with the settings of the count fit it tests. Outputs perm/perm_M2p_reml<SUF>_<seed>.csv, SUF carrying _count.
#   tasks   0- 99: location-only model (all6)                 seeds 1-1000   final_models_pooled_all
#   tasks 100-199: content model of record (cargo10)          seeds 1-1000   final_models_cargo
#   tasks 200-299: content model, reference TE as a location (cargo12t)   final_models_cargo
#   tasks 300-399: coding vs everything else (cds2, no INTER_SET, as fitted) final_models_pooled_all
#SBATCH --job-name=perm_count
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=savio_lowprio
#SBATCH --requeue
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=16G
#SBATCH --time=10:00:00
#SBATCH --array=0-399
#SBATCH --output=logs/perm_count_%A_%a.out
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
export BURDEN_ORIGIN=all ONESTAGE_DIR=onestage_all EXTRA_FIXED="obio1c + obio1c:bio1c"
export EXTRA_RE="(0 + obio1c | garden)" RE_DROP=fid CRTAG=_minor BURDEN_MODE=count TASK=1
i=$SLURM_ARRAY_TASK_ID; arm=$(( i / 100 )); k=$(( i % 100 ))
case $arm in
  0) export POOL_SET=all6 INTER_SET=all FINAL_OUT=final_models_pooled_all ;;
  1) export POOL_SET=cargo10 INTER_SET=all FINAL_OUT=final_models_cargo BURDEN_FILE=founder_burden_event_cargo_minor.csv ;;
  2) export POOL_SET=cargo12t INTER_SET=all FINAL_OUT=final_models_cargo BURDEN_FILE=founder_burden_event_cargo12t_minor.csv ;;
  3) export POOL_SET=cds2 FINAL_OUT=final_models_pooled_all ;;
esac
for j in $(seq 0 9); do
  export PERM_SEED=$(( k * 10 + j + 1 ))
  /global/home/users/tbellg/miniforge3/envs/r_env/bin/Rscript _sv_burden_pooled_models.R
done
