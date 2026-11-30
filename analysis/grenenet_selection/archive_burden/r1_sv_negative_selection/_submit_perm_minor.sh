#!/bin/bash
# Interaction permutation nulls on the MINOR-allele burdens, same tables and settings as the minor fits
# (`_submit_minor_refit.sh`): each replicate shuffles which temperature belongs to which garden and refits M2p (REML).
#   tasks 0-99  : reported model (all6), seeds 1-1000  -> final_models_pooled_all/perm/perm_M2p_reml<SUF>_minor_<seed>.csv
#   tasks 100-199: cargo model (cargo10), seeds 1-1000 -> final_models_cargo/perm/perm_M2p_reml<SUF>_minor_<seed>.csv
#SBATCH --job-name=perm_minor
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=16G
#SBATCH --time=10:00:00
#SBATCH --array=0-199
#SBATCH --exclude=n0041.savio4
#SBATCH --output=logs/perm_minor_%A_%a.out
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
export BURDEN_ORIGIN=all ONESTAGE_DIR=onestage_all EXTRA_FIXED="obio1c + obio1c:bio1c"
export EXTRA_RE="(0 + obio1c | garden)" RE_DROP=fid CRTAG=_minor BURDEN_MODE=rate INTER_SET=all TASK=1
i=$SLURM_ARRAY_TASK_ID
if [ "$i" -lt 100 ]; then export POOL_SET=all6 FINAL_OUT=final_models_pooled_all; k=$i
else export POOL_SET=cargo10 FINAL_OUT=final_models_cargo BURDEN_FILE=founder_burden_event_cargo_minor.csv; k=$(( i - 100 )); fi
for j in $(seq 0 9); do
  export PERM_SEED=$(( k * 10 + j + 1 ))
  /global/home/users/tbellg/miniforge3/envs/r_env/bin/Rscript _sv_burden_pooled_models.R
done
