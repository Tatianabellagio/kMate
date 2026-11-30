#!/bin/bash
# PARAM=share: placement as a portion of total load, with NO reference context. The six shares sum to one,
# so one is always redundant; sum-to-zero coding spends that redundancy on a symmetric constraint instead
# of on an arbitrary yardstick, and each coefficient becomes that context's effect relative to the average
# of the six. Run twice only so the sixth coefficient is fitted directly rather than recovered.
#SBATCH --job-name=param_share
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=16G
#SBATCH --time=04:00:00
#SBATCH --array=0-17
#SBATCH --output=logs/param_share_%A_%a.out
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export TASK=$((SLURM_ARRAY_TASK_ID % 9))
case $((SLURM_ARRAY_TASK_ID / 9)) in
  0) export PARAM=share PARAM_DROP=intergenic ;;
  1) export PARAM=share PARAM_DROP=CDS ;;
esac
export POOL_SET=all6 INTER_SET=all BURDEN_ORIGIN=all ONESTAGE_DIR=onestage_all
export FINAL_OUT=final_models_pooled_all BURDEN_MODE=${BURDEN_MODE:-rate} CRTAG=${CRTAG:-}
export EXTRA_FIXED="obio1c + obio1c:bio1c"
export EXTRA_RE="(0 + obio1c | garden)" RE_DROP=fid
/global/home/users/tbellg/miniforge3/envs/r_env/bin/Rscript _sv_burden_pooled_models.R
