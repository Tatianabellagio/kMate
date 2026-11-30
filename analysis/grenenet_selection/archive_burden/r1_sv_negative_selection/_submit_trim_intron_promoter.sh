#!/bin/bash
# The two tail trims missing from `_submit_minor_refit.sh` (tasks 59-67): drop the founders in the top 10% of the
# intron and of the promoter burden, location-only model (all6), count minor-allele burdens. With these every one of
# the six locations has its own-tail trim, as the trims figure in burden_draft.ipynb shows. Settings as task 64-67.
#SBATCH --job-name=trim_ip
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=16G
#SBATCH --time=10:00:00
#SBATCH --array=0-1
#SBATCH --exclude=n0041.savio4
#SBATCH --output=logs/trim_ip_%A_%a.out
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
export BURDEN_ORIGIN=all ONESTAGE_DIR=onestage_all FINAL_OUT=final_models_pooled_all
export EXTRA_RE="(0 + obio1c | garden)" RE_DROP=fid CRTAG=_minor BURDEN_MODE=count
export EXTRA_FIXED="obio1c + obio1c:bio1c" POOL_SET=all6 INTER_SET=all TASK=1 TRIM_SIDE=hi TRIM_PCT=10
case $SLURM_ARRAY_TASK_ID in
  0) export TRIM_BY=intron ;;
  1) export TRIM_BY=promoter ;;
esac
echo "[$(date)] host=$(hostname) POOL_SET=$POOL_SET TRIM=$TRIM_BY TASK=$TASK CRTAG=$CRTAG MODE=$BURDEN_MODE"
/global/home/users/tbellg/miniforge3/envs/r_env/bin/Rscript _sv_burden_pooled_models.R
