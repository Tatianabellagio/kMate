#!/bin/bash
# Targeted garden exclusions, to test whether the non-coding positives are produced by the hot,
# strongly-selected sites. Five subsets, each fitted under both parameterisations:
#   0  drop gardens 4 and 32            the two hot sites named as the suspects
#   1  drop the 6 warmest gardens
#   2  drop the 8 harshest gardens      lowest mean fitness, i.e. strongest selection
#   3  fit on the 16 coldest only       drops the whole warm half
#   4  fit on the 16 warmest only       drops the whole cold half
#SBATCH --job-name=gsubset
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=16G
#SBATCH --time=04:00:00
#SBATCH --array=0-9
#SBATCH --output=logs/gsubset_%A_%a.out
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
SETS=(
  "4:32"
  "26:10:13:60:43:32"
  "33:27:12:32:4:2:10:24"
  "26:10:13:60:43:32:4:28:45:2:5:6:11:12:9"
  "54:53:57:33:52:49:55:25:46:42:1:48:37:27:23:24"
)
ARM=$((SLURM_ARRAY_TASK_ID / 5))
export GARDEN_DROP=${SETS[$((SLURM_ARRAY_TASK_ID % 5))]}
if [ "$ARM" = "0" ]; then export PARAM=share PARAM_DROP=intergenic; fi
export POOL_SET=all6 INTER_SET=all BURDEN_ORIGIN=all ONESTAGE_DIR=onestage_all
export FINAL_OUT=final_models_pooled_all BURDEN_MODE=${BURDEN_MODE:-rate} CRTAG=${CRTAG:-} TASK=1
export EXTRA_FIXED="obio1c + obio1c:bio1c"
export EXTRA_RE="(0 + obio1c | garden)" RE_DROP=fid
/global/home/users/tbellg/miniforge3/envs/r_env/bin/Rscript _sv_burden_pooled_models.R
