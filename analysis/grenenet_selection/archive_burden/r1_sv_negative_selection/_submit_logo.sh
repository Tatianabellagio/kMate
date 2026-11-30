#!/bin/bash
# Leave-one-garden-out. Is a burden effect carried by a handful of gardens?
# The concern is specific: at the hot sites selection was strong enough that survival is itself
# climate-filtered, so the founders contributing signal there are not a random subset. If a context's
# effect is produced by those gardens, dropping them one at a time will move it; if it is a population
# tendency expressed everywhere, no single garden will matter much.
# Arm 0 is the symmetric share parameterisation, arm 1 the six-burden fit as reported.
#SBATCH --job-name=logo
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=16G
#SBATCH --time=04:00:00
#SBATCH --array=0-61
#SBATCH --output=logs/logo_%A_%a.out
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
GARDENS=(1 2 4 5 6 9 10 11 12 13 23 24 25 26 27 28 32 33 37 42 43 45 46 48 49 52 53 54 55 57 60)
ARM=$((SLURM_ARRAY_TASK_ID / 31))
export GARDEN_DROP=${GARDENS[$((SLURM_ARRAY_TASK_ID % 31))]}
if [ "$ARM" = "0" ]; then export PARAM=share PARAM_DROP=intergenic; fi
export POOL_SET=all6 INTER_SET=all BURDEN_ORIGIN=all ONESTAGE_DIR=onestage_all
export FINAL_OUT=final_models_pooled_all BURDEN_MODE=${BURDEN_MODE:-rate} CRTAG=${CRTAG:-} TASK=1
export EXTRA_FIXED="obio1c + obio1c:bio1c"
export EXTRA_RE="(0 + obio1c | garden)" RE_DROP=fid
/global/home/users/tbellg/miniforge3/envs/r_env/bin/Rscript _sv_burden_pooled_models.R
