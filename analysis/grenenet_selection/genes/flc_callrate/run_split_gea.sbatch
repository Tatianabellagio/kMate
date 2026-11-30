#!/bin/bash
#SBATCH --job-name=flc_split_gea
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=savio_lowprio
#SBATCH --cpus-per-task=8
#SBATCH --time=8:00:00
#SBATCH --array=0-21
#SBATCH --requeue
#SBATCH --output=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes/flc_callrate/results/logs/split_gea_%x_%A_%a.out
# flc_split_gea.py lfmm <class> <axis>: production Y of the class + the FLC bubble rows genotyped in the short-read founders.
# One array per class (memory differs), task = axis. Usage: sbatch --mem=180G --job-name=snp run_split_gea.sbatch snp
set -euo pipefail
export KMATE_PANEL=arch3v2
AXES=(bio1 bio2 bio3 bio4 bio5 bio6 bio7 bio8 bio9 bio10 bio11 bio12 bio13 bio14 bio15 bio16 bio17 bio18 bio19 pc1 pc2 pc3)
echo "== host $(hostname) | $1 ${AXES[$SLURM_ARRAY_TASK_ID]} =="
/global/home/users/tbellg/miniforge3/envs/kmate/bin/python -u \
  /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes/flc_callrate/flc_split_gea.py lfmm "$1" "${AXES[$SLURM_ARRAY_TASK_ID]}"
echo "== ALLDONE $1 ${AXES[$SLURM_ARRAY_TASK_ID]} =="
