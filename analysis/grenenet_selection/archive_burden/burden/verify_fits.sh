#!/bin/bash
# One-off: fit each code path of fit.R once, to compare with the reported fits of 2026-10-16 (compare_fits.py).
#SBATCH --account=co_moilab --qos=moilab_htc4_normal --partition=savio4_htc --exclude=n4256.savio4
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=24G --time=06:00:00 --array=0-7 --output=logs/verify_%A_%a.out
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/burden
R="/global/home/users/tbellg/miniforge3/envs/r_env/bin/Rscript fit.R"
case $SLURM_ARRAY_TASK_ID in
  0) $R table=model1 ;;
  1) $R table=model2 ;;
  2) $R table=model3 ;;
  3) $R table=model1 subset=longread out=model1_longread ;;
  4) $R table=model1 trim=sv_CDS:hi:10 out=model1_trim_CDS_hi10 ;;
  5) $R table=model1_freq ;;
  6) /global/home/users/tbellg/miniforge3/envs/basic/bin/python build_tables.py thin model1 1243 1 && $R table=model1_thin1243_s1 ;;
  7) $R table=model1 perm=17 ;;
esac
