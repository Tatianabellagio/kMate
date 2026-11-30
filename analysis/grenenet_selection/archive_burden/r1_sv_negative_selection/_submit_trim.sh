#!/bin/bash
# Tail trimming: drop founders from the TAIL of a burden distribution instead of at random.
# The burdens are right-skewed (skew +1.3 for UTR, promoter and intergenic; kurtosis +5.5 for TE), so a
# few very high-load founders sit far from the rest and carry large leverage in a linear term. The random
# jackknife asks "does any 10% of founders carry this"; this asks "does the TAIL carry this", which is
# the sharper question when the distribution has one.
#   arms  0-4   trim on TOTAL LOAD: top 10, bottom 10, both 10, top 5, both 5 percent
#   arms  5-8   trim on the context's OWN burden, top 10% -- the direct leverage test for CDS, TE,
#               intergenic and UTR
# Every arm is run in both parameterisations: share (sum-to-zero placement) and the six-burden fit.
#SBATCH --job-name=trim
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=16G
#SBATCH --time=05:00:00
#SBATCH --array=0-17
#SBATCH --output=logs/trim_%A_%a.out
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
i=$((SLURM_ARRAY_TASK_ID % 9)); arm=$((SLURM_ARRAY_TASK_ID / 9))
case $i in
  0) export TRIM_BY=load       TRIM_SIDE=hi   TRIM_PCT=10 ;;
  1) export TRIM_BY=load       TRIM_SIDE=lo   TRIM_PCT=10 ;;
  2) export TRIM_BY=load       TRIM_SIDE=both TRIM_PCT=10 ;;
  3) export TRIM_BY=load       TRIM_SIDE=hi   TRIM_PCT=5  ;;
  4) export TRIM_BY=load       TRIM_SIDE=both TRIM_PCT=5  ;;
  5) export TRIM_BY=CDS        TRIM_SIDE=hi   TRIM_PCT=10 ;;
  6) export TRIM_BY=TE         TRIM_SIDE=hi   TRIM_PCT=10 ;;
  7) export TRIM_BY=intergenic TRIM_SIDE=hi   TRIM_PCT=10 ;;
  8) export TRIM_BY=UTR        TRIM_SIDE=hi   TRIM_PCT=10 ;;
esac
[ "$arm" = "0" ] && export PARAM=share PARAM_DROP=intergenic
export POOL_SET=all6 INTER_SET=all BURDEN_ORIGIN=all ONESTAGE_DIR=onestage_all
export FINAL_OUT=final_models_pooled_all BURDEN_MODE=rate CRTAG="" TASK=1
export EXTRA_FIXED="obio1c + obio1c:bio1c" EXTRA_RE="(0 + obio1c | garden)" RE_DROP=fid
/global/home/users/tbellg/miniforge3/envs/r_env/bin/Rscript _sv_burden_pooled_models.R
