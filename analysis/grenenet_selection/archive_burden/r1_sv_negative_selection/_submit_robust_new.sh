#!/bin/bash
# The robustness battery that was run for the coding-SV claim, applied to the effects that are new:
# the TE and intergenic placement terms, and the UTR x temperature interaction.
#   arms 0-1   sequencing technology: fit on the cactus panel only, then the short-read panel only
#   arms 2-7   SV frequency and SV size strata, splitting TE / intergenic / UTR into bins
#   arms 8+    delete-10%-of-founders jackknife (the interaction cannot be jackknifed analytically)
#SBATCH --job-name=robust_new
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=16G
#SBATCH --time=05:00:00
#SBATCH --array=0-107
#SBATCH --output=logs/robust_new_%A_%a.out
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export POOL_SET=all6 INTER_SET=all BURDEN_ORIGIN=all ONESTAGE_DIR=onestage_all
export FINAL_OUT=final_models_pooled_all BURDEN_MODE=${BURDEN_MODE:-rate} CRTAG=${CRTAG:-} TASK=1
export EXTRA_FIXED="obio1c + obio1c:bio1c" EXTRA_RE="(0 + obio1c | garden)" RE_DROP=fid
i=$SLURM_ARRAY_TASK_ID
if   [ "$i" -eq 0 ]; then export PARAM=share PARAM_DROP=intergenic SUBSET=cactus
elif [ "$i" -eq 1 ]; then export PARAM=share PARAM_DROP=intergenic SUBSET=shortread
elif [ "$i" -lt 8 ]; then
  # strata run in the six-burden parameterisation: STRATIFY splits ONE context into bins, which the
  # share coding cannot express (the bins would no longer sum to the composition)
  j=$(( i - 2 ))
  CTXS=(TE intergenic UTR); C=${CTXS[$(( j % 3 ))]}
  export STRATIFY_CTX=$C
  if [ $(( j / 3 )) -eq 0 ]; then
    export BURDEN_STRATIFY=freq FREQ_BINS="rare,common"
  else
    export BURDEN_STRATIFY=size FREQ_BINS="small,medium,large"
  fi
else
  export PARAM=share PARAM_DROP=intergenic FOUNDER_FRAC=0.10 FOUNDER_SEED=$(( i - 7 ))
fi
/global/home/users/tbellg/miniforge3/envs/r_env/bin/Rscript _sv_burden_pooled_models.R
