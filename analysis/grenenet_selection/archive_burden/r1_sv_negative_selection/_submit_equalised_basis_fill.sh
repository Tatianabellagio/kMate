#!/bin/bash
# Fill in the equalised-count replicates of the basis arm that did not finish in the first pass.
# Same seeds, so the thinned event sets are identical to every other equalised arm.
#SBATCH --job-name=eq_fill
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=64G
#SBATCH --time=06:00:00
#SBATCH --array=11,15,17,18,19,20,24
#SBATCH --output=logs/eq_fill_%A_%a.out
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
S=$SLURM_ARRAY_TASK_ID
export SUBSAMPLE_N=1200 SUBSAMPLE_SEED=$S SV_UNIT=event
/global/home/users/tbellg/miniforge3/envs/kmate/bin/python _sv_burden_build.py
export POOL_SET=all6 INTER_SET=all BURDEN_ORIGIN=all ONESTAGE_DIR=onestage_all
export FINAL_OUT=final_models_pooled_all BURDEN_MODE=rate CRTAG=_sub1200s${S}
export EXTRA_FIXED="obio1c + obio1c:bio1c" EXTRA_RE="(0 + obio1c | garden)" RE_DROP=fid TASK=1
export PARAM=basis PARAM_DROP=intergenic
/global/home/users/tbellg/miniforge3/envs/r_env/bin/Rscript _sv_burden_pooled_models.R
rm -f results/sv_adaptive/founder_burden_event_sub1200s${S}.csv
rm -f results/sv_adaptive/founder_kinship_event_sub1200s${S}.npy
