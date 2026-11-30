#!/bin/bash
# Does the DIFFERENT NUMBER OF EVENTS per context bias the coefficients?
# Contexts differ ~4x in count (UTR 1,234 .. promoter 5,181). A burden built from fewer events is a
# noisier measure of the same founder property, and classical measurement error attenuates that
# coefficient toward zero more than its better-measured neighbours'. If that is driving the pattern,
# equalising the counts should move the coefficients systematically.
# Each replicate thins every context to ~1,200 events (just under the smallest) and refits.
# SUPERSEDED 2026-10-16: the reported refits are exactly 1,243 events per location drawn without replacement through
# the class builder (`_sv_burden_cargo_thin.py SEED 1243 all6`, arm m1_thin of `_submit_resubmit.sh`), as model 2.
#SBATCH --job-name=equalised
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=64G
#SBATCH --time=06:00:00
#SBATCH --array=1-24
#SBATCH --output=logs/equalised_%A_%a.out
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
S=$SLURM_ARRAY_TASK_ID
# COUNT=minor (sbatch --export=ALL,COUNT=minor): minor-allele burdens, tagged _minor
export COUNT=${COUNT:-nonref}; MT=""; [ "$COUNT" = "minor" ] && MT=_minor
export SUBSAMPLE_N=1200 SUBSAMPLE_SEED=$S SV_UNIT=event
echo "[$(date)] replicate $S: build equalised burdens"
/global/home/users/tbellg/miniforge3/envs/kmate/bin/python _sv_burden_build.py
echo "[$(date)] replicate $S: fit"
export POOL_SET=all6 INTER_SET=all BURDEN_ORIGIN=all ONESTAGE_DIR=onestage_all
export FINAL_OUT=final_models_pooled_all BURDEN_MODE=${BURDEN_MODE:-rate} CRTAG=_sub1200s${S}${MT}   # BURDEN_MODE=count: count burdens
export EXTRA_FIXED="obio1c + obio1c:bio1c" EXTRA_RE="(0 + obio1c | garden)" RE_DROP=fid TASK=1
/global/home/users/tbellg/miniforge3/envs/r_env/bin/Rscript _sv_burden_pooled_models.R
# the per-replicate burden table is large and reproducible from the seed; keep only the fit
rm -f results/sv_adaptive/founder_burden_event_sub1200s${S}${MT}.csv
rm -f results/sv_adaptive/founder_kinship_event_sub1200s${S}${MT}.npy
echo "[$(date)] replicate $S DONE"
