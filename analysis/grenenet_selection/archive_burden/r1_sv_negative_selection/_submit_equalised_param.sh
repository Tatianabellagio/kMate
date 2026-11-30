#!/bin/bash
# The equalised-counts test, run on the LOAD + PLACEMENT parameterisation.
# The enrichment effects are differences between contexts, so they are the terms most exposed to the
# contexts being measured on different numbers of events (UTR 1,234 .. promoter 5,181): a context built
# from fewer events is a noisier measure of the same founder property, which attenuates it relative to
# its better-measured neighbours and therefore shifts every contrast that involves it. Each replicate
# thins every context to ~1,200 events with the same seed as `_submit_equalised.sh`, so the draws are
# the identical event sets -- only the parameterisation differs.
#SBATCH --job-name=eq_param
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=64G
#SBATCH --time=06:00:00
#SBATCH --array=1-24
#SBATCH --output=logs/eq_param_%A_%a.out
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
S=$SLURM_ARRAY_TASK_ID
# COUNT=minor (sbatch --export=ALL,COUNT=minor): minor-allele burdens, tagged _minor
export COUNT=${COUNT:-nonref}; MT=""; [ "$COUNT" = "minor" ] && MT=_minor
export SUBSAMPLE_N=1200 SUBSAMPLE_SEED=$S SV_UNIT=event
echo "[$(date)] replicate $S: build equalised burdens"
/global/home/users/tbellg/miniforge3/envs/kmate/bin/python _sv_burden_build.py
export POOL_SET=all6 INTER_SET=all BURDEN_ORIGIN=all ONESTAGE_DIR=onestage_all
export FINAL_OUT=final_models_pooled_all BURDEN_MODE=${BURDEN_MODE:-rate} CRTAG=_sub1200s${S}${MT}
export EXTRA_FIXED="obio1c + obio1c:bio1c" EXTRA_RE="(0 + obio1c | garden)" RE_DROP=fid TASK=1
export PARAM=basis PARAM_DROP=intergenic
echo "[$(date)] replicate $S: fit PARAM=$PARAM"
/global/home/users/tbellg/miniforge3/envs/r_env/bin/Rscript _sv_burden_pooled_models.R
# the per-replicate burden table is large and reproducible from the seed; keep only the fits
rm -f results/sv_adaptive/founder_burden_event_sub1200s${S}${MT}.csv
rm -f results/sv_adaptive/founder_kinship_event_sub1200s${S}${MT}.npy
echo "[$(date)] replicate $S DONE"
