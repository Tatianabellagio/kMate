#!/bin/bash
# Equalised-count refits of the cargo model (COUNT burdens, minor alleles): seeds 1-24, every content x location term
# thinned to the smallest term's 334 events (`_sv_burden_cargo_thin.py`), then the M2p REML fit (TASK=1) with the
# settings of the count cargo fit in `_submit_count_notebooks.sh`. Outputs in final_models_cargo/ tagged
# _cargo10_refid_count_intall_thin334s<seed>_minor. Free preemptible lane.
# Usage (from r1_sv_negative_selection): sbatch _submit_cargo_thin.sh
#SBATCH --job-name=cargo_thin
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=savio_lowprio
#SBATCH --requeue
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=24G
#SBATCH --time=04:00:00
#SBATCH --array=1-24
#SBATCH --output=logs/cargo_thin_%A_%a.out
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
S=$SLURM_ARRAY_TASK_ID; N=334
/global/home/users/tbellg/miniforge3/envs/basic/bin/python _sv_burden_cargo_thin.py $S $N
export BURDEN_ORIGIN=all ONESTAGE_DIR=onestage_all FINAL_OUT=final_models_cargo POOL_SET=cargo10 INTER_SET=all
export BURDEN_FILE=founder_burden_event_cargo_thin${N}s${S}_minor.csv CRTAG=_thin${N}s${S}_minor BURDEN_MODE=count
export EXTRA_FIXED="obio1c + obio1c:bio1c" EXTRA_RE="(0 + obio1c | garden)" RE_DROP=fid TASK=1
/global/home/users/tbellg/miniforge3/envs/r_env/bin/Rscript _sv_burden_pooled_models.R
rm -f results/sv_adaptive/founder_burden_event_cargo_thin${N}s${S}_minor.csv     # reproducible from the seed
