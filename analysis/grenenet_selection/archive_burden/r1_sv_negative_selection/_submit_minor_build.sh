#!/bin/bash
# Minor-allele burden tables for the reported model (all6), its strata and the cargo model: each variant's MINOR
# allele among its called founders is counted instead of the non-Col-0 allele (COUNT=minor; same events, same
# `called_`). Outputs tagged _minor; nothing non-minor is overwritten. Then `_submit_minor_refit.sh`.
#SBATCH --job-name=minor_build
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=96G
#SBATCH --time=08:00:00
#SBATCH --array=0-3
#SBATCH --exclude=n0041.savio4
#SBATCH --output=logs/minor_build_%A_%a.out
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
export COUNT=minor
case $SLURM_ARRAY_TASK_ID in
  0) echo "[all6 burdens]";  SV_UNIT=event $PY _sv_burden_build.py ;;
  1) echo "[freq strata]";   STRATUM=freq $PY _sv_burden_strata.py ;;
  2) echo "[size strata]";   STRATUM=size $PY _sv_burden_strata.py ;;
  3) echo "[cargo classes]"; $PY _sv_burden_cargo_build.py ;;
esac
echo "[$(date)] done"
