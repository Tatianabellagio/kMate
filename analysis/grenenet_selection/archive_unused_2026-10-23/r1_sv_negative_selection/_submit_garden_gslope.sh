#!/bin/bash
# Regenerate garden_sgslope_event.npz (GARDEN_STAT=gslope, the per-generation selection coefficient of Figure 2's lead
# analysis) with the current `_sv_garden_af.py`, so its rows line up with garden_af_event.npz again (same filters and
# subsample; Figure 2 asserts it).
#SBATCH --job-name=garden_gslope
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=96G
#SBATCH --time=06:00:00
#SBATCH --exclude=n0041.savio4
#SBATCH --output=logs/garden_gslope_%j.out
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
GARDEN_STAT=gslope /global/home/users/tbellg/miniforge3/envs/kmate/bin/python _sv_garden_af.py
echo "[$(date)] done"
