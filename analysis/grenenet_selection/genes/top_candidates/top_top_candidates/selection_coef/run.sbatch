#!/bin/bash
#SBATCH --job-name=selcoef
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=savio_lowprio
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=2:00:00
#SBATCH --requeue
#SBATCH --output=/global/scratch/projects/fc_moilab/tbellg/kmate/logs/selcoef_%j.out
#SBATCH --error=/global/scratch/projects/fc_moilab/tbellg/kmate/logs/selcoef_%j.out
# Selection coefficients (seed mix to each plot's final generation) of the showcase candidates + the CAM5 calibration check (run_selcoef.py).
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes/top_candidates/top_top_candidates/selection_coef
/global/home/users/tbellg/miniforge3/envs/kmate/bin/python run_selcoef.py
