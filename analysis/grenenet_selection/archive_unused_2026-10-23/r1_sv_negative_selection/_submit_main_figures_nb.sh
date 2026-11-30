#!/bin/bash
# Build + execute notebooks/sv_main_figures.ipynb (_build_sv_main_figures_nb.py).
#SBATCH --job-name=main_figures_nb
#SBATCH --account=co_moilab
#SBATCH --partition=savio3_htc
#SBATCH --qos=savio_lowprio
#SBATCH --requeue
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=logs/main_figures_nb_%j.out
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
/global/home/users/tbellg/miniforge3/envs/basic/bin/python _build_sv_main_figures_nb.py
echo "[$(date)] done"
