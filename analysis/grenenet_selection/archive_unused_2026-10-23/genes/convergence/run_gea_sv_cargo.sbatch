#!/bin/bash
#SBATCH --job-name=gea_cargo
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=1:00:00
#SBATCH --output=/global/scratch/projects/fc_moilab/tbellg/kmate/logs/gea_cargo_%j.out
#SBATCH --error=/global/scratch/projects/fc_moilab/tbellg/kmate/logs/gea_cargo_%j.out
# cargo layer of notebooks/gea_hit_landscape.ipynb -> results/gea_sv_unit_cargo.csv
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes/convergence
/global/home/users/tbellg/miniforge3/envs/kmate/bin/python -u gea_sv_cargo_data.py
