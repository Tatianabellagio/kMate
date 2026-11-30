#!/bin/bash
# cargo_line.py -> results/cargo_evidence.csv (content / TE classification of each payload insertion's Truvari event).
#SBATCH --job-name=cargo_line
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=logs/cargo_line_%j.out
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes/convergence
/global/home/users/tbellg/miniforge3/envs/kmate/bin/python cargo_line.py
