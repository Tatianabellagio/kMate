#!/bin/bash
#SBATCH --job-name=flc_rep
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=savio_lowprio
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=2:00:00
#SBATCH --requeue
#SBATCH --output=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes/flc_callrate/results/logs/report_%j.out
# FLC report on the finished 0.30 scan. Submit after run_gea_cr30.sbatch has ended.
set -euo pipefail
export KMATE_PANEL=arch3v2
/global/home/users/tbellg/miniforge3/envs/kmate/bin/python -u /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes/flc_callrate/flc_cr30_report.py
