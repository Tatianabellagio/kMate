#!/bin/bash
# Build + execute the panel-composition notebook and its paper figures (qc/_build_panel_stats_nb.py).
# The panel version is taken from the submitting environment:  KMATE_PANEL=arch3v2 sbatch qc/_build_panel_stats_nb.sbatch
# Needs the panel version's SV event layer first (r1_sv_negative_selection/results/sv_adaptive{_arch3v2}/:
# arch3_event_map.npz, sv_event_catalog.csv).
#SBATCH -A co_moilab
#SBATCH -p savio4_htc
#SBATCH --qos=savio_lowprio
#SBATCH -c 2
#SBATCH --mem=32G
#SBATCH -t 01:00:00
#SBATCH -J panel_nb
#SBATCH -o /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/logs/panel_nb_%j.log
set -euo pipefail
echo "host $(hostname)  KMATE_PANEL=${KMATE_PANEL:-arch3v2}"
export PATH=/global/home/users/tbellg/miniforge3/envs/basic/bin:$PATH
/global/home/users/tbellg/miniforge3/envs/basic/bin/python -u /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/qc/_build_panel_stats_nb.py
