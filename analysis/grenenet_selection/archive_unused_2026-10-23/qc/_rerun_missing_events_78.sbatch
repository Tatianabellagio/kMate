#!/bin/bash
#SBATCH --job-name=miss78
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=savio_lowprio
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=2:00:00
#SBATCH --output=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/qc/_rerun_missing_events_78_%j.out
# Panel missingness on events with the 78 long-read founders (was cactus_80_ecotypes.txt), then rebuild its notebook.
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/qc
echo "host $(hostname)"
/global/home/users/tbellg/miniforge3/envs/kmate/bin/python -u _compute_panel_missing_events.py
/global/home/users/tbellg/miniforge3/envs/basic/bin/python -u _build_panel_missing_events_nb.py
echo DONE
