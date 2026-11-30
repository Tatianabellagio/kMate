#!/bin/bash
#SBATCH --job-name=gn_by_group
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=3:00:00
#SBATCH --output=_grenenet_by_group.log
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/panel_qc/pangenie_accuracy
/global/home/users/tbellg/miniforge3/envs/kmate/bin/python grenenet_concordance_by_group.py "$@"   # no args = all groups
