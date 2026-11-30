#!/bin/bash
#SBATCH --job-name=panel_vs_gn
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=72G
#SBATCH --time=3:00:00
#SBATCH --output=_panel_vs_grenenet.log
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/panel_qc/pangenie_accuracy
/global/home/users/tbellg/miniforge3/envs/kmate/bin/python panel_vs_grenenet.py
