#!/bin/bash
#SBATCH --job-name=arch3_prep
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=2
#SBATCH --mem=40G
#SBATCH --time=2:00:00
#SBATCH --output=logs/prep_%a.log
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/panel_qc/pangenie_accuracy
/global/home/users/tbellg/miniforge3/envs/kmate/bin/python score_loo_arch3.py prepare $SLURM_ARRAY_TASK_ID
