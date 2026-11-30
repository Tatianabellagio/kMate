#!/bin/bash
# gea_common_threshold_conditional.py: common-bar Venn + conditional (SV|SNP, SNP|SV) refits (defense ch. 3).
#SBATCH --job-name=gea_joint
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=4 --mem=64G
#SBATCH --time=10:00:00
#SBATCH --output=logs/gea_joint_%j.out
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes/convergence
export KMATE_PANEL=arch3v2
/global/home/users/tbellg/miniforge3/envs/kmate/bin/python gea_common_threshold_conditional.py
