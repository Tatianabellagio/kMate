#!/bin/bash
# snp_threshold_overlap.py: SNP vs indel/SV overlap as the threshold is relaxed (defense ch. 3).
#SBATCH --job-name=thr_overlap
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=4 --mem=48G
#SBATCH --time=06:00:00
#SBATCH --output=logs/thr_overlap_%j.out
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes/convergence
export KMATE_PANEL=arch3v2
/global/home/users/tbellg/miniforge3/envs/kmate/bin/python snp_threshold_overlap.py
