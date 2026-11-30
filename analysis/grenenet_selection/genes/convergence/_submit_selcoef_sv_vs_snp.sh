#!/bin/bash
# selcoef_sv_vs_snp.py: split-half selection coefficients, SNP vs short indel vs SV (defense ch. 3).
#SBATCH --job-name=selcoef_sv_snp
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=4 --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=logs/selcoef_sv_snp_%j.out
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes/convergence
export KMATE_PANEL=arch3v2
/global/home/users/tbellg/miniforge3/envs/kmate/bin/python selcoef_sv_vs_snp.py
