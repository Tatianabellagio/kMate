#!/bin/bash
# Defense ch. 3, positive selection SV vs SNP: top_snp_sv_tagging_null.py (idea 1) and sv_finemap_share.py (idea 2).
# Outputs in results_<panel>/sv_vs_snp_positive/.
#SBATCH --job-name=sv_vs_snp_pos
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=4 --mem=48G
#SBATCH --time=06:00:00
#SBATCH --output=logs/sv_vs_snp_pos_%j.out
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes/convergence
export KMATE_PANEL=arch3v2
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
$PY sv_finemap_share.py
$PY top_snp_sv_tagging_null.py
