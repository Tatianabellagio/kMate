#!/bin/bash
# direct_selection_finemap.py prep -> susie_regions.R (SuSiE-RSS) -> summarize (defense ch. 3, linkage-corrected selection).
#SBATCH --job-name=direct_sel
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=4 --mem=48G
#SBATCH --time=08:00:00
#SBATCH --output=logs/direct_sel_%j.out
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes/convergence
export KMATE_PANEL=arch3v2
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
OUT=results_${KMATE_PANEL}/sv_vs_snp_positive/direct      # = lib.CONV_RESULTS/sv_vs_snp_positive/direct
$PY direct_selection_finemap.py prep
/global/home/users/tbellg/miniforge3/envs/r_env/bin/Rscript susie_regions.R "$OUT"
$PY direct_selection_finemap.py summarize
