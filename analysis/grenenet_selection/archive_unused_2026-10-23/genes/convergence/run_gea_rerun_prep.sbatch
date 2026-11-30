#!/bin/bash
#SBATCH --job-name=gea_prep50
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=savio_lowprio
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --time=6:00:00
#SBATCH --requeue
#SBATCH --array=0-2
#SBATCH --output=/global/scratch/projects/fc_moilab/tbellg/kmate/logs/gea_prep50_%A_%a.out
#SBATCH --error=/global/scratch/projects/fc_moilab/tbellg/kmate/logs/gea_prep50_%A_%a.out
# Data behind the rebuilt GEA notebooks, on the 2026-09-30 re-run (MAF 0.05 + founder call
# rate 0.50; SV/non-SNP on truvari events). Inputs: results/multiaxis/tile_cr50.
#   0  class_signal_counts.py      -> class_signal_{counts,cells,blocks}.csv  (class_signal_gain)
#   1  raw_block_significance.py   -> raw_block_significance_lfmm_tile_cr50{,_union}.csv
#                                     (the GIF sensitivity section of class_signal_gain)
#   2  gea_hit_landscape_data.py   -> gea_hit_landscape.csv.gz             (gea_hit_landscape)
#      (annotate_gea_universe.py -> gea_universe_regions.csv.gz runs separately; it keys on
#       (chrom,pos,ref_len) only, so it is independent of the block rule and is not repeated)
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
MX=r2_gea_nonsnp/phase1_replication/multiaxis
CV=genes/convergence
case $SLURM_ARRAY_TASK_ID in
  0) $PY -u $CV/class_signal_counts.py ;;
  1) $PY -u $MX/raw_block_significance.py --model lfmm \
          --indir /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r2_gea_nonsnp/phase1_replication/results/multiaxis/tile_cr50 \
          --axes bio1 bio2 bio3 bio4 bio5 bio6 bio7 bio8 bio9 bio10 bio11 bio12 bio13 bio14 \
                 bio15 bio16 bio17 bio18 bio19 pc1 pc2 pc3 ;;
  2) $PY -u $CV/gea_hit_landscape_data.py ;;
esac
echo "== ALLDONE_GEA_PREP50 $SLURM_ARRAY_TASK_ID =="
