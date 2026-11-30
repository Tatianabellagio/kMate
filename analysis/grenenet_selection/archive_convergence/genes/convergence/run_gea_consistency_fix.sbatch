#!/bin/bash
#SBATCH --job-name=gea_consist
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --time=6:00:00
#SBATCH --requeue
#SBATCH --array=0-4
#SBATCH --output=/global/scratch/projects/fc_moilab/tbellg/kmate/logs/gea_consist_%A_%a.out
#SBATCH --error=/global/scratch/projects/fc_moilab/tbellg/kmate/logs/gea_consist_%A_%a.out
# 2026-10-02 consistency pass on the GEA re-run (MAF 0.05 + founder call rate 0.50; SV/non-SNP on truvari events).
# Rebuilds every downstream table that was older than the final tile_cr50 (the small-indel tile was rewritten
# 2026-10-01 08:44) or that read the stale default event set / a coordinate-key join:
#   0  event_direction.py -> event_summary.py -> event_direction_burden_defs.py     (event_gea/cr50, tiling blocks)
#   1  gea_region_by_axis.py tier_1kb                                               (joined on `unit`)
#   2  gea_direction.py -> gea_direction_by_record.py                               (read gea_hit_landscape.csv.gz, 10-01 14:43)
#   3  class_signal_counts.py                                                       (class_signal_{counts,cells,blocks}.csv)
#   4  raw_block_significance.py --model lfmm on tile_cr50                          (lambda table)
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
CV=genes/convergence
MX=r2_gea_nonsnp/phase1_replication/multiaxis
case $SLURM_ARRAY_TASK_ID in
  0) $PY -u $CV/event_gea/event_direction.py
     $PY -u $CV/event_gea/event_summary.py
     $PY -u $CV/event_gea/event_direction_burden_defs.py ;;
  1) $PY -u $CV/gea_region_by_axis.py tier_1kb ;;
  2) $PY -u $CV/gea_direction.py
     $PY -u $CV/gea_direction_by_record.py ;;
  3) $PY -u $CV/class_signal_counts.py ;;
  4) $PY -u $MX/raw_block_significance.py --model lfmm \
          --indir /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r2_gea_nonsnp/phase1_replication/results/multiaxis/tile_cr50 \
          --axes bio1 bio2 bio3 bio4 bio5 bio6 bio7 bio8 bio9 bio10 bio11 bio12 bio13 bio14 \
                 bio15 bio16 bio17 bio18 bio19 pc1 pc2 pc3 ;;
esac
echo "== ALLDONE_GEA_CONSIST $SLURM_ARRAY_TASK_ID =="
