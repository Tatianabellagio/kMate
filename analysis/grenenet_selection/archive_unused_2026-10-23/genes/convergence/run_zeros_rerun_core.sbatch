#!/bin/bash
#SBATCH --job-name=zeros_core
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=4:00:00
#SBATCH --output=/global/scratch/projects/fc_moilab/tbellg/kmate/logs/zeros_core_%j.out
# Re-run after the 2026-10-13 rule change (0 CPM = real non-expression, kept everywhere):
# carrier_expression_test.csv (all variants + lineage control) and the cis-eQTL scan (raw CPM, not d_log2_batch).
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes/convergence
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
cp -n results/carrier_expression_test.csv results/carrier_expression_test.before_2026-10-13_rerun.csv
echo "=== carrier_expression_test"; $PY -u carrier_expression_test.py
echo "=== run_eqtl_cis"; $PY -u run_eqtl_cis.py
