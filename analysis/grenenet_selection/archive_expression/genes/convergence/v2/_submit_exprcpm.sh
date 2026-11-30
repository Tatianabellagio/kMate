#!/bin/bash
# Corrected expression layer (layer_expression_cpm.py) -> step4 rebuild into results/candidate_list_v2_events_cr50/rebuild_exprcpm/.
# The 2026-10-04 list in candidate_list_v2_events_cr50/ is left untouched.
set -euo pipefail
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
CONV=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes/convergence
LOG=/global/scratch/projects/fc_moilab/tbellg/kmate/logs/v2_exprcpm
OPT="--account=co_moilab --partition=savio4_htc --qos=moilab_htc4_normal --cpus-per-task=2"
j1=$(sbatch --parsable $OPT --mem=32G --time=2:00:00 --job-name=v2_exprcpm -o $LOG/layer_%j.out \
     --wrap "cd $CONV && $PY -u v2/layer_expression_cpm.py")
j2=$(sbatch --parsable $OPT --mem=16G --time=0:30:00 --job-name=v2_step4cpm -o $LOG/step4_%j.out --dependency=afterok:$j1 \
     --wrap "cd $CONV && V2_EXPR=v2_layer_expression_cpm.csv V2_OUT=$CONV/results/candidate_list_v2_events_cr50/rebuild_exprcpm $PY -u v2/step4_merge_evidence.py")
echo "layer $j1 -> step4 $j2"
