#!/bin/bash
#SBATCH --job-name=AFP2
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=2:00:00
#SBATCH --output=/global/scratch/projects/fc_moilab/tbellg/kmate/logs/AFP2_%j.out
# AFP2 dossier: every per-candidate analysis the top_top folders have (shared scripts in genes/convergence, run on
# this gene), then this folder's own evidence sheet (evidence_AFP2.py).
#   sbatch run_AFP2.sbatch              everything
#   sbatch run_AFP2.sbatch evidence     only the evidence sheet
FOLDER=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes/top_candidates/top_top_candidates/297_AFP2
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes/convergence
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
PB=/global/home/users/tbellg/miniforge3/envs/basic/bin/python
if [ "${1:-}" != "evidence" ]; then
    for step in "$PY -u atlas_expression.py $FOLDER" "$PY -u dubin_cold_expression.py $FOLDER" "$PB -u drought_forest.py AFP2" \
                "$PY -u dapseq_binding.py query AFP2" "$PY -u flowering_time_test.py $FOLDER" "$PY -u plot_axes_manhattan.py AFP2"; do
        echo "=== $step"; $step || echo "!!! FAILED: $step"
    done
fi
echo "=== evidence sheet"; $PY -u $FOLDER/evidence_AFP2.py
