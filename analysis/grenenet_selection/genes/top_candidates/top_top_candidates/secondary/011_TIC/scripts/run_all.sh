#!/bin/bash
# TIC: the top-top standard set (2026-10-13). Shared tools only read; this gene's evidence sheet is its own fork.
D=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes/top_candidates/top_top_candidates/secondary/011_TIC
C=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes/convergence
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
cd $C
echo "== manhattan";  $PY -u plot_axes_manhattan.py TIC
echo "== cargo";      $PY -u plot_sv_cargo.py TIC
echo "== atlas";      $PY -u atlas_expression.py $D
echo "== flowering";  $PY -u flowering_time_test.py $D
echo "== dubin";      $PY -u dubin_cold_expression.py $D
echo "== evidence";   cd $D && $PY -u evidence_TIC.py
