#!/bin/bash
# odgi rendering of the CRK region graph (crk_anchored.gfa, from region_gfa_anchored.py), for comparison with our
# own tube map (sv_tubemap_events.png). Paths are renamed <group>_<name> by group_paths.py (event groups of
# sv_tubemap_events_haplotypes.csv) so odgi viz colours them by group (-s _) and draws them in group order (-p).
# Env odgi (mamba). Writes graph_tools/crk_odgi_*.png.
set -euo pipefail
cd "$(dirname "$0")"
O=~/miniforge3/envs/odgi/bin/odgi
PY=~/miniforge3/envs/kmate/bin/python
T=${SLURM_CPUS_PER_TASK:-4}
$PY group_paths.py                                            # crk_grouped.gfa + crk_path_order.txt
$O build -g crk_grouped.gfa -o crk_grouped.og -O -t $T
$O sort -i crk_grouped.og -o crk_grouped.sorted.og -p Ygs -O -t $T
$O stats -i crk_grouped.sorted.og -S
# 1D: one row per assembly, x = graph position (sorted pangenome order), colour = haplotype group
$O viz -i crk_grouped.sorted.og -o crk_odgi_viz_groups.png -x 2000 -y 800 -s _ -p crk_path_order.txt -t $T
# same, white where a path skips a node (deletion relative to the sorted order), dark where it is present
$O viz -i crk_grouped.sorted.og -o crk_odgi_viz_coverage.png -x 2000 -y 800 -m -p crk_path_order.txt -t $T
# 2D layout (the graph as a drawing; bubbles = insertions / deletions)
$O layout -i crk_grouped.sorted.og -o crk_grouped.lay -t $T
$O draw -i crk_grouped.sorted.og -c crk_grouped.lay -p crk_odgi_draw.png -H 700
ls -la crk_odgi_*.png
