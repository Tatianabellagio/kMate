#!/bin/bash
# Inputs at the 0.30 call-rate floor, then the 66 LFMM tasks. Only submits: bash submit_cr30.sh; then sbatch run_report.sbatch
set -euo pipefail
cd "$(dirname "$0")"
GEA=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection
D=$PWD/results
mkdir -p "$D/logs"
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
R="--account=co_moilab --partition=savio4_htc --qos=savio_lowprio --chdir=$PWD --requeue"
a=$(sbatch --parsable $R --cpus-per-task=4 --mem=96G --time=2:00:00 --job-name=cm_cr30 --output="$D/logs/class_matrices_%j.out" \
  --wrap="$PY -u $GEA/r2_gea_nonsnp/phase1_replication/build_class_matrices.py --classes snp smallindel --gens 9 --min-call-rate 0.30 --out $D/class_matrices_cr30_arch3v2")
b=$(sbatch --parsable $R --cpus-per-task=4 --mem=64G --time=2:00:00 --job-name=ev_cr30 --output="$D/logs/event_matrix_%j.out" \
  --wrap="$PY -u $GEA/genes/convergence/event_gea/build_event_matrix.py --out $D/event_gea_cr30_arch3v2 --min-call-rate 0.30")
c=$(sbatch --parsable --dependency=afterok:$a:$b run_gea_cr30.sbatch)
echo "class matrices $a, event matrix $b, LFMM array $c"
