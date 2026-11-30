#!/usr/bin/env bash
# Build every source table of the shared-Drive allele-frequency export (push_af_matrices_to_drive.sh,
# documented in DRIVE_AF_README.md) for the panel in KMATE_PANEL (lib default arch3v2), as Slurm jobs
# with dependencies. Outputs land in the panel-suffixed dirs lib defines:
#   common/results/gen_matrices{lib.VSUF}/                              raw layer (data-raw/gen_matrices)
#   r2_gea_nonsnp/phase1_replication/results/class_matrices_cr50_gen0123{lib.VSUF}/  filtered layer, gen0-3 (data/class_matrices)
# The raw SEEDMIX TSVs (data-raw/seedmix) are the kMate run's own output (lib.SEEDMIX), nothing to build.
# Inputs: lib.AF_STORE and lib.POOL_MATRICES (common/build_af_store.py, common/build_pool_matrix.py).
#
#   1  gen_mat      build_gen_matrices.py, 9-task array (gen 1-3 x snp/nonsnp/smallindel)
#   2  gen_mat_sv   build_gen_matrix_sv.py (sv = nonsnp columns with |dlen| > 50)          after 1
#   3  classmat123  build_class_matrices.py --gens 1 2 3 (MAF >= 0.05, call rate >= 50%)
#   4  classmat0    build_class_matrices_seedmix.py (gen0 = the 8 SEEDMIX reps, same filters)
#   5  n_called     append_n_called_to_indexes.py (column indexes + records.csv)          after 2,3,4
#
# Usage (from anywhere; submits and exits):  bash analysis/grenenet_selection/_submit_drive_af_export.sh
set -euo pipefail
PROJ=/global/scratch/projects/fc_moilab/tbellg/kmate
G=$PROJ/analysis/grenenet_selection
PR=$G/r2_gea_nonsnp/phase1_replication
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
export KMATE_PANEL=${KMATE_PANEL:-arch3v2}; S=""; [ "$KMATE_PANEL" = arch3 ] || S="_$KMATE_PANEL"   # lib.VSUF
SB=(--parsable --account=co_moilab --partition=savio4_htc --qos=savio_lowprio --requeue)
must() { [ -n "$1" ] || { echo "submit failed: $2" >&2; exit 1; }; echo "$2 -> $1"; }

j1=$(sbatch "${SB[@]}" --array=1-9 "$G/common/build_gen_matrices_array.sh"); must "$j1" gen_mat
j2=$(sbatch "${SB[@]}" --dependency=afterok:$j1 --job-name=gen_mat_sv --cpus-per-task=2 --mem=16G --time=2:00:00 \
       --output=$PROJ/logs/gen_mat_sv_%j.out --wrap "set -e; cd $PROJ; $PY -u $G/common/build_gen_matrix_sv.py")
must "$j2" gen_mat_sv
j3=$(sbatch "${SB[@]}" "$PR/rebuild_class_matrices_gen123.sbatch"); must "$j3" classmat123
j4=$(sbatch "${SB[@]}" "$PR/build_class_matrices_seedmix.sbatch"); must "$j4" classmat0
j5=$(sbatch "${SB[@]}" --dependency=afterok:$j2:$j3:$j4 --job-name=n_called --cpus-per-task=2 --mem=16G --time=1:00:00 \
       --output=$PROJ/logs/append_n_called_%j.out --wrap "set -e; cd $PROJ; $PY -u $G/common/append_n_called_to_indexes.py --classdir $PR/results/class_matrices_cr50_gen0123$S")
must "$j5" n_called
echo "last job: $j5"
