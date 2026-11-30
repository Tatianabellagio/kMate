#!/bin/bash
#SBATCH --job-name=af_store
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=savio_lowprio
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=2:00:00
#SBATCH --requeue
#SBATCH --output=logs/af_store_%A_%a.out
#SBATCH --error=logs/af_store_%A_%a.err

# Collapse the 2,168 per-sample AF TSVs into the compact per-sample NPY store
# (uint16 4-decimal AF + uint8 n_called, split SNP / non-SNP; shared index once).
# One array task converts CHUNK consecutive samples; per-sample vectors are
# skipped if already present, so a requeued/preempted task resumes cleanly.
#
# Usage (run `init` ONCE first, then submit the array):
#   PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
#   $PY analysis/grenenet_selection/common/build_af_store.py init --out-dir analysis/grenenet_selection/common/results/af_store
#   N=$($PY -c "import json;print(json.load(open('analysis/grenenet_selection/common/results/af_store/meta.json'))['n_samples'])")
#   CHUNK=70; NT=$(( (N + CHUNK - 1) / CHUNK ))
#   sbatch --array=1-${NT}%32 --export=ALL,CHUNK=$CHUNK analysis/grenenet_selection/common/build_af_store_array.sh
# (OUT_DIR defaults to lib.AF_STORE of KMATE_PANEL.) arch3v2 panel: `export KMATE_PANEL=arch3v2` first (init then reads
#   common/rerun_arch3v2/evolved, lib.OUT) and use analysis/grenenet_selection/common/results/af_store_arch3v2
#   (= lib.AF_STORE) in place of .../af_store in the init and N= lines.

set -uo pipefail
cd /global/scratch/users/tbellg/kmate
mkdir -p logs
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python

case "${KMATE_PANEL-arch3}" in arch3|arch3v2) ;; *) echo "KMATE_PANEL must be arch3 or arch3v2, not $KMATE_PANEL"; exit 1;; esac
V=$([ "${KMATE_PANEL:-arch3v2}" = arch3 ] && echo "" || echo "_${KMATE_PANEL}")      # lib.VSUF
OUT_DIR=${OUT_DIR:-/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/common/results/af_store$V}   # = lib.AF_STORE
CHUNK=${CHUNK:-70}
START=$(( (SLURM_ARRAY_TASK_ID - 1) * CHUNK ))

echo "[$(date)] task=${SLURM_ARRAY_TASK_ID} start=${START} count=${CHUNK} out=${OUT_DIR} panel=${KMATE_PANEL:-arch3v2}"
$PY -u analysis/grenenet_selection/common/build_af_store.py convert \
    --out-dir "$OUT_DIR" --start "$START" --count "$CHUNK" || exit 1     # a failed convert must fail the task (afterok)
echo "[$(date)] task=${SLURM_ARRAY_TASK_ID} done"
