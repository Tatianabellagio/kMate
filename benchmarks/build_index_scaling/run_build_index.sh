#!/bin/bash
#SBATCH --job-name=bi_scale
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=savio_lowprio
#SBATCH --cpus-per-task=16
#SBATCH --mem=60G
#SBATCH --time=24:00:00
# Time `kmate build-index` on a simulated panel (simulate_panel.py), stage by stage.
# Env: SRC (a kMate src/ dir to import), PANEL (dir with ref.fa + panel.vcf.gz),
#      OUT (results dir), EXTRA (extra build-index flags, e.g. "--workers 16").
# Temporary files go on node-local disk, as the issue recommends.
set -uo pipefail
source ~/miniforge3/etc/profile.d/conda.sh && conda activate kmate
LOCAL=/local; [ -d /local ] && [ -w /local ] || LOCAL=/tmp
TMP=$(mktemp -d $LOCAL/bi_${SLURM_JOB_ID:-x}_XXXX)
trap 'rm -rf $TMP' EXIT
mkdir -p $OUT/index
echo "node $(hostname)  tmp $TMP ($(df -h $TMP | tail -1 | awk '{print $4}') free)  src $SRC  extra ${EXTRA:-}"
/usr/bin/time -v env PYTHONPATH=$SRC python -u -m kmate.build_index \
    --vcf $PANEL/panel.vcf.gz --ref $PANEL/ref.fa --out $OUT/index/panel \
    -k 31 --haploid --jellyfish-threads 16 --tmp-dir $TMP ${EXTRA:-} 2>&1 \
  | while IFS= read -r l; do echo "$(date '+%F %T') $l"; done > $OUT/build_index.log
echo "exit ${PIPESTATUS[0]}"
grep -E "stage|done|bubbles|Elapsed|Maximum resident|Exit status|Error|Traceback" $OUT/build_index.log
