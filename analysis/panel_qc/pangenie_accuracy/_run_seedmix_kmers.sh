#!/bin/bash
#SBATCH --job-name=seedmix_kmers
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=4:00:00
#SBATCH --output=logs/seedmix_kmers_%a.log
# Count the seed-mix identity query 31-mers (seedmix_identity_sites.py) in one seed-mix pool.
# usage: sbatch --array=1-8 _run_seedmix_kmers.sh   -> seedmix_identity/counts_SEEDMIX_S<n>.tsv
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/panel_qc/pangenie_accuracy
JF=/global/home/users/tbellg/miniforge3/envs/kmate/bin/jellyfish
MAN=/global/scratch/projects/fc_moilab/tbellg/kmate/data/seedmix_manifest_arch3.tsv
LINE=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" $MAN)
S=$(echo "$LINE" | cut -f1); R1=$(echo "$LINE" | cut -f2); R2=$(echo "$LINE" | cut -f3)
OUT=seedmix_identity/counts_${S}.tsv
[ -s $OUT ] && { echo "done already"; exit 0; }
TMP=seedmix_identity/tmp_${S}; mkdir -p $TMP
# --if: count only the query k-mers; -C: canonical (both strands)
$JF count -m 31 -C -s 2M -t ${SLURM_CPUS_PER_TASK} --if seedmix_identity/query_kmers.fa \
    -o $TMP/${S}.jf <(zcat $R1) <(zcat $R2)
$JF dump -c $TMP/${S}.jf > $OUT
rm -rf $TMP
echo "$S: $(wc -l < $OUT) query k-mers counted"
