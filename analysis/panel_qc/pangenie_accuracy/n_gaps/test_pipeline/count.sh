#!/bin/bash
set -euo pipefail
cd /global/scratch/users/tbellg/claude_scratch/flc_te
S=$(sed -n "${SLURM_ARRAY_TASK_ID}p" founders_check.tsv | cut -f1)
P=/global/scratch/projects/fc_moilab/tbellg/kmate/panel/pangenie_genotyping/data
shopt -s nullglob; F=($P/preprocessed/${S}_1.dedup.fq.gz $P/preprocessed/${S}_2.dedup.fq.gz $P/preprocessed/${S}.dedup.fq.gz $P/loo_preprocessed/${S}_1P_dedup.fq.gz $P/loo_preprocessed/${S}_2P_dedup.fq.gz $P/loo_preprocessed/${S}_dedup.fq.gz); [ ${#F[@]} -gt 0 ] || { echo "no reads for $S"; exit 1; }
zcat "${F[@]}" | awk 'NR%4==2' | grep -F -f all_kmers.txt > hits_$S.txt || true
echo "$S $(zcat "${F[@]}" | awk 'NR%4==2' | wc -l) reads"
