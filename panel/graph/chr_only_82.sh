#!/bin/bash
# RECONSTRUCTED 2026-10-23 -- no script survives for this step. The 82 1001G+ (Exposito-Alonso collaboration) assemblies'
# chromosome-only FASTAs, 20260209_Exposito-Alonso/chr_only/<id>.chr.fa (mtimes 2026-03-17 15:32, made on the Carnegie
# cluster), are byte-identical to the output of the command below: check_chr_only.sh re-runs it for all 82 and compares
# md5s (check_chr_only_result.txt). It is the same command extract_chr_only_pang69.sh used for the 53
# pang_69 assemblies and setup_pang_1001gplus.sh step 1 used for TAIR10.
# Usage: bash chr_only_82.sh [outdir]      env: kmate (samtools)
set -euo pipefail
SAMTOOLS=/global/home/users/tbellg/miniforge3/envs/kmate/bin/samtools
SRC=/global/scratch/users/tbellg/pang/pang_1001gplus/20260209_Exposito-Alonso/01_assemblies
DST=${1:-/global/scratch/users/tbellg/pang/pang_1001gplus/20260209_Exposito-Alonso/chr_only}
mkdir -p "$DST"
for fa in "$SRC"/*.scaffolds_contigs.fa.gz; do
    id=$(basename "$fa" .scaffolds_contigs.fa.gz)
    $SAMTOOLS faidx "$fa" Chr1 Chr2 Chr3 Chr4 Chr5 > "$DST/$id.chr.fa"
    $SAMTOOLS faidx "$DST/$id.chr.fa"
done
