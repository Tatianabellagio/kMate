#!/bin/bash
#SBATCH --job-name=gir_diag_p231_full
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --time=1:30:00
#SBATCH --output=benchmarks/accuracy_vs_competitors/logs/%x_%j.out
#SBATCH --error=benchmarks/accuracy_vs_competitors/logs/%x_%j.out
set -uo pipefail
# giraffe_diag_p231.sbatch (200k-pair subset) mapped fast with 0 watchdog reads on
# BOTH default and bounded params -- inconsistent with the earlier 12-concurrent-job
# run where this exact pool (cov10 N=2) never finished giraffe in 6h. Two confounds
# vs that run: (1) subset only, (2) no concurrent Lustre I/O from other vg jobs.
# This test removes confound (1): FULL read file, still a lone job (no concurrency),
# default params (rescue-off only, matching the failed run's config). If this also
# finishes fast, the pathology was filesystem contention from 12 simultaneous jobs
# reading the same shared graph index off Lustre, not graph density -- and the fix
# is node-local index staging / throttled concurrency, not a MAF-filtered graph.
cd /global/scratch/users/tbellg/kmate 2>/dev/null || cd /global/scratch/projects/fc_moilab/tbellg/kmate
T=${SLURM_CPUS_PER_TASK:-32}
source ~/miniforge3/etc/profile.d/conda.sh; conda activate vg
IDXDIR=benchmarks/accuracy_vs_competitors/work/autoidx_p231_snp_Chr1
P=$IDXDIR/graph
POOL=cov10_n2_g0_s42_hotspots_p231_chr1
SRC=benchmarks/p231/sims/$POOL/reads
OUT=${TMPDIR:-/tmp}/gdiag_full.gaf
ERR=benchmarks/accuracy_vs_competitors/logs/gdiag_full_watchdog.err
echo "[$(date)] host=$(hostname) T=$T pool=$POOL pairs=$(( $(wc -l < $SRC/r1.fq) / 4 ))"
/usr/bin/time -v vg giraffe -Z $P.giraffe.gbz -d $P.dist -m $P.shortread.withzip.min \
  -z $P.shortread.zipcodes --rescue-attempts 0 \
  -f $SRC/r1.fq -f $SRC/r2.fq -t $T -p --output-format GAF > $OUT 2> $ERR
rc=$?
echo "[$(date)] rc=$rc"
grep -E "Mapping speed|Mapped .* reads|Elapsed \(wall|Maximum resident" $ERR
echo "[$(date)] mapped_records=$(wc -l < $OUT)"
echo "[$(date)] watchdog(>10s) reads: $(grep -c 'has been checked in for' $ERR)"
echo "[$(date)] DONE"
