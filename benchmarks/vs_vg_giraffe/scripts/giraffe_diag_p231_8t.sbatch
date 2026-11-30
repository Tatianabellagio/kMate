#!/bin/bash
#SBATCH --job-name=gir_diag_p231_8t
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=1:30:00
#SBATCH --output=benchmarks/accuracy_vs_competitors/logs/%x_%j.out
#SBATCH --error=benchmarks/accuracy_vs_competitors/logs/%x_%j.out
set -uo pipefail
# Isolate thread-count as a confound: giraffe_diag_p231_full.sbatch mapped the FULL
# cov10 N=2 file in 14s with 0 watchdog reads at T=32 (this job's allocation), but
# the actual failed production run used run_vg_only.sbatch's --cpus-per-task=8 (4x
# fewer threads). Same graph, same full read file, still a lone job (no concurrency)
# -- only T changes, to see if watchdog storms reappear at the production thread count.
cd /global/scratch/users/tbellg/kmate 2>/dev/null || cd /global/scratch/projects/fc_moilab/tbellg/kmate
T=${SLURM_CPUS_PER_TASK:-8}
source ~/miniforge3/etc/profile.d/conda.sh; conda activate vg
IDXDIR=benchmarks/accuracy_vs_competitors/work/autoidx_p231_snp_Chr1
P=$IDXDIR/graph
POOL=cov10_n2_g0_s42_hotspots_p231_chr1
SRC=benchmarks/p231/sims/$POOL/reads
OUT=${TMPDIR:-/tmp}/gdiag_8t.gaf
ERR=benchmarks/accuracy_vs_competitors/logs/gdiag_8t_watchdog.err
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
