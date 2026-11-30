#!/bin/bash
#SBATCH --job-name=gir_diag_p231_conc
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=1:30:00
#SBATCH --array=1-6
#SBATCH --output=benchmarks/accuracy_vs_competitors/logs/%x_%A_%a.out
#SBATCH --error=benchmarks/accuracy_vs_competitors/logs/%x_%A_%a.out
set -uo pipefail
# Isolate concurrency as the remaining confound: lone jobs at T=32 and T=8 both
# mapped the FULL cov10 N=2 file cleanly (14s / 1:05, 0 watchdog reads each). The
# only variable left that matches the original failed run (12 simultaneous
# run_vg_only.sbatch jobs, all reading the same graph.giraffe.gbz/dist/min/zip off
# shared Lustre) is concurrency itself. This submits 6 IDENTICAL copies of the same
# T=8 full-file mapping simultaneously (same graph, same pool, same config) to see
# if watchdog storms reappear only when they contend for the same files at once.
cd /global/scratch/projects/fc_moilab/tbellg/kmate
T=${SLURM_CPUS_PER_TASK:-8}
ID=${SLURM_ARRAY_TASK_ID:-0}
source ~/miniforge3/etc/profile.d/conda.sh; conda activate vg
IDXDIR=benchmarks/accuracy_vs_competitors/work/autoidx_p231_snp_Chr1
POOL=cov10_n2_g0_s42_hotspots_p231_chr1
SRC=benchmarks/p231/sims/$POOL/reads
OUT=${TMPDIR:-/tmp}/gdiag_conc_${ID}.gaf
ERR=benchmarks/accuracy_vs_competitors/logs/gdiag_conc_${ID}_watchdog.err
# VALIDATION of the fix: stage index NODE-LOCAL (same as run_vg.sh now does). This
# same 6-way concurrent test with the index read straight off shared scratch had
# ALL 6 tasks time out at 90min (lone job = 1:05). If staging fixes the contention,
# all 6 should now finish in ~1-2min.
STAGE=${TMPDIR:-/tmp}/vggraph.$$; mkdir -p "$STAGE"; trap 'rm -rf "$STAGE"' EXIT
echo "[$(date)] task=$ID host=$(hostname) T=$T pool=$POOL — staging index node-local -> $STAGE"
cp "$IDXDIR"/graph.giraffe.gbz "$IDXDIR"/graph.dist "$IDXDIR"/graph.shortread.withzip.min "$IDXDIR"/graph.shortread.zipcodes "$STAGE/"
P=$STAGE/graph
/usr/bin/time -v vg giraffe -Z $P.giraffe.gbz -d $P.dist -m $P.shortread.withzip.min \
  -z $P.shortread.zipcodes --rescue-attempts 0 \
  -f $SRC/r1.fq -f $SRC/r2.fq -t $T -p --output-format GAF > $OUT 2> $ERR
rc=$?
echo "[$(date)] task=$ID rc=$rc"
grep -E "Mapping speed|Mapped .* reads|Elapsed \(wall|Maximum resident" $ERR
echo "[$(date)] task=$ID mapped_records=$(wc -l < $OUT)"
echo "[$(date)] task=$ID watchdog(>10s) reads: $(grep -c 'has been checked in for' $ERR)"
echo "[$(date)] task=$ID DONE"
