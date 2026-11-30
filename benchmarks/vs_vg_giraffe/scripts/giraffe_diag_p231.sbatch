#!/bin/bash
#SBATCH --job-name=gir_diag_p231
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --time=0:45:00
#SBATCH --output=benchmarks/accuracy_vs_competitors/logs/%x_%j.out
#SBATCH --error=benchmarks/accuracy_vs_competitors/logs/%x_%j.out
set -uo pipefail
# Decide FAST whether the p231 autoindex construct graph is pathological because
# of unbounded per-read search (fixable with --max-dp-cells/--hard-hit-cap/
# --max-extensions/--max-alignments, cf. giraffe_diag.sbatch "bounded" mode on
# the p80 unclipped cactus graph) rather than needing a graph rebuild (MAF
# filter). Uses the worst-case pool (cov10 N=2, which never finished giraffe in
# 6h with rescue off). 200k pairs only, both modes capped at 20 min so a fixed
# config finishes fast and a still-broken one gets killed without burning the budget.
cd /global/scratch/users/tbellg/kmate
source ~/miniforge3/etc/profile.d/conda.sh; conda activate vg
T=${SLURM_CPUS_PER_TASK:-32}
IDXDIR=benchmarks/accuracy_vs_competitors/work/autoidx_p231_snp_Chr1
P=$IDXDIR/graph
POOL=cov10_n2_g0_s42_hotspots_p231_chr1
SRC=benchmarks/p231/sims/$POOL/reads
LOC=${TMPDIR:-/tmp}/gdiag_p231
mkdir -p "$LOC"
echo "[$(date)] host=$(hostname) T=$T pool=$POOL"
head -n 800000 $SRC/r1.fq > $LOC/r1_200k.fq   # 200k pairs
head -n 800000 $SRC/r2.fq > $LOC/r2_200k.fq

run () {  # name  extra-args...
  local name=$1; shift
  echo; echo "===== [$name] ====="; echo "[$(date)] start: vg giraffe $*"
  /usr/bin/time -v timeout 1200 vg giraffe -Z $P.giraffe.gbz -d $P.dist \
      -m $P.shortread.withzip.min -z $P.shortread.zipcodes --rescue-attempts 0 \
      "$@" -f $LOC/r1_200k.fq -f $LOC/r2_200k.fq -t $T -p --output-format GAF \
      > $LOC/$name.gaf 2> $LOC/$name.err
  local rc=$?
  local wall=$(grep -oE "Elapsed \(wall clock\) time.*" $LOC/$name.err | grep -oE "[0-9:.]+$")
  echo "[$(date)] $name rc=$rc (124=timeout/killed-at-20min) wall=$wall"
  grep -E "Mapping speed|Mapped .* reads|Maximum resident" $LOC/$name.err
  echo "[$(date)] $name mapped_records=$(wc -l < $LOC/$name.gaf 2>/dev/null)"
  echo "[$(date)] $name watchdog(>10s) reads: $(grep -c 'has been checked in for' $LOC/$name.err)"
}

# A: default params (what timed out before, rescue-off only)
run A_default

# B: bounded search (candidate fix — caps DP cells / hit count / extensions / alignments per read)
run B_bounded --max-dp-cells 2000000 --hard-hit-cap 200 --max-extensions 400 --max-alignments 4

echo; echo "[$(date)] DONE"
