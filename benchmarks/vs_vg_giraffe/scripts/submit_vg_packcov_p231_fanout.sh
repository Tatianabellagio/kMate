#!/bin/bash
# Fan out the p231 vg-SV pack-coverage arm across the seed-42 g0 benchmark grid
# (cov10 + cov50 x N in {2,5,20,50,150,231}), matching the SNP arm's grid. Each pool
# is one run_vg_packcov_p231.sbatch job (map -> pack -> pack -d -N cap10 -> compute-af).
# Idempotent: skips pools whose vg-cov OUT already exists. Run from repo root.
set -eo pipefail
SC=benchmarks/accuracy_vs_competitors/scripts
RES=benchmarks/accuracy_vs_competitors/results
SEED=${1:-42}
COVS=${2:-"10 50"}
NS=${3:-"2 5 20 50 150 231"}
n_sub=0 n_skip=0
for cov in $COVS; do
  for n in $NS; do
    POOL=cov${cov}_n${n}_g0_s${SEED}_hotspots_p231_chr1
    OUT=$RES/vgpackcov_${POOL}_sv.tsv
    if [ -s "$OUT" ]; then echo "skip (have) $POOL"; n_skip=$((n_skip+1)); continue; fi
    if [ ! -s "benchmarks/p231/sims/$POOL/reads/r1.fq" ]; then
      echo "MISSING reads for $POOL -- skipping"; continue; fi
    jid=$(sbatch --parsable "$SC/run_vg_packcov_p231_gam.sbatch" "$POOL")
    echo "submitted $POOL -> job $jid"; n_sub=$((n_sub+1))
  done
done
echo "submitted=$n_sub skipped=$n_skip"