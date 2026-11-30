#!/bin/bash
# vg giraffe arm on the PRODUCTION p231 panel, seed 42, N in {2,5,20,50,150,231}
# at cov 10x + 50x -- the apples-to-apples vg-vs-kMate comparison on p231.
# Reuses run_vg_only.sbatch (-> run_vg.sh PANEL=p231, which selects the autoindex
# graph built by build_giraffe_graph_p231.sbatch). Idempotent: skips pools whose
# vg AF output already exists.
#
# Dependencies:
#   - ALL vg jobs wait on the graph-build job (arg 1).
#   - cov10 reads already exist (fair-grid sims) -> graph dep only.
#   - cov50 reads for N!=50 are being generated -> also wait on that N's sim job
#     (hardcoded from submit_poolsize_depth_cov50_s42.sh); N=50 cov50 reads exist.
set -euo pipefail
cd "$(dirname "$0")/../../.."   # -> repo root
GRAPH_JOB=${1:?usage: submit_vg_p231_s42.sh <graph_build_jobid>}
SEED=42
POOL_SIZES=(2 5 20 50 150 231)
SUB=benchmarks/accuracy_vs_competitors/scripts/run_vg_only.sbatch

# N -> cov50 sim jobid (from submit_poolsize_depth_cov50_s42.sh); N=50 reads pre-exist
declare -A COV50_SIM=( [2]=35751418 [5]=35751420 [20]=35751422 [150]=35751424 [231]=35751426 )

submit_one() {
    local n=$1 cov=$2 dep=$3
    local pool="cov${cov}_n${n}_g0_s${SEED}_hotspots_p231_chr1"
    local out="benchmarks/accuracy_vs_competitors/results/vg_${pool}_snp_frequency.txt"
    if [ -s "$out" ]; then echo "  [skip] $pool already done"; return; fi
    local jid
    jid=$(sbatch --parsable --dependency=afterok:${dep} "$SUB" "$pool" p231)
    echo "  $pool -> vg=$jid (dep=$dep)"
}

for n in "${POOL_SIZES[@]}"; do
    # cov10: reads exist, graph dep only
    submit_one "$n" 10 "$GRAPH_JOB"
    # cov50: N=50 reads exist; others wait on their sim job too
    if [ "$n" = "50" ]; then
        submit_one "$n" 50 "$GRAPH_JOB"
    else
        submit_one "$n" 50 "${GRAPH_JOB}:${COV50_SIM[$n]}"
    fi
done
