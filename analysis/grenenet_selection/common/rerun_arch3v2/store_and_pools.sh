#!/bin/bash
# arch3v2 kMate-derived inputs, after the kMate census (census_arch3v2.py) has passed. All with KMATE_PANEL=arch3v2, so
# every output lands in a *_arch3v2 folder (lib.AF_STORE, lib.POOL_MATRICES, lib.FITNESS_DIR).
#   1  build_af_store.py init                      -> common/results/af_store_arch3v2/ (index, samples, meta)
#   2  build_af_store_array.sh (convert, array)    -> af_store_arch3v2/af_*, nc_*
#   3  build_p0.py                                 -> af_store_arch3v2/p0_{snp,nonsnp}.npy
#   4  build_pool_matrix.py, nonsnp and snp, gens 1-3 -> common/results/pool_matrices_arch3v2/
#   5  assemble_lastgen.py, snp and nonsnp         -> pool_matrices_arch3v2/pool_gen9_*
#   6  r3_persite_gwas/ecotype_fitness.py          -> r3_persite_gwas/results/ecotype_fitness_arch3v2/ (needs kMate h only)
# Step 1 runs here, in this job; it submits 2-6 with dependencies. Submit after the census:
#   sbatch --dependency=afterok:<census job> analysis/grenenet_selection/common/rerun_arch3v2/store_and_pools.sh
#SBATCH --job-name=v2_store_init
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=2:00:00
#SBATCH --output=/global/scratch/projects/fc_moilab/tbellg/kmate/logs/kmate_arch3v2/store_and_pools_%j.out
set -euo pipefail
export KMATE_PANEL=arch3v2
K=/global/scratch/projects/fc_moilab/tbellg/kmate; G=$K/analysis/grenenet_selection; C=$G/common
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
STORE=$C/results/af_store_arch3v2; L=$K/logs/kmate_arch3v2
S="sbatch --parsable --account=co_moilab --partition=savio4_htc --qos=moilab_htc4_normal --export=ALL"
cd $K
if [ -s $STORE/meta.json ]; then echo "[$(date)] 1. init: $STORE/meta.json exists (resubmission), kept; convert resumes"
else echo "[$(date)] 1. init"; $PY -u $C/build_af_store.py init --out-dir $STORE; fi
N=$($PY -c "import json;print(json.load(open('$STORE/meta.json'))['n_samples'])")
[ "$N" = 2168 ] || { echo "store has $N samples, expected 2168 (sample_manifest_usesample.tsv)"; exit 1; }
CHUNK=70; NT=$(( (N + CHUNK - 1) / CHUNK ))
j2=$(sbatch --parsable --array=1-${NT}%32 --export=ALL,CHUNK=$CHUNK,OUT_DIR=$STORE --output=$L/af_store_%A_%a.out \
     --error=$L/af_store_%A_%a.err $C/build_af_store_array.sh)
# every sample converted in all four vector folders (a requeued task resumes; a failed convert fails its task, so
# afterok needs every task to succeed); *.tmp.npy are convert's unfinished writes and do not count
j3=$($S --dependency=afterok:$j2 --job-name=v2_p0 --cpus-per-task=2 --mem=64G --time=2:00:00 --output=$L/p0_%j.out \
     --wrap="set -e; cd $K; for sd in af_nonsnp af_snp nc_nonsnp nc_snp; do
  n=\$(ls $STORE/\$sd | grep '\\.npy\$' | grep -vc '\\.tmp\\.npy\$' || true); [ \$n = $N ] || { echo \"\$sd has \$n of $N samples\"; exit 1; }; done
$PY -u $C/build_p0.py")
jp=""
for kind in nonsnp snp; do
    j=$($S --dependency=afterok:$j3 --job-name=v2_pool_$kind --cpus-per-task=4 --mem=96G --time=24:00:00 \
        --output=$L/pool_${kind}_%j.out --wrap="set -e; cd $K; $PY -u $C/build_pool_matrix.py --kind $kind --gens 1 2 3
$PY -u $G/r2_gea_nonsnp/phase1_replication/assemble_lastgen.py --kind $kind")
    jp="$jp:$j"
done
j6=$($S --dependency=afterok:$j2 --job-name=v2_eco_fit --cpus-per-task=2 --mem=32G --time=6:00:00 --output=$L/ecotype_fitness_%j.out \
     --wrap="set -e; cd $G/r3_persite_gwas; $PY -u ecotype_fitness.py")
echo "[$(date)] submitted: convert $j2 | p0 $j3 | pools (nonsnp, snp + gen9)${jp//:/ } | ecotype_fitness $j6"
