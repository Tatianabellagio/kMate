#!/bin/bash
# Run the burden analysis end to end on the cluster:
#   0. founder_snps.py                      coding SNP burden and kinship from the panel
#   1. build_tables.py                      founder, fitness and burden tables (checked against the event tables)
#   2. one fit per line of fits.txt          fit.R
#   3. equal-size refits                     24 seeds: model 1 and model 2 with every class cut to the size of its
#                                            smallest (location; location x content)
#   4. 1,000 garden-temperature permutations of models 1-3   (100 tasks x 10 seeds each)
#   5. tests.py for models 1-3               permutation p-values (over the permutations that finished); leave-one-out for model 1
#   6. allele_change.py, then allele_matching.py   Fig. 2E and its matching supplement (after step 0 only); and
#      allele_change.py --snp-mean                  Fig. 2E with the SNP side averaged per SNP (sensitivity)
# Usage (any node): bash run.sh            -> job ids in logs/run_jobids.txt
#   KMATE_PANEL=arch3v2 bash run.sh        -> the arch3v2 panel: results_arch3v2/, logs in logs_arch3v2/
set -euo pipefail
export KMATE_PANEL=${KMATE_PANEL:-arch3v2}                                   # reaches every job (sbatch passes the environment)
case $KMATE_PANEL in arch3) LOGS=logs ;; arch3v2) LOGS=logs_arch3v2 ;; *) echo "KMATE_PANEL must be arch3 or arch3v2" >&2; exit 1 ;; esac
cd "$(dirname "$0")"; mkdir -p $LOGS
PY=/global/home/users/tbellg/miniforge3/envs/basic/bin/python; K=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python; R="/global/home/users/tbellg/miniforge3/envs/r_env/bin/Rscript fit.R"
QOS=${QOS:-moilab_htc4_normal}; RQ=""; [ "$QOS" = savio_lowprio ] && RQ="--requeue"      # QOS=savio_lowprio when the group allocation is full
SB="sbatch --parsable --export=ALL --account=co_moilab --qos=$QOS $RQ --partition=savio4_htc --exclude=n4256.savio4 --nodes=1 --ntasks=1 --cpus-per-task=1"
LOW="sbatch --parsable --export=ALL --account=co_moilab --qos=savio_lowprio --requeue --partition=savio4_htc --exclude=n4256.savio4 --nodes=1 --ntasks=1 --cpus-per-task=1"
IDS=$LOGS/run_jobids.txt; : > $IDS; log() { echo "$1 $2" | tee -a $IDS; }

S=$($SB --mem=64G --time=03:00:00 --job-name=bd_snps -o $LOGS/founder_snps_%j.out --wrap="$K founder_snps.py"); log snps $S
T=$($SB --mem=16G --time=01:00:00 --dependency=afterok:$S --job-name=bd_tables -o $LOGS/tables_%j.out --wrap="$PY build_tables.py"); log tables $T
mapfile -t FITS < <(grep -v -E '^(#|$)' fits.txt)
F=$($SB --mem=24G --time=12:00:00 --array=0-$(( ${#FITS[@]} - 1 )) --dependency=afterok:$T --job-name=bd_fit -o $LOGS/fit_%A_%a.out \
    --wrap="L=(\$(grep -v -E '^(#|\$)' fits.txt | sed -n \"\$((SLURM_ARRAY_TASK_ID + 1))p\")); $R \${L[@]}"); log fits $F
E=$($SB --mem=24G --time=12:00:00 --array=1-24 --dependency=afterok:$T --job-name=bd_thin -o $LOGS/thin_%A_%a.out \
    --wrap="s=\$SLURM_ARRAY_TASK_ID; $PY build_tables.py thin model1 \$s && $R table=model1_thin_s\$s && \
            $PY build_tables.py thin model2 \$s && $R table=model2_thin_s\$s"); log thin $E
P=()
for m in model1 model2 model3; do
  id=$($LOW --mem=16G --time=12:00:00 --array=0-99 --dependency=afterok:$T --job-name=bd_perm_$m -o $LOGS/perm_${m}_%A_%a.out \
       --wrap="for j in \$(seq 1 10); do $R table=$m perm=\$(( SLURM_ARRAY_TASK_ID * 10 + j )); done"); P+=($id); log perm_$m $id
done
X=$($SB --mem=8G --time=06:00:00 --dependency=afterok:$F,afterany:$(IFS=:; echo "${P[*]}") --job-name=bd_tests -o $LOGS/tests_%j.out \
    --wrap="$PY tests.py model1 --loo && $PY tests.py model2 && $PY tests.py model3"); log tests $X
A=$($SB --mem=24G --time=02:00:00 --dependency=afterok:$S --job-name=bd_allele -o $LOGS/allele_change_%j.out --wrap="$PY allele_change.py"); log allele_change $A
M=$($SB --mem=64G --time=06:00:00 --dependency=afterok:$A --job-name=bd_matching -o $LOGS/allele_matching_%j.out --wrap="$PY allele_matching.py"); log allele_matching $M
Q=$($SB --mem=24G --time=02:00:00 --dependency=afterok:$A --job-name=bd_snpmean -o $LOGS/allele_change_snp_mean_%j.out --wrap="$PY allele_change.py --snp-mean"); log allele_change_snp_mean $Q
