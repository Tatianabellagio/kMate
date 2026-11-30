#!/bin/bash
# Exploratory burden arms of 2026-10-16 (not part of the reported models; see RESUBMIT_TODO.md status block).
# PRE=afterany:<id> holds the build until a job is done (the retirement move, so it cannot move the new tables).
#   heat split of the coding classes (cargo12h), age split of coding TE (cargo11a), private SVs in models 1 and 2.
#   B   (one job) `_gene_stress_response.py` -> gene_stress_agx.csv; `_sv_event_carriers.py` MIN_MAC=1 -> sv_event_carriers_mac1.npz;
#       class tables cargo12h / cargo11a (--loc6), and model 2 / model 1 tables from the private-including matrix (OUTTAG=_mac1)
#   fits `_explore_fit.sh` h a p2 p2_lr p1 p1_lr (all tasks: REML, ML, drop-one LRTs); permutations for h a p2 p2_lr (1,000 each);
#   main-effect Freedman-Lane permutation + bootstrap for h and a.   Usage: bash _submit_explore_heat_age_private.sh
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
K=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python; PY=/global/home/users/tbellg/miniforge3/envs/basic/bin/python
NORM="--account=co_moilab --qos=moilab_htc4_normal --partition=savio4_htc --exclude=n4256.savio4 --nodes=1 --ntasks=1 --cpus-per-task=1"
LOWP="--account=co_moilab --qos=savio_lowprio --requeue --exclude=n4256.savio4 --nodes=1 --ntasks=1 --cpus-per-task=1 --partition=savio4_htc"
IDS=logs/explore_jobids.txt; : > $IDS; log() { echo "$1 $2" | tee -a $IDS; }
B=$(sbatch --parsable $NORM ${PRE:+--dependency=$PRE} --mem=96G --time=06:00:00 --job-name=ex_build -o logs/ex_build_%j.out --wrap="cd $PWD && set -e
$K _gene_stress_response.py
MIN_MAC=1 $K _sv_event_carriers.py
$PY _sv_burden_class_build.py cargo12h cargo11a --loc6 --write
CARRIERS=sv_event_carriers_mac1.npz OUTTAG=_mac1 $PY _sv_burden_class_build.py cargo10 all6 --loc6 --write")
log build $B
declare -A N=([h]=16 [a]=15 [p2]=14 [p2_lr]=14 [p1]=8 [p1_lr]=8)
for a in h a p2 p2_lr p1 p1_lr; do
  id=$(sbatch --parsable $NORM --mem=24G --time=12:00:00 --array=0-${N[$a]} --dependency=afterok:$B --job-name=ex_$a \
       -o logs/ex_${a}_%A_%a.out _explore_fit.sh $a); log $a $id; eval "F_$a=$id"
done
for a in h a p2 p2_lr; do
  log perm_$a $(sbatch --parsable $LOWP --mem=16G --time=12:00:00 --array=0-99 --dependency=afterok:$B --job-name=ex_perm_$a \
       -o logs/ex_perm_${a}_%A_%a.out _explore_fit.sh perm_$a)
done
for x in h:cargo12h_loc6 a:cargo11a_loc6; do
  d=F_${x%%:*}
  log mainperm_${x%%:*} $(sbatch --parsable $NORM --mem=8G --time=04:00:00 --dependency=afterok:${!d} --job-name=ex_mainperm_${x%%:*} \
       -o logs/ex_mainperm_${x%%:*}_%j.out --wrap="cd $PWD && $PY _sv_burden_main_perm_count.py ${x#*:} 20000")
done
echo "submitted; ids in $IDS"
