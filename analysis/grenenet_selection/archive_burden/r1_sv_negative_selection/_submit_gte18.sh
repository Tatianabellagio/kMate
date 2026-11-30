#!/bin/bash
# Burden model 3 (any TE / carries a gene / other content) on the SIX locations of burden model 1 (POOL_SET=gte18,
# 2026-10-14), so the three burden models place every SV event in the same location (reference TE a location, `rte`).
# Count burdens, minor alleles, the reported model's settings; free preemptible lane.
#   step 1: burden table   `_sv_burden_class_build.py gte15 --loc6` -> founder_burden_event_gte18_minor.csv
#   step 2: fits           tasks 0 M1p_reml, 1 M2p_reml, 2 M2p_ml, 3-20 one ML drop per interaction (LRTs)
#   step 3: interaction permutation null, 1,000 garden-temperature permutations (100 tasks x 10 seeds), M2p REML
#   step 4: main effects, Freedman-Lane permutation + residual bootstrap (`_sv_burden_main_perm_count.py gte18 20000`)
# Usage (from r1_sv_negative_selection, any node): bash _submit_gte18.sh   -> job ids in logs/gte18_jobids.txt
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
R=/global/home/users/tbellg/miniforge3/envs/r_env/bin/Rscript
PY=/global/home/users/tbellg/miniforge3/envs/basic/bin/python
LP="--account=co_moilab --qos=savio_lowprio --requeue --nodes=1 --ntasks=1 --cpus-per-task=1"
COMMON="BURDEN_ORIGIN=all ONESTAGE_DIR=onestage_all FINAL_OUT=final_models_cargo POOL_SET=gte18 INTER_SET=all \
BURDEN_FILE=founder_burden_event_gte18_minor.csv CRTAG=_minor BURDEN_MODE=count \
EXTRA_FIXED='obio1c + obio1c:bio1c' EXTRA_RE='(0 + obio1c | garden)' RE_DROP=fid"
IDS=logs/gte18_jobids.txt; : > $IDS
B=$(sbatch --parsable $LP --partition=savio4_htc --mem=32G --time=02:00:00 --job-name=gte18_build -o logs/gte18_build_%j.out \
    --wrap="cd $PWD && $PY _sv_burden_class_build.py gte15 --loc6")
echo "build $B" | tee -a $IDS
F=$(sbatch --parsable $LP --partition=savio4_htc --mem=24G --time=12:00:00 --array=0-20 --dependency=afterok:$B \
    --job-name=gte18_fit -o logs/gte18_fit_%A_%a.out \
    --wrap="cd $PWD && export $COMMON TASK=\$SLURM_ARRAY_TASK_ID && $R _sv_burden_pooled_models.R")
echo "fits $F" | tee -a $IDS
P=$(sbatch --parsable $LP --partition=savio3_htc --mem=16G --time=12:00:00 --array=0-99 --dependency=afterok:$B \
    --job-name=gte18_perm -o logs/gte18_perm_%A_%a.out \
    --wrap="cd $PWD && export $COMMON TASK=1 && for j in \$(seq 0 9); do export PERM_SEED=\$(( SLURM_ARRAY_TASK_ID * 10 + j + 1 )); $R _sv_burden_pooled_models.R; done")
echo "perm $P" | tee -a $IDS
M=$(sbatch --parsable $LP --partition=savio4_htc --mem=8G --time=04:00:00 --dependency=afterok:$F \
    --job-name=gte18_mainperm -o logs/gte18_mainperm_%j.out --wrap="cd $PWD && $PY _sv_burden_main_perm_count.py gte18 20000")
echo "mainperm $M" | tee -a $IDS
