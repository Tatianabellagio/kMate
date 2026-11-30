#!/bin/bash
# The frame model with frame defined only where it means a reading-frame change (2026-10-10 audit of cargo12r):
# coding SVs TE / non-TE x I (in-frame) / F (frameshift) / U (frame undefined), POOL_SET=cargo14r. In-frame and frameshift
# only where the SV's segment lies inside ONE coding exon and every record of the event agrees on length mod 3
# (`_sv_event_classes.py` `frame`). Nothing existing is overwritten: cargo12r, its burden table and the `inframe` column stay.
#
#   1  classes   _sv_event_classes.py (adds the `frame` column to sv_event_classes.csv) -> _sv_burden_class_build.py frame3
#                (-> founder_burden_event_frame3_minor.csv; checks its terms add up to the cargo model's burdens)
#   2  fits      cargo14r, count and rate, the settings of cargo12r (`_submit_count_notebooks.sh` / `_submit_cargo_variants.sh`):
#                tasks 0 M1p_reml, 1 M2p_reml, 2 M2p_ml, 3-16 M2p_ml_drop_<term> (14 terms, every one with an interaction)
#   3  notebooks _build_sv_burden_frame_nb.py, count (notebooks/sv_burden_frame_count.ipynb) and rate, with the new §2b
# Free preemptible lane (co_moilab, savio_lowprio, requeued if preempted) on savio3_htc.
# Usage (from r1_sv_negative_selection): bash _submit_frame3.sh   -> job ids in logs/frame3_jobids.txt
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
R=/global/home/users/tbellg/miniforge3/envs/r_env/bin/Rscript
B=/global/home/users/tbellg/miniforge3/envs/basic/bin/python
LP="--account=co_moilab --partition=savio3_htc --qos=savio_lowprio --requeue --nodes=1 --ntasks=1 --cpus-per-task=1"
COMMON="BURDEN_ORIGIN=all ONESTAGE_DIR=onestage_all EXTRA_FIXED='obio1c + obio1c:bio1c' EXTRA_RE='(0 + obio1c | garden)' RE_DROP=fid"
FIT="FINAL_OUT=final_models_cargo CRTAG=_minor INTER_SET=all POOL_SET=cargo14r BURDEN_FILE=founder_burden_event_frame3_minor.csv"
IDS=logs/frame3_jobids.txt; : > $IDS

C1=$(sbatch --parsable $LP --mem=32G --time=02:00:00 --job-name=frame3_classes -o logs/frame3_classes_%j.out \
     --wrap="cd $PWD && $B _sv_event_classes.py && $B _sv_burden_class_build.py frame3 --write")
echo "classes $C1" | tee -a $IDS
F=()
for mode in count rate; do
  id=$(sbatch --parsable $LP --mem=24G --time=12:00:00 --array=0-16 --dependency=afterok:$C1 --job-name=frame3_$mode \
       -o logs/frame3_${mode}_%A_%a.out --wrap="cd $PWD && export $COMMON $FIT BURDEN_MODE=$mode TASK=\$SLURM_ARRAY_TASK_ID && $R _sv_burden_pooled_models.R")
  echo "fits_$mode $id" | tee -a $IDS; F+=($id)
done
NB=$(sbatch --parsable $LP --cpus-per-task=2 --mem=48G --time=04:00:00 --dependency=afterok:${F[0]}:${F[1]} --job-name=frame3_nb \
     -o logs/frame3_nb_%j.out --wrap="cd $PWD && BURDEN_MODE=count $B _build_sv_burden_frame_nb.py && $B _build_sv_burden_frame_nb.py")
echo "notebooks $NB" | tee -a $IDS
