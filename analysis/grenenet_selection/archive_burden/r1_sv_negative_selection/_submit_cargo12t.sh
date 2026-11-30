#!/bin/bash
# The content x location model with reference TE as a sixth location (POOL_SET=cargo12t), COUNT burdens, minor alleles
# (2026-10-09). Same location assignment as the location-only model (`sv_burden_model_count`), so the two compare row by
# row. Settings as the count cargo fit in `_submit_count_notebooks.sh`; free preemptible lane.
#   step 1: burden table   `_sv_burden_class_build.py cargo10 --loc6` -> founder_burden_event_cargo12t_minor.csv
#   step 2: fits           tasks 0 M1p_reml, 1 M2p_reml, 2 M2p_ml, 3-14 one ML drop per interaction (LRTs)
#   step 3: thinned refits 24 seeds, every term thinned to 334 events (TE content in CDS, the smallest term), TASK=1
# Usage (from r1_sv_negative_selection): bash _submit_cargo12t.sh
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
B=/global/home/users/tbellg/miniforge3/envs/basic/bin/python; R=/global/home/users/tbellg/miniforge3/envs/r_env/bin/Rscript
LP="--account=co_moilab --qos=savio_lowprio --requeue --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=24G"
SET="BURDEN_ORIGIN=all ONESTAGE_DIR=onestage_all FINAL_OUT=final_models_cargo POOL_SET=cargo12t INTER_SET=all BURDEN_MODE=count \
EXTRA_FIXED='obio1c + obio1c:bio1c' EXTRA_RE='(0 + obio1c | garden)' RE_DROP=fid"
T=$(sbatch --parsable $LP ${DEP:+--dependency=$DEP} --partition=savio4_htc --time=1:00:00 --job-name=c12t_table -o logs/c12t_table_%j.out \
    --wrap="cd $PWD && $B _sv_burden_class_build.py cargo10 --loc6")
F=$(sbatch --parsable $LP --partition=savio4_htc --time=12:00:00 --array=0-14 --dependency=afterok:$T --job-name=cnt_cargo12t \
    -o logs/cnt_cargo12t_%A_%a.out --wrap="cd $PWD && export $SET BURDEN_FILE=founder_burden_event_cargo12t_minor.csv CRTAG=_minor \
    TASK=\$SLURM_ARRAY_TASK_ID && $R _sv_burden_pooled_models.R")
H=$(sbatch --parsable $LP --partition=savio3_htc --time=4:00:00 --array=1-24 --dependency=afterok:$T --job-name=c12t_thin \
    -o logs/c12t_thin_%A_%a.out --wrap="cd $PWD && S=\$SLURM_ARRAY_TASK_ID && $B _sv_burden_cargo_thin.py \$S 334 cargo12t && \
    export $SET BURDEN_FILE=founder_burden_event_cargo_cargo12t_thin334s\${S}_minor.csv CRTAG=_thin334s\${S}_minor TASK=1 && \
    $R _sv_burden_pooled_models.R && rm -f results/sv_adaptive/founder_burden_event_cargo_cargo12t_thin334s\${S}_minor.csv")
echo "table $T | fits $F | thinned $H" | tee -a logs/count_nb_jobids.txt
