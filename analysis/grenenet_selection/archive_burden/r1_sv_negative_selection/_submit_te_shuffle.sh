#!/bin/bash
# Size-conditioned TE-label shuffle for burden model 2 (six locations; 2026-10-14). Step 1 builds the replicate tables from
# the master inputs (`_sv_burden_class_build.py --loc6 --shuffle 500`: seed 0 = real labels = model 2's table, checked);
# step 2 refits model 2 (POOL_SET=cargo10 LOC6=1, the same twelve terms as cargo12t; M2p REML = with the temperature
# interactions; count burdens, minor alleles) on each replicate. Task 0 = seed 0 (must reproduce the model 2 fit),
# tasks 1-100 = seeds 1-500, five each. Outputs: final_models_cargo_teshuf/coef_ and vcov_ files suffixed
# _cargo10_loc6_..._minor_shufNNNN. The five-location version (cargo10, `_sv_burden_te_shuffle_build.py`) is retired.
# Usage (from r1_sv_negative_selection, any node): bash _submit_te_shuffle.sh [dependency job id]
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
R=/global/home/users/tbellg/miniforge3/envs/r_env/bin/Rscript
PY=/global/home/users/tbellg/miniforge3/envs/basic/bin/python
LP="--account=co_moilab --qos=savio_lowprio --requeue --nodes=1 --ntasks=1 --cpus-per-task=1"
DEP=${1:+--dependency=afterok:$1}
B=$(sbatch --parsable $LP $DEP --partition=savio4_htc --mem=32G --time=06:00:00 --job-name=teshuf_build -o logs/teshuf_build_%j.out \
    --wrap="cd $PWD && $PY _sv_burden_class_build.py --loc6 --shuffle 500")
echo "build $B"
F=$(sbatch --parsable $LP --dependency=afterok:$B --partition=savio3_htc --mem=16G --time=12:00:00 --array=0-100 \
    --job-name=teshuf_fit -o logs/teshuf_fit_%A_%a.out --wrap="cd $PWD && \
export POOL_SET=cargo10 LOC6=1 INTER_SET=all BURDEN_ORIGIN=all ONESTAGE_DIR=onestage_all FINAL_OUT=final_models_cargo_teshuf \
BURDEN_MODE=count EXTRA_FIXED='obio1c + obio1c:bio1c' EXTRA_RE='(0 + obio1c | garden)' RE_DROP=fid TASK=1 && \
i=\$SLURM_ARRAY_TASK_ID && if [ \$i -eq 0 ]; then S=0; else S=\$(seq \$(( (i - 1) * 5 + 1 )) \$(( i * 5 ))); fi && \
for s in \$S; do t=\$(printf %04d \$s); export CRTAG=_minor_shuf\$t BURDEN_FILE=te_shuffle/founder_burden_event_cargo10_loc6_minor_shuf\$t.csv; $R _sv_burden_pooled_models.R; done")
echo "fits $F"
