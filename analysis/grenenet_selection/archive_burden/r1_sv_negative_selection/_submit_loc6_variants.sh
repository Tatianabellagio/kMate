#!/bin/bash
# Every variant of burden models 2 and 3 on the SIX locations of burden model 1 (2026-10-14), from the master inputs only.
#   step 1 (one job): rebuild the class table (`_sv_event_classes.py`, now carrying te_superfamily / te_family), check it
#           changed nothing else, validate the unified builder against the retired five-location tables
#           (`_sv_burden_class_build.py --validate`), then build every six-location table (`--loc6`). Any failure stops
#           the chain: the fits depend on this job.
#   step 2: the fits, LOC6=1 (outputs tagged _loc6), count burdens, minor alleles, the reported model's settings:
#           cargo11, cargo11n (LTR / ONSEN), cargo12f (frequency), cargo12s, cargo11z, cargo12z, size10, cdssz10,
#           cargo12c, cargo11c (size vs content), cargo12r, cargo14r (frame); tasks 0 M1p_reml, 1 M2p_reml, 2 M2p_ml,
#           then one ML drop per interaction (LRT).
#   step 3: burden model 2 (cargo12t) refitted on each sequencing route (78 long-read assembly / 153 short-read founders).
# Usage (from r1_sv_negative_selection, any node): bash _submit_loc6_variants.sh   -> job ids in logs/loc6_jobids.txt
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
R=/global/home/users/tbellg/miniforge3/envs/r_env/bin/Rscript
PY=/global/home/users/tbellg/miniforge3/envs/basic/bin/python
LP="--account=co_moilab --qos=savio_lowprio --requeue --nodes=1 --ntasks=1 --cpus-per-task=1"
SA=results/sv_adaptive
IDS=logs/loc6_jobids.txt; : > $IDS
B=$(sbatch --parsable $LP --partition=savio4_htc --mem=64G --time=04:00:00 --job-name=loc6_build -o logs/loc6_build_%j.out \
    --wrap="cd $PWD && set -e && cp $SA/sv_event_classes.csv $SA/sv_event_classes_pre_tefam.csv && $PY _sv_event_classes.py \
&& $PY -c \"import pandas as pd; a=pd.read_csv('$SA/sv_event_classes_pre_tefam.csv'); b=pd.read_csv('$SA/sv_event_classes.csv'); \
assert a.key.equals(b.key); bad=[c for c in a.columns if not a[c].astype(str).equals(b[c].astype(str))]; assert not bad, bad; \
print('class table: every existing column unchanged; added', [c for c in b.columns if c not in a.columns])\" \
&& rm $SA/sv_event_classes_pre_tefam.csv \
&& $PY _sv_burden_class_build.py --validate | tee logs/loc6_validate.txt && ! grep -q DIFFER logs/loc6_validate.txt \
&& $PY _sv_burden_class_build.py --loc6")
echo "build $B" | tee -a $IDS
COMMON="BURDEN_ORIGIN=all ONESTAGE_DIR=onestage_all FINAL_OUT=final_models_cargo INTER_SET=all CRTAG=_minor BURDEN_MODE=count \
EXTRA_FIXED='obio1c + obio1c:bio1c' EXTRA_RE='(0 + obio1c | garden)' RE_DROP=fid"
n=0
fit() {   # fit <POOL_SET> <burden table variant> <ntasks> [extra exports]
  local part=savio4_htc; [ $(( n % 2 )) -eq 1 ] && part=savio3_htc; n=$(( n + 1 ))
  local id
  id=$(sbatch --parsable $LP --partition=$part --mem=24G --time=12:00:00 --array=0-$(( $3 - 1 )) --dependency=afterok:$B \
       --job-name=loc6_$1 -o logs/loc6_$1_%A_%a.out \
       --wrap="cd $PWD && export $COMMON POOL_SET=$1 BURDEN_FILE=founder_burden_event_$2_minor.csv ${4:-} TASK=\$SLURM_ARRAY_TASK_ID && $R _sv_burden_pooled_models.R")
  echo "$1 $id $part" | tee -a $IDS
}
L="LOC6=1"
fit cargo11  cargo11_loc6  16 "$L"
fit cargo11n cargo11n_loc6 16 "$L"
fit cargo12f cargo12f_loc6 17 "$L"
fit cargo12s cargo12s_loc6 17 "$L"
fit cargo11z cargo11z_loc6 16 "$L"
fit cargo12z cargo12z_loc6 17 "$L"
fit size10   size10_loc6   15 "$L"
fit cdssz10  cdssz10_loc6  15 "$L"
fit cargo12c cont_loc6     17 "$L"
fit cargo11c cont_loc6     16 "$L"
fit cargo12r frame_loc6    17 "$L"
fit cargo14r frame3_loc6   19 "$L"
fit cargo12t cargo12t      15 "SUBSET=cactus"
fit cargo12t cargo12t      15 "SUBSET=shortread"
