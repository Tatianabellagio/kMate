#!/bin/bash
# Step 1 of the 2026-10-16 resubmission (`_submit_resubmit.sh`, RESUBMIT_TODO.md 3): the master founder table on the 78
# long-read founders, and every founder-level table the fits read rebuilt from it. Any failure stops the chain.
#   1. copy / move the current tables to results/sv_adaptive/_before_resubmit_2026-10-16/ (old permutation nulls, TE-label
#      shuffle fits and thinned model 2 refits too, so a failed replicate can never mix a pre-fix result into a new set)
#   2. sv_origin_partition_founders.csv: is_cactus from the 78 samples of the cactus VCF (`_sv_origin_partition.py
#      --founders-only`; the variant partition is left as is)
#   3. founder_burden_event{,_minor}.csv (`_sv_burden_build.py`), onestage_all/{long,kinship}.csv (the `cactus` covariate,
#      `_sv_burden_onestage_export.py`), every six-location class table (`_sv_burden_class_build.py --loc6 --write`)
#   4. `_resubmit_check.py`: only the assembly route of 5772 and 9947 may have changed, everything else bit-identical
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
K=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
B=/global/home/users/tbellg/miniforge3/envs/basic/bin/python
SA=results/sv_adaptive; BK=$SA/_before_resubmit_2026-10-16
step() { echo "STEP $1: start $(date +%H:%M)"; }
[ -e $BK/DONE_BACKUP ] && { echo "backup already taken ($BK): not taking it twice"; } || {
  step backup
  mkdir -p $BK/class_tables $BK/perm_pooled_all $BK/perm_cargo $BK/thin_cargo
  cp -p $SA/sv_origin_partition_founders.csv $SA/founder_burden_event.csv $SA/founder_burden_event_minor.csv $SA/founder_kinship.npy $BK/
  cp -p $SA/onestage_all/long.csv $BK/onestage_all_long.csv; cp -p $SA/onestage_all/kinship.csv $BK/onestage_all_kinship.csv
  mv $SA/founder_burden_event_cargo12t_minor.csv $SA/founder_burden_event_gte18_minor.csv $SA/founder_burden_event_*_loc6_minor.csv $BK/class_tables/
  mv $SA/te_shuffle $BK/te_shuffle
  mv $SA/final_models_cargo_teshuf $BK/final_models_cargo_teshuf
  P=_x_obio1cobio1cbio1c_re0obio1cgarden
  for s in all6_refid_count_intall_minor cds2_refid_count_minor; do mv $SA/final_models_pooled_all/perm/perm_M2p_reml${P}_${s}_*.csv $BK/perm_pooled_all/; done
  for s in cargo12t_refid_count_intall_minor gte18_refid_count_intall_minor; do mv $SA/final_models_cargo/perm/perm_M2p_reml${P}_${s}_*.csv $BK/perm_cargo/; done
  mv $SA/final_models_cargo/*thin334s*_minor.csv $BK/thin_cargo/
  touch $BK/DONE_BACKUP
}
step founders;      $K _sv_origin_partition.py --founders-only
step burden_nonref; SV_UNIT=event COUNT=nonref $K _sv_burden_build.py
step burden_minor;  SV_UNIT=event COUNT=minor $K _sv_burden_build.py
step onestage;      SV_UNIT=event BURDEN_ORIGIN=all $K _sv_burden_onestage_export.py
step class_tables;  $B _sv_burden_class_build.py --loc6 --write
step check;         $K _resubmit_check.py
echo "STEP all ok $(date +%H:%M)"
