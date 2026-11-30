#!/bin/bash
# Final step of the 2026-10-16 resubmission (after every fit, before the notebooks; `_submit_resubmit_enrich.sh`):
#   1. the call-rate and strata burden tables, rebuilt on the 78-founder master table now that no fit reads them any more
#      (the fits used their burden columns, which do not change; only is_cactus does), checked by
#      `_resubmit_check.py --late` against copies in _before_resubmit_2026-10-16/late_tables/
#   2. `_resubmit_retire.py`: everything not rewritten by the resubmission moves to results/sv_adaptive/_retired_2026-10-16/
# Settings of each table as the overnight run of 2026-10-09 (P2) and the size2bin table job built them.
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
K=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
B=/global/home/users/tbellg/miniforge3/envs/basic/bin/python
SA=results/sv_adaptive; BK=$SA/_before_resubmit_2026-10-16
T="cr70_minor cr50_minor freq_minor size_minor size_minor_2bin callrate_minor tierdens_minor tiersize_minor"
step() { echo "STEP $1: start $(date +%H:%M)"; }
step backup; mkdir -p $BK/late_tables
for t in $T; do [ -e $BK/late_tables/founder_burden_event_$t.csv ] || cp -p $SA/founder_burden_event_$t.csv $BK/late_tables/; done
step cr70;      SV_UNIT=event COUNT=minor SV_CALL_MIN=0.7 $K _sv_burden_build.py
step cr50;      SV_UNIT=event COUNT=minor SV_CALL_MIN=0.5 $K _sv_burden_build.py
step freq;      COUNT=minor STRATUM=freq $K _sv_burden_strata.py
step size;      COUNT=minor STRATUM=size $K _sv_burden_strata.py
step size2bin;  COUNT=minor STRATUM=size SIZE_EDGES=50:499,500:1000000000 SIZE_NAMES=lt500,ge500 STRATA_TAG=_2bin $K _sv_burden_strata.py
step callrate;  COUNT=minor STRATUM=callrate SV_CALL_MIN=0.5 MIN_CAR=2 $K _sv_burden_strata.py
step tierdens;  COUNT=minor STRATUM=tierdens SV_CALL_MIN=0.5 MIN_CAR=2 $K _sv_burden_strata.py
step tiersize;  COUNT=minor STRATUM=tiersize SV_CALL_MIN=0.5 MIN_CAR=2 $K _sv_burden_strata.py
step check;     $K _resubmit_check.py --late $(for t in $T; do printf "founder_burden_event_%s.csv " $t; done)
step retire;    $B _resubmit_retire.py
echo "STEP all ok $(date +%H:%M)"
