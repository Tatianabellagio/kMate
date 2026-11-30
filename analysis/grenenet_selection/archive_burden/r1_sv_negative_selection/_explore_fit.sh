#!/bin/bash
# Exploratory arms of 2026-10-16 (`_submit_explore_heat_age_private.sh`), one Slurm array task:  bash _explore_fit.sh <arm>
#   h    model 2 with each coding class split by whether the event hits a heat-responsive gene (POOL_SET=cargo12h)
#   a    model 2 with the coding TE class split young (< 2% divergent) / older (POOL_SET=cargo11a)
#   p2   model 2 including private SVs (minor allele in one founder; call rate >= 90%), all founders; p2_lr long-read only
#   p1   model 1 including private SVs, all founders; p1_lr long-read only
#   perm_<arm>  1,000 garden-temperature permutations of that arm (array 0-99, ten seeds each)
# Count burdens, minor alleles, the reported settings (as `_resubmit_fit.sh`).
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
R=/global/home/users/tbellg/miniforge3/envs/r_env/bin/Rscript
ARM=$1; i=$SLURM_ARRAY_TASK_ID
export BURDEN_ORIGIN=all ONESTAGE_DIR=onestage_all INTER_SET=all CRTAG=_minor BURDEN_MODE=count RE_DROP=fid
export EXTRA_FIXED="obio1c + obio1c:bio1c" EXTRA_RE="(0 + obio1c | garden)" TASK=$i FINAL_OUT=final_models_cargo
case ${ARM#perm_} in
  h)     export POOL_SET=cargo12h LOC6=1 BURDEN_FILE=founder_burden_event_cargo12h_loc6_minor.csv ;;
  a)     export POOL_SET=cargo11a LOC6=1 BURDEN_FILE=founder_burden_event_cargo11a_loc6_minor.csv ;;
  p2)    export POOL_SET=cargo12t BURDEN_FILE=founder_burden_event_cargo12t_mac1_minor.csv CRTAG=_mac1_minor ;;
  p2_lr) export POOL_SET=cargo12t BURDEN_FILE=founder_burden_event_cargo12t_mac1_minor.csv CRTAG=_mac1_minor SUBSET=cactus ;;
  p1)    export POOL_SET=all6 BURDEN_FILE=founder_burden_event_all6_loc6_mac1_minor.csv CRTAG=_mac1_minor FINAL_OUT=final_models_pooled_all ;;
  p1_lr) export POOL_SET=all6 BURDEN_FILE=founder_burden_event_all6_loc6_mac1_minor.csv CRTAG=_mac1_minor FINAL_OUT=final_models_pooled_all SUBSET=cactus ;;
  *) echo "unknown arm $ARM"; exit 2 ;;
esac
if [[ $ARM == perm_* ]]; then
  export TASK=1; for j in $(seq 0 9); do export PERM_SEED=$(( i * 10 + j + 1 )); $R _sv_burden_pooled_models.R; done
else
  $R _sv_burden_pooled_models.R
fi
