#!/bin/bash
# The enrichment notebook's arms (`sv_burden_enrichment_count.ipynb`) in the 2026-10-16 resubmission
# (`_submit_resubmit_enrich.sh`, RESUBMIT_TODO.md), run as a Slurm array task:  bash _resubmit_fit_enrich.sh <arm>
# Settings are those of the scripts that first fitted them (named per arm), with BURDEN_MODE=count CRTAG=_minor as the
# overnight run of 2026-10-09 passed them; since 2026-10-16 the SNP coding burden is a count (R default for count fits).
# Kept apart from `_resubmit_fit.sh`, which queued jobs were already reading when these arms were added.
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
R=/global/home/users/tbellg/miniforge3/envs/r_env/bin/Rscript
PY=/global/home/users/tbellg/miniforge3/envs/basic/bin/python
ARM=$1; i=$SLURM_ARRAY_TASK_ID
export POOL_SET=all6 INTER_SET=all BURDEN_ORIGIN=all ONESTAGE_DIR=onestage_all FINAL_OUT=final_models_pooled_all
export BURDEN_MODE=count CRTAG=_minor RE_DROP=fid EXTRA_FIXED="obio1c + obio1c:bio1c" EXTRA_RE="(0 + obio1c | garden)"
fit() { echo "[$(date)] host=$(hostname) arm=$ARM i=$i TASK=$TASK PARAM=${PARAM:-} DROP=${PARAM_DROP:-} GARDEN_DROP=${GARDEN_DROP:-} CRTAG=$CRTAG"
        $R _sv_burden_pooled_models.R; }
case $ARM in
  e_share|e_basis)   # _submit_param_share.sh / _submit_param_enrich.sh: 9 tasks x two coding columns
    export PARAM=${ARM#e_} TASK=$(( i % 9 )); [ $(( i / 9 )) -eq 0 ] && export PARAM_DROP=intergenic || export PARAM_DROP=CDS ;;
  e_thin)            # _submit_equalised_share.sh + _submit_equalised_param.sh, now the 1,243-event draws of model 1 (seed = i)
    THIN_TAG=_e $PY _sv_burden_cargo_thin.py $i 1243 all6
    export TASK=1 BURDEN_FILE=founder_burden_event_cargo_all6_thin1243s${i}_e_minor.csv CRTAG=_thin1243s${i}_minor
    for pd_ in share:intergenic share:CDS basis:intergenic; do export PARAM=${pd_%:*} PARAM_DROP=${pd_#*:}; fit; done
    rm -f results/sv_adaptive/founder_burden_event_cargo_all6_thin1243s${i}_e_minor.csv; exit 0 ;;
  e_logo)            # _submit_logo.sh: 31 gardens x (share, six-burden)
    G=(1 2 4 5 6 9 10 11 12 13 23 24 25 26 27 28 32 33 37 42 43 45 46 48 49 52 53 54 55 57 60)
    export GARDEN_DROP=${G[$(( i % 31 ))]} TASK=1; [ $(( i / 31 )) -eq 0 ] && export PARAM=share PARAM_DROP=intergenic ;;
  e_gsub)            # _submit_garden_subsets.sh: five garden subsets x (share, six-burden)
    SETS=("4:32" "26:10:13:60:43:32" "33:27:12:32:4:2:10:24" "26:10:13:60:43:32:4:28:45:2:5:6:11:12:9"
          "54:53:57:33:52:49:55:25:46:42:1:48:37:27:23:24")
    export GARDEN_DROP=${SETS[$(( i % 5 ))]} TASK=1; [ $(( i / 5 )) -eq 0 ] && export PARAM=share PARAM_DROP=intergenic ;;
  e_robust)          # _submit_robust_new.sh: routes (share), strata of TE / intergenic / UTR, delete-10% jackknife (share)
    export TASK=1
    if   [ $i -eq 0 ]; then export PARAM=share PARAM_DROP=intergenic SUBSET=cactus
    elif [ $i -eq 1 ]; then export PARAM=share PARAM_DROP=intergenic SUBSET=shortread
    elif [ $i -lt 8 ]; then j=$(( i - 2 )); C=(TE intergenic UTR); export STRATIFY_CTX=${C[$(( j % 3 ))]}
         [ $(( j / 3 )) -eq 0 ] && export BURDEN_STRATIFY=freq FREQ_BINS=rare,common || export BURDEN_STRATIFY=size FREQ_BINS=small,medium,large
    else export PARAM=share PARAM_DROP=intergenic FOUNDER_FRAC=0.10 FOUNDER_SEED=$(( i - 7 )); fi ;;
  *) echo "unknown arm $ARM"; exit 2 ;;
esac
fit
