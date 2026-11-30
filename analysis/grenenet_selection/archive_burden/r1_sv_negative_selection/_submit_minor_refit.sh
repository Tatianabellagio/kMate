#!/bin/bash
# Every fit of `sv_burden_model.ipynb` and `sv_burden_cargo.ipynb` refitted on MINOR-allele burdens (CRTAG=_minor:
# reads founder_burden_event_minor.csv / founder_burden_event_cargo_minor.csv and the _minor strata, writes
# outputs suffixed _minor). Settings are those of `_submit_refit_ctx.sh`, `_submit_tech_panels.sh`, `_submit_trim.sh`
# (rate arm) and `_submit_cargo_burden.sh`. Equalised-count refits: `COUNT=minor sbatch _submit_equalised.sh`.
#   0-8 all6 | 9-18 freq rare/common | 19-29 cactus private/rare/common | 30-40 size | 41-49 tech cactus |
#   50-58 tech short-read | 59-67 trims | 68-80 cargo10 | 81-94 cargo11 | 95-108 cargo11n
#SBATCH --job-name=minor_refit
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=16G
#SBATCH --time=10:00:00
#SBATCH --array=0-108
#SBATCH --exclude=n0041.savio4
#SBATCH --output=logs/minor_refit_%A_%a.out
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
export BURDEN_ORIGIN=all ONESTAGE_DIR=onestage_all FINAL_OUT=final_models_pooled_all
export EXTRA_RE="(0 + obio1c | garden)" RE_DROP=fid CRTAG=_minor BURDEN_MODE=${BURDEN_MODE:-rate}   # BURDEN_MODE=count: count burdens, outputs tagged _count
export EXTRA_FIXED="obio1c + obio1c:bio1c" POOL_SET=all6 INTER_SET=all
i=$SLURM_ARRAY_TASK_ID
if   [ "$i" -lt 9 ];  then export TASK=$i
elif [ "$i" -lt 19 ]; then export STRATIFY_CTX=CDS BURDEN_STRATIFY=freq FREQ_BINS="rare,common" TASK=$(( i - 9 ))
                           export EXTRA_FIXED="obio1c + obio1c:bio1c + callrate_sv"
elif [ "$i" -lt 30 ]; then export STRATIFY_CTX=CDS BURDEN_STRATIFY=freq FREQ_BINS="private,rare,common" SUBSET=cactus TASK=$(( i - 19 ))
                           export EXTRA_FIXED="obio1c + obio1c:bio1c + callrate_sv"
elif [ "$i" -lt 41 ]; then export STRATIFY_CTX=CDS BURDEN_STRATIFY=size FREQ_BINS="small,medium,large" TASK=$(( i - 30 ))
elif [ "$i" -lt 50 ]; then export SUBSET=cactus TASK=$(( i - 41 ))
elif [ "$i" -lt 59 ]; then export SUBSET=shortread TASK=$(( i - 50 ))
elif [ "$i" -lt 68 ]; then
  export TASK=1
  case $(( i - 59 )) in
    0) export TRIM_BY=load       TRIM_SIDE=hi   TRIM_PCT=10 ;;
    1) export TRIM_BY=load       TRIM_SIDE=lo   TRIM_PCT=10 ;;
    2) export TRIM_BY=load       TRIM_SIDE=both TRIM_PCT=10 ;;
    3) export TRIM_BY=load       TRIM_SIDE=hi   TRIM_PCT=5  ;;
    4) export TRIM_BY=load       TRIM_SIDE=both TRIM_PCT=5  ;;
    5) export TRIM_BY=CDS        TRIM_SIDE=hi   TRIM_PCT=10 ;;
    6) export TRIM_BY=TE         TRIM_SIDE=hi   TRIM_PCT=10 ;;
    7) export TRIM_BY=intergenic TRIM_SIDE=hi   TRIM_PCT=10 ;;
    8) export TRIM_BY=UTR        TRIM_SIDE=hi   TRIM_PCT=10 ;;
  esac
else
  export FINAL_OUT=final_models_cargo BURDEN_FILE=founder_burden_event_cargo_minor.csv
  if   [ "$i" -lt 81 ]; then export POOL_SET=cargo10  TASK=$(( i - 68 ))
  elif [ "$i" -lt 95 ]; then export POOL_SET=cargo11  TASK=$(( i - 81 ))
  else                       export POOL_SET=cargo11n TASK=$(( i - 95 )); fi
fi
echo "[$(date)] host=$(hostname) POOL_SET=$POOL_SET STRATIFY=${BURDEN_STRATIFY:-none} SUBSET=${SUBSET:-} TRIM=${TRIM_BY:-} TASK=$TASK CRTAG=$CRTAG"
/global/home/users/tbellg/miniforge3/envs/r_env/bin/Rscript _sv_burden_pooled_models.R
