#!/bin/bash
# One fit arm of the 2026-10-16 resubmission (`_submit_resubmit.sh`, RESUBMIT_TODO.md), run as a Slurm array task:
#   bash _resubmit_fit.sh <arm>        (array index = TASK of `_sv_burden_pooled_models.R`, a seed, or a permutation block)
# Every arm: count burdens, minor alleles, the reported model's settings (local adaptation per garden, founder intercept
# pruned), and since 2026-10-16 the SNP coding burden as a count (SNP_SCALE defaults to BURDEN_MODE in the R script).
# The settings of each arm are those of the script that first fitted it (named per arm), unchanged otherwise.
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
R=/global/home/users/tbellg/miniforge3/envs/r_env/bin/Rscript
PY=/global/home/users/tbellg/miniforge3/envs/basic/bin/python
ARM=$1; i=$SLURM_ARRAY_TASK_ID
export BURDEN_ORIGIN=all ONESTAGE_DIR=onestage_all INTER_SET=all CRTAG=_minor BURDEN_MODE=count RE_DROP=fid
export EXTRA_FIXED="obio1c + obio1c:bio1c" EXTRA_RE="(0 + obio1c | garden)" TASK=$i
M1="FINAL_OUT=final_models_pooled_all POOL_SET=all6"
CG=final_models_cargo
fit() { echo "[$(date)] host=$(hostname) arm=$ARM TASK=$TASK POOL_SET=$POOL_SET CRTAG=$CRTAG"; $R _sv_burden_pooled_models.R; }
perm() { export TASK=1; for j in $(seq 0 9); do export PERM_SEED=$(( i * 10 + j + 1 )); fit; done; }   # seeds 1-1000 over i = 0-99
case $ARM in
  # ---- burden model 1 (location only) ----
  m1)          export $M1 ;;                                                                  # _submit_minor_refit.sh 0-8
  m1_freq)     export $M1 BURDEN_STRATIFY=freq STRATIFY_CTX=CDS FREQ_BINS=rare,common ;;     # _submit_count_fixes.sh freq
  m1_size2)    export $M1 BURDEN_STRATIFY=size STRATIFY_CTX=CDS FREQ_BINS=lt500,ge500 STRATA_TAG=_2bin ;;   # size2bin_fit
  m1_size3)    export $M1 BURDEN_STRATIFY=size STRATIFY_CTX=CDS FREQ_BINS=small,medium,large ;;   # minor_refit 30-40
  m1_cactus)   export $M1 SUBSET=cactus ;;                                                    # minor_refit 41-49
  m1_short)    export $M1 SUBSET=shortread ;;                                                 # minor_refit 50-58
  m1_priv)     export $M1 BURDEN_STRATIFY=freq STRATIFY_CTX=CDS FREQ_BINS=private,rare,common SUBSET=cactus
               export EXTRA_FIXED="obio1c + obio1c:bio1c + callrate_sv" ;;                    # minor_refit 19-29
  m1_trim)     export $M1 TASK=1 TRIM_SIDE=hi TRIM_PCT=10                                     # minor_refit 59-67 + trim_ip
               case $i in
                 0) export TRIM_BY=load ;;                      1) export TRIM_BY=load TRIM_SIDE=lo ;;
                 2) export TRIM_BY=load TRIM_SIDE=both ;;       3) export TRIM_BY=load TRIM_PCT=5 ;;
                 4) export TRIM_BY=load TRIM_SIDE=both TRIM_PCT=5 ;;
                 5) export TRIM_BY=CDS ;; 6) export TRIM_BY=TE ;; 7) export TRIM_BY=intergenic ;; 8) export TRIM_BY=UTR ;;
                 9) export TRIM_BY=intron ;; 10) export TRIM_BY=promoter ;;
               esac ;;
  m1_cr70)     export $M1 CRTAG=_cr70_minor ;;                                                # _submit_count_fixes.sh
  m1_cr50)     export $M1 CRTAG=_cr50_minor ;;
  m1_tier)     export $M1 BURDEN_STRATIFY=callrate STRATIFY_CTX=CDS FREQ_BINS=lowcall,highcall ;;
  m1_tierdens) export $M1 BURDEN_STRATIFY=tierdens STRATIFY_CTX=CDS FREQ_BINS=hi_rich,hi_poor,lo_rich,lo_poor ;;
  m1_tiersize) export $M1 BURDEN_STRATIFY=tiersize STRATIFY_CTX=CDS FREQ_BINS=hi_small,hi_big,lo_small,lo_big ;;
  m1_thin)     # equal-size refits, seed = i (1-24): every location 1,243 events (UTR), as model 2's (RESUBMIT_TODO 2)
               $PY _sv_burden_cargo_thin.py $i 1243 all6
               export $M1 TASK=1 BURDEN_FILE=founder_burden_event_cargo_all6_thin1243s${i}_minor.csv CRTAG=_thin1243s${i}_minor
               fit; rm -f results/sv_adaptive/founder_burden_event_cargo_all6_thin1243s${i}_minor.csv; exit 0 ;;
  cds2)        export FINAL_OUT=final_models_pooled_all POOL_SET=cds2 INTER_SET= ;;            # _submit_count_notebooks.sh
  # ---- burden model 2 (TE / non-TE content x location) ----
  m2)          export FINAL_OUT=$CG POOL_SET=cargo12t BURDEN_FILE=founder_burden_event_cargo12t_minor.csv ;;   # _submit_cargo12t.sh
  m2_cactus)   export FINAL_OUT=$CG POOL_SET=cargo12t BURDEN_FILE=founder_burden_event_cargo12t_minor.csv SUBSET=cactus ;;
  m2_short)    export FINAL_OUT=$CG POOL_SET=cargo12t BURDEN_FILE=founder_burden_event_cargo12t_minor.csv SUBSET=shortread ;;
  m2_thin)     $PY _sv_burden_cargo_thin.py $i 334 cargo12t                                   # seed = i (1-24)
               export FINAL_OUT=$CG POOL_SET=cargo12t TASK=1 CRTAG=_thin334s${i}_minor \
                      BURDEN_FILE=founder_burden_event_cargo_cargo12t_thin334s${i}_minor.csv
               fit; rm -f results/sv_adaptive/founder_burden_event_cargo_cargo12t_thin334s${i}_minor.csv; exit 0 ;;
  # ---- burden model 3 (any TE / gene / other x location) ----
  m3)          export FINAL_OUT=$CG POOL_SET=gte18 BURDEN_FILE=founder_burden_event_gte18_minor.csv ;;   # _submit_gte18.sh
  # ---- variants of model 2 on the six locations (_submit_loc6_variants.sh): v_<POOL_SET>_<table> ----
  v_*)         p=${ARM#v_}; export FINAL_OUT=$CG LOC6=1 POOL_SET=${p%%:*} BURDEN_FILE=founder_burden_event_${p#*:}_minor.csv ;;
  # ---- interaction permutation nulls, 1,000 garden-temperature permutations (_submit_perm_count.sh, _submit_gte18.sh) ----
  perm_all6)     export $M1; perm; exit 0 ;;
  perm_cargo12t) export FINAL_OUT=$CG POOL_SET=cargo12t BURDEN_FILE=founder_burden_event_cargo12t_minor.csv; perm; exit 0 ;;
  perm_gte18)    export FINAL_OUT=$CG POOL_SET=gte18 BURDEN_FILE=founder_burden_event_gte18_minor.csv; perm; exit 0 ;;
  perm_cds2)     export FINAL_OUT=final_models_pooled_all POOL_SET=cds2 INTER_SET=; perm; exit 0 ;;
  # ---- size-conditioned TE-label shuffle of model 2 (_submit_te_shuffle.sh): task 0 = seed 0, tasks 1-100 = seeds 1-500 ----
  teshuf)      export POOL_SET=cargo10 LOC6=1 FINAL_OUT=final_models_cargo_teshuf TASK=1
               if [ $i -eq 0 ]; then S=0; else S=$(seq $(( (i - 1) * 5 + 1 )) $(( i * 5 ))); fi
               for s in $S; do t=$(printf %04d $s)
                 export CRTAG=_minor_shuf$t BURDEN_FILE=te_shuffle/founder_burden_event_cargo10_loc6_minor_shuf$t.csv; fit
               done; exit 0 ;;
  *) echo "unknown arm $ARM"; exit 2 ;;
esac
fit
