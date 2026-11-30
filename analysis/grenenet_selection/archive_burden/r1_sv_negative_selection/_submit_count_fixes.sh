#!/bin/bash
# Count-burden fixes of 2026-10-14, all on minor-allele COUNT burdens (BURDEN_MODE=count CRTAG=*_minor) with the
# reported model's settings (all6, INTER_SET=all, local adaptation per garden, fid pruned):
#
#   sv_burden_callrate_count   the notebook still fitted sv6 (CDS, TE, promoter, intergenic: UTR and intron in no
#                              burden). Refit on all6 at the 0.7 / 0.5 floors (0.9 = the reported fit, already on
#                              disk) and the call-rate tier, tier x gene density and tier x size strata on all6.
#   sv_burden_model_count §7   frequency strata (rare / common CDS) WITHOUT the callrate_sv covariate the earlier
#                              arm carried, so the check differs from the reported model only in the CDS split.
#   main effects               Freedman-Lane permutation + residual bootstrap (20,000 each) of the count fits
#                              all6, cargo10, cargo12t, gte15 (`_sv_burden_main_perm_count.py`).
#
# Tasks per fit: 0 M1p_reml, 1 M2p_reml, 2 M2p_ml, then one M2p_ml_drop_<term> per interaction (its LRT).
# Free preemptible lane (co_moilab, savio_lowprio, requeued if preempted), alternating savio4_htc / savio3_htc.
# Usage (from r1_sv_negative_selection, any node): bash _submit_count_fixes.sh   -> job ids in logs/count_fixes_jobids.txt
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
R=/global/home/users/tbellg/miniforge3/envs/r_env/bin/Rscript
PY=/global/home/users/tbellg/miniforge3/envs/basic/bin/python
LP="--account=co_moilab --qos=savio_lowprio --requeue --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=24G --time=12:00:00"
COMMON="BURDEN_ORIGIN=all ONESTAGE_DIR=onestage_all FINAL_OUT=final_models_pooled_all POOL_SET=all6 INTER_SET=all \
EXTRA_FIXED='obio1c + obio1c:bio1c' EXTRA_RE='(0 + obio1c | garden)' RE_DROP=fid BURDEN_MODE=count"
IDS=logs/count_fixes_jobids.txt; : > $IDS
n=0
sub() {   # sub <name> <ntasks> <exports>
  local part=savio4_htc; [ $(( n % 2 )) -eq 1 ] && part=savio3_htc; n=$(( n + 1 ))
  local id
  id=$(sbatch --parsable $LP --partition=$part --array=0-$(( $2 - 1 )) --job-name=fix_$1 -o logs/fix_$1_%A_%a.out \
       --wrap="cd $PWD && export $COMMON $3 TASK=\$SLURM_ARRAY_TASK_ID && $R _sv_burden_pooled_models.R")
  echo "$1 $id $part" | tee -a $IDS
}
# call-rate notebook on all6
sub all6_cr70  9  "CRTAG=_cr70_minor"
sub all6_cr50  9  "CRTAG=_cr50_minor"
sub tier       10 "CRTAG=_minor BURDEN_STRATIFY=callrate STRATIFY_CTX=CDS FREQ_BINS=lowcall,highcall"
sub tierdens   12 "CRTAG=_minor BURDEN_STRATIFY=tierdens STRATIFY_CTX=CDS FREQ_BINS=hi_rich,hi_poor,lo_rich,lo_poor"
sub tiersize   12 "CRTAG=_minor BURDEN_STRATIFY=tiersize STRATIFY_CTX=CDS FREQ_BINS=hi_small,hi_big,lo_small,lo_big"
# frequency strata without callrate_sv
sub freq       10 "CRTAG=_minor BURDEN_STRATIFY=freq STRATIFY_CTX=CDS FREQ_BINS=rare,common"
# main-effect permutation + bootstrap
MP=$(sbatch --parsable $LP --partition=savio4_htc --mem=8G --time=04:00:00 --array=0-3 --job-name=fix_mainperm \
     -o logs/fix_mainperm_%A_%a.out \
     --wrap="cd $PWD && P=(all6 cargo10 cargo12t gte15) && $PY _sv_burden_main_perm_count.py \${P[\$SLURM_ARRAY_TASK_ID]} 20000")
echo "mainperm $MP savio4_htc" | tee -a $IDS
