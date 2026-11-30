#!/bin/bash
# COUNT-burden versions of the fits behind seven notebooks (2026-10-09), each with exactly the settings of its rate fit
# and BURDEN_MODE=count (`_sv_burden_pooled_models.R`: z(carried) instead of z(carried / called); outputs tagged
# _count before _int/CRTAG). No permutation nulls, no TE-label shuffle. Every array is submitted on the free preemptible
# lane (co_moilab, savio_lowprio, requeued if preempted), alternating savio4_htc / savio3_htc.
#
#   notebook                           fits (POOL_SET, burden table)                                    tasks
#   sv_burden_cargo                    cargo10, cargo11, cargo11n (cargo_minor); cargo12f (cargo_minor_split)   13+14+14+15
#   sv_burden_size_vs_te               cargo12s (cargo_minor_split); cargo11z, cargo12z (cargo_minor_split2);
#                                      size10; cdssz10; cargo12c, cargo11c (cont); cargo10 on cactus / shortread
#   sv_burden_size                     size10
#   sv_burden_frame                    cargo12r (frame_minor)
#   sv_burden_gene_cargo               gcargo16 (gcargo_minor; CRTAG=_minor, as `_submit_gcargo_minor.sh` now is)   19
#   sv_burden_cds_vs_rest              cds2 (+ all6, already fitted by `_submit_minor_refit.sh` BURDEN_MODE=count)  5
#   sv_burden_callrate                 cds2 at the 0.7 / 0.5 floors; the call-rate tier, tier x gene density and
#                                      tier x size strata (sv6 at the three floors already exists in count mode)   5+5+7+9+9
# Tasks per fit: 0 M1p_reml, 1 M2p_reml, 2 M2p_ml, then one M2p_ml_drop_<term> per interaction (its LRT).
# cdssz / ncdssz (cargo11z, cargo12z) are mean lengths, not burdens, and stay means in count mode (see the R script).
#
# Also here, RATE: `sv_burden_overcount` on MINOR alleles -- its fits were still the non-Col-0 ones of 2026-10-07.
# Burdens from `_sv_burden_build.py` CTX_MODE=overcount COUNT=minor (-> founder_burden_event_overcount_minor.csv), then
# the all6 fit tasks 0-8 with CRTAG=_overcount_minor, as `_submit_overcount.sh` did for the non-Col-0 table.
#
# Usage (from r1_sv_negative_selection, any node): bash _submit_count_notebooks.sh   -> job ids in logs/count_nb_jobids.txt
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
R=/global/home/users/tbellg/miniforge3/envs/r_env/bin/Rscript
K=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
LP="${DEP:+--dependency=$DEP} --account=co_moilab --qos=savio_lowprio --requeue --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=24G --time=12:00:00"
COMMON="BURDEN_ORIGIN=all ONESTAGE_DIR=onestage_all EXTRA_FIXED='obio1c + obio1c:bio1c' EXTRA_RE='(0 + obio1c | garden)' RE_DROP=fid"
IDS=logs/count_nb_jobids.txt; : > $IDS
n=0
sub() {   # sub <name> <ntasks> <exports>
  local part=savio4_htc; [ $(( n % 2 )) -eq 1 ] && part=savio3_htc; n=$(( n + 1 ))
  local id
  id=$(sbatch --parsable $LP --partition=$part --array=0-$(( $2 - 1 )) --job-name=cnt_$1 -o logs/cnt_$1_%A_%a.out \
       --wrap="cd $PWD && export $COMMON $3 BURDEN_MODE=count TASK=\$SLURM_ARRAY_TASK_ID && $R _sv_burden_pooled_models.R")
  echo "$1 $id $part" | tee -a $IDS
}
CG="FINAL_OUT=final_models_cargo CRTAG=_minor INTER_SET=all"
sub cargo10    13 "$CG POOL_SET=cargo10  BURDEN_FILE=founder_burden_event_cargo_minor.csv"
sub cargo11    14 "$CG POOL_SET=cargo11  BURDEN_FILE=founder_burden_event_cargo_minor.csv"
sub cargo11n   14 "$CG POOL_SET=cargo11n BURDEN_FILE=founder_burden_event_cargo_minor.csv"
sub cargo12f   15 "$CG POOL_SET=cargo12f BURDEN_FILE=founder_burden_event_cargo_minor_split.csv"
sub cargo12s   15 "$CG POOL_SET=cargo12s BURDEN_FILE=founder_burden_event_cargo_minor_split.csv"
sub cargo11z   14 "$CG POOL_SET=cargo11z BURDEN_FILE=founder_burden_event_cargo_minor_split2.csv"
sub cargo12z   15 "$CG POOL_SET=cargo12z BURDEN_FILE=founder_burden_event_cargo_minor_split2.csv"
sub size10     13 "$CG POOL_SET=size10   BURDEN_FILE=founder_burden_event_size10_minor.csv"
sub cdssz10    13 "$CG POOL_SET=cdssz10  BURDEN_FILE=founder_burden_event_cdssz10_minor.csv"
sub cargo12c   15 "$CG POOL_SET=cargo12c BURDEN_FILE=founder_burden_event_cont_minor.csv"
sub cargo11c   14 "$CG POOL_SET=cargo11c BURDEN_FILE=founder_burden_event_cont_minor.csv"
sub cargo12r   15 "$CG POOL_SET=cargo12r BURDEN_FILE=founder_burden_event_frame_minor.csv"
sub gte15      18 "$CG POOL_SET=gte15    BURDEN_FILE=founder_burden_event_gte15_minor.csv"      # sv_burden_te_gene (added after the first submission)
sub cactus     13 "$CG POOL_SET=cargo10  BURDEN_FILE=founder_burden_event_cargo_minor.csv SUBSET=cactus"
sub shortread  13 "$CG POOL_SET=cargo10  BURDEN_FILE=founder_burden_event_cargo_minor.csv SUBSET=shortread"
sub gcargo16   19 "FINAL_OUT=final_models_cargo_gcargo16_minor CRTAG=_minor INTER_SET=all POOL_SET=gcargo16 BURDEN_FILE=founder_burden_event_gcargo_minor.csv"
PL="FINAL_OUT=final_models_pooled_all"
sub cds2       5  "$PL POOL_SET=cds2 CRTAG=_minor"
sub cds2_cr70  5  "$PL POOL_SET=cds2 CRTAG=_cr70_minor"
sub cds2_cr50  5  "$PL POOL_SET=cds2 CRTAG=_cr50_minor"
sub tier       7  "$PL POOL_SET=sv6 CRTAG=_minor BURDEN_STRATIFY=callrate STRATIFY_CTX=CDS FREQ_BINS=lowcall,highcall"
sub tierdens   9  "$PL POOL_SET=sv6 CRTAG=_minor BURDEN_STRATIFY=tierdens STRATIFY_CTX=CDS FREQ_BINS=hi_rich,hi_poor,lo_rich,lo_poor"
sub tiersize   9  "$PL POOL_SET=sv6 CRTAG=_minor BURDEN_STRATIFY=tiersize STRATIFY_CTX=CDS FREQ_BINS=hi_small,hi_big,lo_small,lo_big"

# overcount on minor alleles (RATE): build, then the all6 tasks 0-8
OB=$(sbatch --parsable $LP --partition=savio4_htc --mem=96G --job-name=overcount_minor_build -o logs/overcount_minor_build_%j.out \
     --wrap="cd $PWD && CTX_MODE=overcount COUNT=minor SV_UNIT=event $K _sv_burden_build.py")
echo "overcount_build $OB savio4_htc" | tee -a $IDS
OF=$(sbatch --parsable $LP --partition=savio3_htc --array=0-8 --dependency=afterok:$OB --job-name=overcount_minor \
     -o logs/overcount_minor_%A_%a.out --wrap="cd $PWD && export $COMMON $PL POOL_SET=all6 INTER_SET=all CRTAG=_overcount_minor \
     BURDEN_MODE=rate TASK=\$SLURM_ARRAY_TASK_ID && $R _sv_burden_pooled_models.R")
echo "overcount_fits $OF savio3_htc" | tee -a $IDS

# the same notebook's §3 (TE / promoter precedence flipped) on minor alleles, as `_submit_precedence_flip.sh` did for the
# non-Col-0 table: CTX_PRECEDENCE=promoter_first COUNT=minor -> founder_burden_event_promfirst_minor.csv, CRTAG=_promfirst_minor
PB=$(sbatch --parsable $LP --partition=savio4_htc --mem=96G --job-name=promfirst_minor_build -o logs/promfirst_minor_build_%j.out \
     --wrap="cd $PWD && CTX_PRECEDENCE=promoter_first COUNT=minor SV_UNIT=event $K _sv_burden_build.py")
echo "promfirst_build $PB savio4_htc" | tee -a $IDS
PF=$(sbatch --parsable $LP --partition=savio3_htc --array=0-8 --dependency=afterok:$PB --job-name=promfirst_minor \
     -o logs/promfirst_minor_%A_%a.out --wrap="cd $PWD && export $COMMON $PL POOL_SET=all6 INTER_SET=all CRTAG=_promfirst_minor \
     BURDEN_MODE=rate TASK=\$SLURM_ARRAY_TASK_ID && $R _sv_burden_pooled_models.R")
echo "promfirst_fits $PF savio3_htc" | tee -a $IDS
