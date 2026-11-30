#!/bin/bash
# The production v2 candidate list, in order (steps 2-5 and the layers that read the location call or the target gene).
# Step 1 (gea_pool.csv) and the layers that read only the pool (atac, coding, snp_visibility) change only when the GEA
# re-runs: `bash v2/run_v2.sh all` runs those too. `bash v2/run_v2.sh layers` keeps steps 1-3 and the coding layer as they are
# (already current) and runs atac + snp_visibility, then everything from the step-3 layers on.
# Panel version: KMATE_PANEL (lib.py), default arch3v2. Every job reads and writes results{lib.VSUF}/candidate_list_v2_events_cr50/:
#   arch3v2 -> results_arch3v2/..., logs in logs/v2_main_arch3v2/;  arch3 -> results/..., logs in logs/v2_main/
# Usage (login or compute node; it only submits): [KMATE_PANEL=arch3] bash v2/run_v2.sh [all|layers]
set -euo pipefail
export KMATE_PANEL=${KMATE_PANEL:-arch3v2}                                   # reaches every job (--export=ALL)
case $KMATE_PANEL in arch3) LSUF="" ;; arch3v2) LSUF=_arch3v2 ;; *) echo "KMATE_PANEL must be arch3 or arch3v2" >&2; exit 1 ;; esac
MODE=${1:-}; case $MODE in ""|all|layers) ;; *) echo "usage: bash v2/run_v2.sh [all|layers]" >&2; exit 1 ;; esac
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
CONV=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes/convergence
LOG=$CONV/logs/v2_main$LSUF; mkdir -p $LOG
QOS=${QOS:-moilab_htc4_normal}; RQ=""; [ "$QOS" = savio_lowprio ] && RQ="--requeue"      # QOS=savio_lowprio when the group allocation is full
O="--account=co_moilab --partition=savio4_htc --qos=$QOS $RQ --export=ALL --parsable"
sb() { local dep=$1 name=$2 mem=$3 t=$4; shift 4; sbatch $O ${dep:+--dependency=afterok:$dep} --cpus-per-task=2 --mem=$mem --time=$t \
       --job-name=$name -o $LOG/${name}_%j.out --wrap "cd $CONV && $*"; }
j1=""; j2=""; j3=""; ja=""; jc=""; js=""
if [ "$MODE" = all ]; then
  j1=$(sb "" step1 32G 1:00:00 $PY -u v2/step1_gea_pool.py)
fi
[ "$MODE" = layers ] || j2=$(sb "$j1" step2 16G 1:00:00 $PY -u v2/step2_candidate_genes.py)
if [ -n "$MODE" ]; then                         # these read only gea_pool.csv; step 3 reads the coding layer (cds_by_content)
  ja=$(sb "$j1" atac 32G 1:00:00 $PY -u v2/layer_atac.py)
  [ "$MODE" = all ] && jc=$(sb "$j1" coding 32G 2:00:00 $PY -u v2/layer_coding.py)
  js=$(sb "$j1" snpvis 32G 1:00:00 $PY -u v2/layer_snp_visibility.py)
fi
[ "$MODE" = layers ] || j3=$(sb $j2${jc:+:$jc} step3 16G 1:00:00 $PY -u v2/step3_functional_ranking.py)
je=$(sb "$j3" expr 32G 2:00:00 $PY -u v2/layer_expression.py)
jl=$(sb "$j3" lit 8G 3:00:00 $PY -u v2/layer_literature.py)
d=$j3${js:+:$js}; jq=$(sb "${d#:}" eqtl 16G 1:00:00 $PY -u v2/layer_eqtl.py)
d=$j3${ja:+:$ja}; jt=$(sbatch $O ${d:+--dependency=afterok:${d#:}} --array=0-7 --cpus-per-task=2 --mem=16G --time=3:00:00 --job-name=tfbs -o $LOG/tfbs_%A_%a.out \
     --wrap "cd $CONV && $PY -u v2/layer_tfbs.py --worker \$SLURM_ARRAY_TASK_ID --nworkers 8")
jm=$(sb $jt tfbsmerge 8G 0:30:00 $PY -u v2/layer_tfbs.py --merge)
dep=$je:$jl:$jq:$jm; [ -n "$js" ] && dep=$dep:$js
j4=$(sb $dep step4 16G 0:30:00 $PY -u v2/step4_merge_evidence.py)
j5=$(sb $j4 step5 8G 0:20:00 $PY -u v2/step5_manifest.py)
echo "KMATE_PANEL=$KMATE_PANEL logs $LOG | step1 ${j1:-skip} step2 ${j2:-skip} step3 ${j3:-skip} | atac ${ja:-skip} coding ${jc:-skip} snpvis ${js:-skip} expr $je lit $jl eqtl $jq tfbs $jt merge $jm | step4 $j4 step5 $j5"
