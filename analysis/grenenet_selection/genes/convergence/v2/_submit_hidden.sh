#!/bin/bash
# Hidden-variant candidate list: re-scan SNP peaks (rep_col) -> hidden pool -> the v2 pipeline on it (V2_DIR) -> finalize.
# Writes only into results{VSUF}/snp_peak_hidden_variants/ (+ v2_hidden/); the production v2 list is untouched.
# Panel: KMATE_PANEL (default arch3v2) picks results{VSUF}/ and is exported to every job.
# arch3v2: NOT runnable yet -- the scan (snp_peak_hidden_variants.py, not panel-aware) reads the arch3 pre-floor LFMM run
# (multiaxis/_superseded_pre_cr50/lfmm) and the arch3 panel; there is no arch3v2 pre-floor run. hidden_pool.py ->
# hidden_finalize.py are panel-aware and would run on an arch3v2 scan output.
set -euo pipefail
export KMATE_PANEL=${KMATE_PANEL:-arch3v2}
case "$KMATE_PANEL" in arch3) VS="";; arch3v2) VS="_arch3v2";; *) echo "KMATE_PANEL must be arch3 or arch3v2"; exit 1;; esac
if [ "$KMATE_PANEL" != arch3 ]; then echo "hidden-variant scan has no $KMATE_PANEL input (see header); refusing"; exit 1; fi
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
CONV=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes/convergence
V2MAIN=$CONV/results$VS/candidate_list_v2_events_cr50
export V2_DIR=$CONV/results$VS/snp_peak_hidden_variants/v2_hidden
LOG=/global/scratch/projects/fc_moilab/tbellg/kmate/logs/v2_hidden$VS; mkdir -p $LOG $V2_DIR
# reuse the NCBI and Pfam caches of the production list (read-only copies; same queries)
for f in _literature_ncbi_cache.json coding_pfam_cache.json; do [ -e $V2_DIR/$f ] || cp $V2MAIN/$f $V2_DIR/; done
O="--account=co_moilab --partition=savio4_htc --qos=moilab_htc4_normal --export=ALL --parsable"
sb() { local dep=$1 name=$2 mem=$3 t=$4; shift 4; sbatch $O ${dep:+--dependency=afterok:$dep} --cpus-per-task=2 --mem=$mem --time=$t \
       --job-name=$name -o $LOG/${name}_%j.out --wrap "cd $CONV && $*"; }
j0=$(sb "" scan 48G 4:00:00 $PY -u v2/snp_peak_hidden_variants.py)
j1=$(sb $j0 pool 32G 1:00:00 $PY -u v2/hidden_pool.py)
j2=$(sb $j1 step2 16G 1:00:00 $PY -u v2/step2_candidate_genes.py)
j3=$(sb $j2 step3 16G 1:00:00 $PY -u v2/step3_functional_ranking.py)
ja=$(sb $j3 atac 32G 1:00:00 $PY -u v2/layer_atac.py)
jc=$(sb $j3 coding 32G 2:00:00 $PY -u v2/layer_coding.py)
js=$(sb $j3 snpvis 32G 1:00:00 $PY -u v2/layer_snp_visibility.py)
je=$(sb $j3 expr 32G 2:00:00 $PY -u v2/layer_expression.py)
jl=$(sb $j3 lit 8G 3:00:00 $PY -u v2/layer_literature.py)
jt=$(sbatch $O --dependency=afterok:$ja --array=0-7 --cpus-per-task=2 --mem=16G --time=3:00:00 --job-name=tfbs -o $LOG/tfbs_%A_%a.out \
     --wrap "cd $CONV && $PY -u v2/layer_tfbs.py --worker \$SLURM_ARRAY_TASK_ID --nworkers 8")
jm=$(sb $jt tfbsmerge 8G 0:30:00 $PY -u v2/layer_tfbs.py --merge)
j4=$(sb $jc:$js:$je:$jl:$jm step4 16G 0:30:00 V2_OUT=$V2_DIR $PY -u v2/step4_merge_evidence.py)
j5=$(sb $j4 finalize 8G 0:20:00 $PY -u v2/hidden_finalize.py)
echo "scan $j0 pool $j1 step2 $j2 step3 $j3 | atac $ja coding $jc snpvis $js expr $je lit $jl tfbs $jt merge $jm | step4 $j4 finalize $j5"
