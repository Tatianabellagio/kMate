#!/bin/bash
# Second half of the 2026-10-16 resubmission, added while `_submit_resubmit.sh`'s fits were running:
#   ENRICH  the enrichment notebook's arms (`_resubmit_fit_enrich.sh`): share and basis parameterisations, their 24
#           equal-size refits (the 1,243-event draws of model 1), leave-one-garden-out, garden subsets, robustness battery
#   FIN     (after every fit of both halves, afterany) `_resubmit_finalize.sh`: late call-rate / strata tables, then
#           everything not rewritten moves to results/sv_adaptive/_retired_2026-10-16/
#   NB      (after FIN) job-state summary, model registry, every count notebook incl. enrichment, burden_draft (in place)
# Replaces the first half's notebook job, which is cancelled here. Usage: bash _submit_resubmit_enrich.sh
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
PY=/global/home/users/tbellg/miniforge3/envs/basic/bin/python
NORM="--account=co_moilab --qos=moilab_htc4_normal --partition=savio4_htc --exclude=n4256.savio4 --nodes=1 --ntasks=1 --cpus-per-task=1"
LOWP="--account=co_moilab --qos=savio_lowprio --requeue --exclude=n4256.savio4 --nodes=1 --ntasks=1 --cpus-per-task=1"
IDS=logs/resubmit_jobids.txt
log() { echo "$1 $2" | tee -a $IDS; }
OLDNB=$(awk '$1=="notebooks"{print $2}' $IDS); [ -n "$OLDNB" ] && scancel $OLDNB && sed -i "s/^notebooks $OLDNB$/notebooks_cancelled $OLDNB/" $IDS
F=($(awk '$1!="tables" && $1!~/^notebooks/{print $2}' $IDS))     # every job of the first half
n=0
arm() {   # arm <name> <array range> <lane: norm|low> <time>
  local opts part id
  if [ "$3" = norm ]; then opts="$NORM"; else
    part=savio4_htc; [ $(( n % 2 )) -eq 1 ] && part=savio3_htc; n=$(( n + 1 )); opts="$LOWP --partition=$part"; fi
  id=$(sbatch --parsable $opts --mem=24G --time=$4 --array=$2 \
       --job-name=rs_$1 -o "logs/rs_$1_%A_%a.out" _resubmit_fit_enrich.sh "$1")
  F+=("$id"); log "$1" "$id"
}
arm e_share  0-17  norm 08:00:00
arm e_basis  0-17  norm 08:00:00
arm e_thin   1-24  norm 12:00:00
arm e_logo   0-61  low  08:00:00
arm e_gsub   0-9   low  08:00:00
arm e_robust 0-107 low  08:00:00
# wait only on jobs Slurm still holds: a dependency on a job already finished and purged is refused
LIVEQ=$(squeue -u $USER -h -o %F | sort -u); W=()
for id in "${F[@]}"; do grep -qx "$id" <<< "$LIVEQ" && W+=("$id"); done
ALL=$(IFS=:; echo "${W[*]}")
FIN=$(sbatch --parsable $NORM --mem=96G --time=12:00:00 ${ALL:+--dependency=afterany:$ALL} --job-name=rs_finalize \
      -o logs/rs_finalize_%j.out _resubmit_finalize.sh)
log finalize $FIN
NBD=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/notebooks
NB=$(sbatch --parsable $NORM --mem=64G --time=24:00:00 --dependency=afterok:$FIN --job-name=rs_notebooks \
     -o logs/rs_notebooks_%j.out --wrap="cd $PWD
echo '== job states (anything not COMPLETED is a fit whose old output was retired, so its notebook cell fails loudly)'
sacct -j $(IFS=,; echo "${F[*]}") -X -n -o JobID%22,JobName%28,State%14 | awk '\$3 != \"COMPLETED\"' | tee logs/rs_not_completed.txt
echo \"\$(wc -l < logs/rs_not_completed.txt) tasks not COMPLETED\"
$PY _collect_model_registry.py > logs/rs_registry.log 2>&1 && echo 'ok registry' || echo 'FAILED registry'
for b in _build_sv_burden_model_nb.py _build_sv_burden_callrate_nb.py _build_sv_burden_cargo_nb.py _build_sv_burden_cds_vs_rest_nb.py \
         _build_sv_burden_enrichment_nb.py _build_sv_burden_size_vs_te_nb.py _build_sv_burden_size_nb.py _build_sv_burden_frame_nb.py \
         _build_sv_burden_te_gene_nb.py; do
  BURDEN_MODE=count $PY \$b > logs/rs_nb_\${b%.py}.log 2>&1 && echo \"ok \$b\" || echo \"FAILED \$b\"
done
cd $NBD && /global/home/users/tbellg/miniforge3/envs/basic/bin/jupyter-nbconvert --to notebook --execute --inplace \
  --ExecutePreprocessor.kernel_name=basic --ExecutePreprocessor.timeout=3600 burden_draft.ipynb \
  > $PWD/logs/rs_nb_burden_draft.log 2>&1 && echo 'ok burden_draft' || echo 'FAILED burden_draft'")
log notebooks $NB
echo "submitted; ids in $IDS"
