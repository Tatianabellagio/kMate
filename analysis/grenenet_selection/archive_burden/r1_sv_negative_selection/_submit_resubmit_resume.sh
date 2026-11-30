#!/bin/bash
# Resume of the 2026-10-16 resubmission after `_resubmit_finalize.sh` stopped at its late-table check (the 10-09 freq table
# predated the strata script copying founder call rates from the main table; `_resubmit_check.py --late` now accepts that,
# and passed). The late tables are already rebuilt, so this runs only what finalize had left: the retirement move, then the
# notebook job of `_submit_resubmit_enrich.sh`, unchanged.  Usage: bash _submit_resubmit_resume.sh
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
PY=/global/home/users/tbellg/miniforge3/envs/basic/bin/python
NORM="--account=co_moilab --qos=moilab_htc4_normal --partition=savio4_htc --exclude=n4256.savio4 --nodes=1 --ntasks=1 --cpus-per-task=1"
IDS=logs/resubmit_jobids.txt
F=($(awk '$1!="tables" && $1!~/^(notebooks|finalize|apply)/{print $2}' $IDS))
RT=$(sbatch --parsable $NORM --mem=8G --time=06:00:00 --job-name=rs_retire -o logs/rs_retire_%j.out --wrap="cd $PWD && $PY _resubmit_retire.py")
echo "retire $RT" | tee -a $IDS
NBD=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/notebooks
NB=$(sbatch --parsable $NORM --mem=64G --time=24:00:00 --dependency=afterok:$RT --job-name=rs_notebooks \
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
echo "notebooks $NB" | tee -a $IDS
