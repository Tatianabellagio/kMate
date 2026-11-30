#!/bin/bash
# The burden-model resubmission of 2026-10-16: every fix in RESUBMIT_TODO.md, refitted once.
#   fix 1  SNP coding burden as a count (R default SNP_SCALE = BURDEN_MODE; `_sv_burden_main_perm_count.py`,
#          `_burden_founder_table.py` and the notebook conversions follow)
#   fix 2  equal-size refits of model 1 by the method of model 2: exactly 1,243 events per location (UTR), drawn
#          without replacement through the class builder (`_sv_burden_cargo_thin.py all6`), 24 seeds
#   fix 3  78 long-read founders, not 80: master founder table, burden tables, onestage_all/long.csv (the `cactus`
#          covariate) and every class table rebuilt (`_resubmit_tables.sh`, checked by `_resubmit_check.py`)
#
#   T     (one job, normal QOS)  `_resubmit_tables.sh`                                          everything depends on it
#   FITS  `_resubmit_fit.sh <arm>`, count burdens, minor alleles, the reported settings:
#         model 1: reported (9 tasks), frequency rare / common, size < / >= 500 bp, size 3 bins, long-read / short-read,
#                  Cactus private strata, 11 tail trims, call-rate floors 0.7 / 0.5, call-rate tier x (density, size),
#                  24 equal-size refits; cds2 (coding vs the rest)
#         model 2: reported (15), long-read / short-read, 24 equal-size refits (334 per class); 12 six-location variants
#         model 3: reported (21)
#         permutation nulls (1,000 garden-temperature permutations): models 1, 2, 3, cds2
#         main effects, Freedman-Lane permutation + residual bootstrap (20,000): models 1, 2, 3 (after their fits)
#         TE-label shuffle of model 2: tables (500 seeds), then the fits
#   NB    (after every fit, afterany) job-state summary, model registry, the count notebooks, burden_draft (in place)
# Reported and short fits on moilab_htc4_normal; the permutation / shuffle / variant arrays on the free preemptible lane
# (savio_lowprio, requeued). n4256.savio4 excluded (RESUBMIT_TODO rules).
# Usage (from r1_sv_negative_selection, any node): bash _submit_resubmit.sh   -> job ids in logs/resubmit_jobids.txt
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
PY=/global/home/users/tbellg/miniforge3/envs/basic/bin/python
NORM="--account=co_moilab --qos=moilab_htc4_normal --partition=savio4_htc --exclude=n4256.savio4 --nodes=1 --ntasks=1 --cpus-per-task=1"
LOWP="--account=co_moilab --qos=savio_lowprio --requeue --exclude=n4256.savio4 --nodes=1 --ntasks=1 --cpus-per-task=1"
IDS=logs/resubmit_jobids.txt; : > $IDS
log() { echo "$1 $2" | tee -a $IDS; }

T=$(sbatch --parsable $NORM --mem=96G --time=08:00:00 --job-name=rs_tables -o logs/rs_tables_%j.out _resubmit_tables.sh)
log tables $T

F=()
n=0
arm() {   # arm <name> <array range> <lane: norm|low> <time> [dependency]
  local opts part id
  if [ "$3" = norm ]; then opts="$NORM"; else
    part=savio4_htc; [ $(( n % 2 )) -eq 1 ] && part=savio3_htc; n=$(( n + 1 )); opts="$LOWP --partition=$part"; fi
  id=$(sbatch --parsable $opts --mem=24G --time=$4 --array=$2 --dependency=${5:-afterok:$T} \
       --job-name=rs_${1%%:*} -o "logs/rs_${1//:/_}_%A_%a.out" _resubmit_fit.sh "$1")
  F+=("$id"); log "$1" "$id"
}
# ---- model 1 ----
arm m1          0-8   norm 12:00:00; M1=${F[-1]}
arm m1_freq     0-9   norm 12:00:00
arm m1_size2    0-9   norm 12:00:00
arm m1_size3    0-10  norm 12:00:00
arm m1_cactus   0-8   norm 12:00:00
arm m1_short    0-8   norm 12:00:00
arm m1_priv     0-10  low  12:00:00
arm m1_trim     0-10  norm 12:00:00
arm m1_cr70     0-8   low  12:00:00
arm m1_cr50     0-8   low  12:00:00
arm m1_tier     0-9   low  12:00:00
arm m1_tierdens 0-11  low  12:00:00
arm m1_tiersize 0-11  low  12:00:00
arm m1_thin     1-24  norm 08:00:00
arm cds2        0-4   low  12:00:00
# ---- model 2 ----
arm m2          0-14  norm 12:00:00; M2=${F[-1]}
arm m2_cactus   0-14  norm 12:00:00
arm m2_short    0-14  norm 12:00:00
arm m2_thin     1-24  norm 08:00:00
for v in cargo11:cargo11_loc6:16 cargo11n:cargo11n_loc6:16 cargo12f:cargo12f_loc6:17 cargo12s:cargo12s_loc6:17 \
         cargo11z:cargo11z_loc6:16 cargo12z:cargo12z_loc6:17 size10:size10_loc6:15 cdssz10:cdssz10_loc6:15 \
         cargo12c:cont_loc6:17 cargo11c:cont_loc6:16 cargo12r:frame_loc6:17 cargo14r:frame3_loc6:19; do
  arm "v_${v%:*}" 0-$(( ${v##*:} - 1 )) low 12:00:00
done
# ---- model 3 ----
arm m3          0-20  norm 12:00:00; M3=${F[-1]}
# ---- permutation nulls ----
for p in perm_all6 perm_cargo12t perm_gte18 perm_cds2; do arm $p 0-99 low 12:00:00; done
# ---- main effects (need the reported fit's REML coefficients and variance components) ----
for x in all6:$M1 cargo12t:$M2 gte18:$M3; do
  id=$(sbatch --parsable $NORM --mem=8G --time=04:00:00 --dependency=afterok:${x#*:} --job-name=rs_mainperm_${x%%:*} \
       -o logs/rs_mainperm_${x%%:*}_%j.out --wrap="cd $PWD && $PY _sv_burden_main_perm_count.py ${x%%:*} 20000")
  F+=("$id"); log mainperm_${x%%:*} $id
done
# ---- TE-label shuffle of model 2 ----
SB=$(sbatch --parsable $NORM --mem=32G --time=06:00:00 --dependency=afterok:$T --job-name=rs_teshuf_build \
     -o logs/rs_teshuf_build_%j.out --wrap="cd $PWD && $PY _sv_burden_class_build.py --loc6 --shuffle 500")
F+=("$SB"); log teshuf_build $SB
arm teshuf 0-100 low 12:00:00 afterok:$SB

# ---- notebooks, after every fit ----
ALL=$(IFS=:; echo "${F[*]}")
NBD=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/notebooks
NB=$(sbatch --parsable $NORM --mem=64G --time=24:00:00 --dependency=afterany:$ALL --job-name=rs_notebooks \
     -o logs/rs_notebooks_%j.out --wrap="cd $PWD
echo '== job states (anything not COMPLETED is a fit the notebooks will NOT have refreshed)'
sacct -j $(IFS=,; echo "${F[*]}") -X -n -o JobID%22,JobName%28,State%14 | awk '\$3 != \"COMPLETED\"' | tee logs/rs_not_completed.txt
echo \"\$(wc -l < logs/rs_not_completed.txt) tasks not COMPLETED\"
$PY _collect_model_registry.py > logs/rs_registry.log 2>&1 || echo 'registry FAILED'
for b in _build_sv_burden_model_nb.py _build_sv_burden_callrate_nb.py _build_sv_burden_cargo_nb.py _build_sv_burden_cds_vs_rest_nb.py \
         _build_sv_burden_size_vs_te_nb.py _build_sv_burden_size_nb.py _build_sv_burden_frame_nb.py _build_sv_burden_te_gene_nb.py; do
  BURDEN_MODE=count $PY \$b > logs/rs_nb_\${b%.py}.log 2>&1 && echo \"ok \$b\" || echo \"FAILED \$b\"
done
cd $NBD && /global/home/users/tbellg/miniforge3/envs/basic/bin/jupyter-nbconvert --to notebook --execute --inplace \
  --ExecutePreprocessor.kernel_name=basic --ExecutePreprocessor.timeout=3600 burden_draft.ipynb \
  > $PWD/logs/rs_nb_burden_draft.log 2>&1 && echo 'ok burden_draft' || echo 'FAILED burden_draft'")
log notebooks $NB
echo "submitted $(( ${#F[@]} + 2 )) jobs; ids in $IDS"
