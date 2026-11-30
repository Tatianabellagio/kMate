#!/bin/bash
# Data for genes/convergence/_build_gea_hit_landscape_nb.py sections 2b and 2e, for the panel version KMATE_PANEL
# (default arch3v2; outputs in results{VSUF}/), then the notebook itself:
#   gea_region_baseline.py                          -> gea_region_{checkA,baseline}.csv
#   gea_promoter_regulatory.py build / tfbs / test  -> gea_{sv,smallindel}_regulatory_{universe,units,tests}.csv
#   _build_gea_hit_landscape_nb.py                  -> notebooks/lfmm/gea_hit_landscape{VSUF}.ipynb
# Input: results{VSUF}/gea_hit_landscape.csv.gz (gea_hit_landscape_data.py, step 6 of the GEA).
# Usage, from this folder (login node is fine, it only submits):  bash _submit_gea_promoter_regulatory.sh
set -euo pipefail
cd "$(dirname "$(readlink -f "$0")")"
export KMATE_PANEL=${KMATE_PANEL:-arch3v2}
mkdir -p logs
KM=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
BA=/global/home/users/tbellg/miniforge3/envs/basic/bin/python
S="sbatch --parsable --account=co_moilab --partition=savio4_htc --qos=moilab_htc4_normal --export=ALL"
NW_SV=40; NW_SI=150
base=$($S --job-name=gea_reg_base --cpus-per-task=2 --mem=32G --time=2:00:00 -o logs/gea_region_baseline_%j.out \
       --wrap "$KM gea_region_baseline.py")
b_sv=$($S --job-name=gea_reg_b_sv --cpus-per-task=2 --mem=24G --time=1:00:00 -o logs/gea_promreg_build_sv_%j.out \
       --wrap "$KM gea_promoter_regulatory.py build sv")
b_si=$($S --job-name=gea_reg_b_si --cpus-per-task=2 --mem=32G --time=1:00:00 -o logs/gea_promreg_build_si_%j.out \
       --wrap "$KM gea_promoter_regulatory.py build smallindel")
# motif scans: array jobs, one worker per task (about 2.5 h per SV worker, ~600 units; small indels ~960 units each)
t_sv=$($S --job-name=gea_reg_t_sv --dependency=afterok:$b_sv --array=0-$((NW_SV - 1)) --cpus-per-task=1 --mem=4G \
       --time=6:00:00 -o logs/gea_promreg_tfbs_sv_%A_%a.out \
       --wrap "$KM gea_promoter_regulatory.py tfbs sv \$SLURM_ARRAY_TASK_ID $NW_SV")
t_si=$($S --job-name=gea_reg_t_si --dependency=afterok:$b_si --array=0-$((NW_SI - 1)) --cpus-per-task=1 --mem=4G \
       --time=8:00:00 -o logs/gea_promreg_tfbs_si_%A_%a.out \
       --wrap "$KM gea_promoter_regulatory.py tfbs smallindel \$SLURM_ARRAY_TASK_ID $NW_SI")
x_sv=$($S --job-name=gea_reg_x_sv --dependency=afterok:$t_sv --cpus-per-task=2 --mem=24G --time=1:00:00 \
       -o logs/gea_promreg_test_sv_%j.out --wrap "$KM gea_promoter_regulatory.py test sv")
x_si=$($S --job-name=gea_reg_x_si --dependency=afterok:$t_si --cpus-per-task=2 --mem=32G --time=1:00:00 \
       -o logs/gea_promreg_test_si_%j.out --wrap "$KM gea_promoter_regulatory.py test smallindel")
nb=skipped
if [ "${SKIP_NB:-0}" != 1 ]; then      # SKIP_NB=1: data only
  nb=$($S --job-name=gea_landscape_nb --dependency=afterok:$base:$x_sv:$x_si --cpus-per-task=2 --mem=48G --time=2:00:00 \
       -o logs/gea_hit_landscape_nb_%j.out --wrap "$BA _build_gea_hit_landscape_nb.py")
fi
echo "KMATE_PANEL=$KMATE_PANEL baseline $base | build $b_sv $b_si | tfbs $t_sv $t_si | test $x_sv $x_si | notebook $nb"
