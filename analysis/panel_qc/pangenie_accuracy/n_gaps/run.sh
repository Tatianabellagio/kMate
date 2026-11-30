#!/bin/bash
# Tables for notebooks/panel_description/pangenie_n_gaps_flc.ipynb, then the notebook. Run from this directory on a login
# or compute node (it only submits): bash run.sh
set -euo pipefail
cd "$(dirname "$0")"
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
R="--account=co_moilab --partition=savio4_htc --qos=savio_lowprio --chdir=$PWD"
a=$(sbatch --parsable $R --cpus-per-task=4 --mem=160G --time=6:00:00 --job-name=ngap_inv --output=logs/inventory_%j.out --wrap="$PY -u n_gaps_data.py inventory")
b=$(sbatch --parsable $R --cpus-per-task=2 --mem=64G --time=2:00:00 --job-name=ngap_flc --output=logs/flc_%j.out --wrap="$PY -u n_gaps_data.py flc")
c=$(sbatch --parsable $R --cpus-per-task=4 --mem=96G --time=4:00:00 --job-name=ngap_loo5 --output=logs/loo_chr5_%j.out --wrap="$PY -u n_gaps_data.py loo_chr5")
e=$(sbatch --parsable $R --cpus-per-task=2 --mem=96G --time=2:00:00 --job-name=ngap_panels --output=logs/panels_%j.out --wrap="$PY -u n_gaps_data.py panels")
d=$(sbatch --parsable $R --cpus-per-task=8 --mem=180G --time=6:00:00 --array=1-5 --job-name=ngap_trim --output=logs/loo_trimmed_%a.out --wrap="$PY -u n_gaps_data.py loo_trimmed \$SLURM_ARRAY_TASK_ID")
sbatch --parsable $R --cpus-per-task=2 --mem=32G --time=1:00:00 --dependency=afterok:$a:$b:$c:$d:$e --job-name=ngap_nb --output=logs/notebook_%j.out \
  --wrap="/global/home/users/tbellg/miniforge3/envs/basic/bin/python -u _build_n_gaps_nb.py"
echo "submitted: inventory $a, flc $b, loo_chr5 $c, panels $e, loo_trimmed $d -> notebook"
