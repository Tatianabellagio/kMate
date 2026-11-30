#!/bin/bash
# The PanGenie accuracy benchmark (README.md), every step in order, for one panel version:
#   [KMATE_PANEL=arch3] bash run.sh       (default arch3v2, the production panel since 2026-10-22; outputs of arch3v2 carry "_arch3v2")
# Only submits jobs (login or compute node). The last step re-executes the notebook that draws the paper figure
# (notebooks/panel_description/pangenie_accuracy_events.ipynb); it writes paper_figures/ only for its PAPER_PANEL.
set -euo pipefail
cd "$(dirname "$0")"
PANEL=${KMATE_PANEL:-arch3v2}
case $PANEL in arch3|arch3v2) ;; *) echo "KMATE_PANEL must be arch3 or arch3v2" >&2; exit 1;; esac
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
NB=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/notebooks/panel_description/pangenie_accuracy_events.ipynb
JUP=/global/home/users/tbellg/miniforge3/envs/basic/bin/jupyter
N=$(($(wc -l < /global/scratch/projects/fc_moilab/tbellg/kmate/panel/pangenie_genotyping/data/trueloo_founders.tsv) - 1))
mkdir -p logs
R="--parsable --account=co_moilab --partition=savio4_htc --qos=savio_lowprio --chdir=$PWD"
R="$R --export=ALL,KMATE_PANEL=$PANEL,PYTHONDONTWRITEBYTECODE=1"
# 1. per chromosome: catalogue -> atomic map, the panel's long-read truth, GraphBuilder-skipped mask (_cache_<panel>/)
a=$(sbatch $R --array=1-5 --cpus-per-task=2 --mem=16G --time=3:00:00 --job-name=pga_prep_$PANEL \
      --output=logs/prep_${PANEL}_%a.log --wrap="$PY -u score_loo_arch3.py prepare \$SLURM_ARRAY_TASK_ID")
# 2. carriers and call rate of every panel record and SV event (_cache_<panel>/records_chr*.npz, event_stats*.csv)
b=$(sbatch $R --dependency=afterok:$a --cpus-per-task=2 --mem=64G --time=2:00:00 --job-name=pga_records_$PANEL \
      --output=logs/records_${PANEL}_%j.log --wrap="$PY -u panel_record_stats.py")
# 3. every founder: scores/, events/, freq/, filters/, false_calls/
c=$(sbatch $R --dependency=afterok:$b --array=1-$N --cpus-per-task=2 --mem=24G --time=2:00:00 --job-name=pga_score_$PANEL \
      --output=logs/score_${PANEL}_%a.log --wrap="bash _score_founder.sh \$SLURM_ARRAY_TASK_ID")
# 4. the notebook (paper figure + working analysis); private IPYTHONDIR: the shared IPython history database, locked by
#    interactive kernels, made a kernel die on start. Do not run two panel versions at once: both rewrite the notebook.
d=$(sbatch $R --dependency=afterok:$c --cpus-per-task=2 --mem=32G --time=1:00:00 --job-name=pga_nb_$PANEL \
      --output=logs/notebook_${PANEL}_%j.log --wrap="export IPYTHONDIR=\$(mktemp -d); $JUP nbconvert --to notebook --execute --inplace --ExecutePreprocessor.timeout=3600 --ExecutePreprocessor.kernel_name=basic $NB")
echo "KMATE_PANEL=$PANEL: prepare $a -> records $b -> $N founders $c -> notebook $d"
