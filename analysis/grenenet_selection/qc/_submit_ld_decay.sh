#!/bin/bash
# Run order of the LD-decay figure (paper_figures/ld_decay_panels/ld_decay.{pdf,png}):
#   1. _compute_ld_decay_panels.py --chroms N, one job per chromosome (env kmate)
#        -> qc/results{VSUF}/ld_decay_panels_chrN.csv
#   2. _build_ld_decay_panels_nb.py (env basic, after step 1): notebooks/ld/ld_decay_panels{VSUF}.ipynb + the figure.
# Panel version from KMATE_PANEL (arch3 = default, arch3v2). OUT_DIR=<dir> runs step 1 only, into that directory
# (reproduction checks); it must belong to the panel version (lib.check_version_dir).
#   KMATE_PANEL=arch3v2 bash qc/_submit_ld_decay.sh
set -euo pipefail
G=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection
PANEL=${KMATE_PANEL:-arch3v2}
KPY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
BPY=/global/home/users/tbellg/miniforge3/envs/basic/bin/python
LOG=$G/logs/ld_decay_$PANEL; mkdir -p "$LOG"
SB=(sbatch --parsable --account=co_moilab --partition=savio4_htc --qos=savio_lowprio --export=ALL,KMATE_PANEL=$PANEL)
OD=${OUT_DIR:+--out-dir $OUT_DIR}
arr=$("${SB[@]}" -c 2 --mem=32G -t 6:00:00 -J ld_decay --array=1-5 -o "$LOG/ld_decay_chr%a.log" \
      --wrap "set -e; hostname; $KPY $G/qc/_compute_ld_decay_panels.py --chroms \$SLURM_ARRAY_TASK_ID $OD")
echo "step 1 ($PANEL): $arr"
if [ -z "${OUT_DIR:-}" ]; then
  nb=$("${SB[@]}" -c 2 --mem=8G -t 0:30:00 -J ld_nb --dependency=afterok:$arr -o "$LOG/ld_nb.log" \
       --wrap "set -e; hostname; $BPY $G/qc/_build_ld_decay_panels_nb.py")
  echo "step 2 ($PANEL): $nb"
fi
