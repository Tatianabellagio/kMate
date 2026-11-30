#!/bin/bash
# Redraw one sheet without the forced stress panel: the gene has no atlas.csv (no ATH1 probe or no data), so forcing it draws an empty box.
# Paths in no_atlas_folders.txt, relative to genes/. A catalog folder's sheet is copied to unranked/, as in one_sheet.sbatch. Nothing moves.
G=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes
HERE=$G/convergence/review_sheets
P=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $HERE/no_atlas_folders.txt); D=${P##*/}; SYM=${D#*_}; F=$G/$P
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
export KMATE_PANEL=arch3v2
echo "##### $P $(hostname)"
$PY -I - "$F/candidate.json" <<'EOF'
import json, sys
c = json.load(open(sys.argv[1]))
c["evidence_force"] = [k for k in c.get("evidence_force", []) if k != "stress"]
json.dump(c, open(sys.argv[1], "w"), indent=1)
EOF
touch $F/evidence_$SYM.py
if $PY -u $F/evidence_$SYM.py && [ $F/evidence.pdf -nt $F/evidence_$SYM.py ] && [ $F/evidence.png -nt $F/evidence_$SYM.py ]; then
    case $P in candidates/*) cp -f $F/evidence.pdf $F/evidence.png $G/unranked/$D/;; esac
    echo "== SHEET_OK $P"
else
    echo "!!! SHEET_FAILED $P"
fi
