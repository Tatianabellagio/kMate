#!/bin/bash
# One gene already placed in top_candidates/ or ranked/ (paths in placed_folders.txt, relative to genes/): fork its evidence script from 068_HIP1 in its
# own folder, force every panel on, run the per-candidate panels (a failed panel is logged, not fatal), draw the sheet there. Nothing moves.
G=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes
HERE=$G/convergence/review_sheets
P=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $HERE/placed_folders.txt); D=${P##*/}; SYM=${D#*_}
FOLDER=$G/$P
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
PB=/global/home/users/tbellg/miniforge3/envs/basic/bin/python
export KMATE_PANEL=arch3v2
echo "##### $P $(hostname)"
$PY -I - "$G/top_candidates/top_top_candidates/068_HIP1/evidence_HIP1.py" "$FOLDER" "$SYM" "$D" "$G/convergence/results/drought_meta.csv" <<'EOF'
import csv, json, sys
base, f, sym, d, meta = sys.argv[1:]
s = open(base).read().replace("    _STACK[\"lower_y\"] = ys[2] + 0.2 if CG else ys[2]    # HIP1:", "    _STACK[\"lower_y\"] = ys[2] + 0.2 if CG else ys[2]    # from the HIP1 sheet:")
open(f"{f}/evidence_{sym}.py", "w").write(s.replace("068_HIP1", d).replace("HIP1", sym))
c = json.load(open(f"{f}/candidate.json"))
force = set(c.get("evidence_force", [])) | {"stress", "expression", "flowering", "drought"}
m = {r["gene"]: r for r in csv.DictReader(open(meta))}
if not m.get(c.get("gene"), {}).get("lo_bp"):                       # not in the VanBuren compendium: a forced drought panel crashes the sheet
    force.discard("drought"); print("no drought data, panel not forced")
c["evidence_force"] = sorted(force)
json.dump(c, open(f"{f}/candidate.json", "w"), indent=1)
EOF
cd $G/convergence
for step in "$PY -u atlas_expression.py $FOLDER" "$PY -u dubin_cold_expression.py $FOLDER" "$PB -u drought_forest.py $SYM" \
            "$PY -u dapseq_binding.py query $SYM" "$PY -u flowering_time_test.py $FOLDER" "$PY -u plot_axes_manhattan.py $SYM"; do
    echo "=== $step"; $step || echo "!!! FAILED: $step"
done
echo "=== evidence sheet"
# the script catches a figure's exception and exits 0, so only files newer than the fork count as a sheet
if $PY -u $FOLDER/evidence_$SYM.py && [ $FOLDER/evidence.pdf -nt $FOLDER/evidence_$SYM.py ] && [ $FOLDER/evidence.png -nt $FOLDER/evidence_$SYM.py ]; then
    echo "== SHEET_OK $P"
else
    echo "!!! SHEET_FAILED $P"
fi
