#!/bin/bash
# One unranked gene: fork its evidence script from 068_HIP1 in its catalog folder, force every panel on, run the per-candidate panels (a failed
# panel is logged, not fatal), draw the sheet, then copy evidence.{pdf,png} to genes/unranked/<folder>/. Nothing moves; ranking is the user's.
G=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes
HERE=$G/convergence/review_sheets
D=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $HERE/review_folders.txt); SYM=${D#*_}
FOLDER=$G/candidates/$D
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
PB=/global/home/users/tbellg/miniforge3/envs/basic/bin/python
export KMATE_PANEL=arch3v2
echo "##### $D $(hostname)"
$PY -I - "$G/top_candidates/top_top_candidates/068_HIP1/evidence_HIP1.py" "$FOLDER" "$SYM" "$D" "$G/convergence/results/drought_meta.csv" <<'EOF'
import csv, json, sys
base, f, sym, d, meta = sys.argv[1:]
s = open(base).read().replace("    _STACK[\"lower_y\"] = ys[2] + 0.2 if CG else ys[2]    # HIP1:", "    _STACK[\"lower_y\"] = ys[2] + 0.2 if CG else ys[2]    # from the HIP1 sheet:")
open(f"{f}/evidence_{sym}.py", "w").write(s.replace("068_HIP1", d).replace("HIP1", sym))
c = json.load(open(f"{f}/candidate.json"))
c["evidence_force"] = ["stress", "expression", "flowering", "drought"]
m = {r["gene"]: r for r in csv.DictReader(open(meta))}
if not m.get(c.get("gene"), {}).get("lo_bp"):                       # not in the VanBuren compendium: a forced drought panel crashes the sheet
    c["evidence_force"].remove("drought"); print("no drought data, panel not forced")
json.dump(c, open(f"{f}/candidate.json", "w"), indent=1)
EOF
cd $G/convergence
# dapseq_binding, drought_forest and plot_axes_manhattan find a gene's folder by name, and genes/unranked comes first. Give them a
# candidate.json there for the run, then take it and their outputs back to the catalog folder, so unranked only gains the sheet.
U=$G/unranked/$D
cp -f $FOLDER/candidate.json $U/candidate.json
for step in "$PY -u atlas_expression.py $FOLDER" "$PY -u dubin_cold_expression.py $FOLDER" "$PB -u drought_forest.py $SYM" \
            "$PY -u dapseq_binding.py query $SYM" "$PY -u flowering_time_test.py $FOLDER" "$PY -u plot_axes_manhattan.py $SYM"; do
    echo "=== $step"; $step || echo "!!! FAILED: $step"
done
rm -f $U/candidate.json
for f in $U/dapseq* $U/drought* $U/manhattan_axes*; do [ -e "$f" ] && mv -f "$f" $FOLDER/; done
ls $U
echo "=== evidence sheet"
# the script catches a figure's exception and exits 0, so only files newer than the fork count as a sheet
touch $FOLDER/evidence_$SYM.py
if $PY -u $FOLDER/evidence_$SYM.py && [ $FOLDER/evidence.pdf -nt $FOLDER/evidence_$SYM.py ] && [ $FOLDER/evidence.png -nt $FOLDER/evidence_$SYM.py ]; then
    cp -f $FOLDER/evidence.pdf $FOLDER/evidence.png $G/unranked/$D/ && echo "== SHEET_OK $D"
else
    echo "!!! SHEET_FAILED $D"
fi
