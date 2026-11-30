#!/bin/bash
#SBATCH --job-name=ALA6
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=2:00:00
# ALA6's missing panels (2026-10-31, the audit of this folder), its evidence sheet with every panel forced on, and all_evidence.pdf, which binds
# the sheet and every other panel in this folder into one file. The sheet it replaces is kept in old_2026-10-31/.
FOLDER=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes/top_candidates/top_top_candidates/001_ALA6
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
PB=/global/home/users/tbellg/miniforge3/envs/basic/bin/python
export KMATE_PANEL=arch3v2
mkdir -p $FOLDER/old_2026-10-31
[ -e $FOLDER/old_2026-10-31/evidence.pdf ] || cp -p $FOLDER/evidence.pdf $FOLDER/evidence.png $FOLDER/candidate.json $FOLDER/old_2026-10-31/
$PY -I - $FOLDER/candidate.json <<'EOF'
import json, sys
c = json.load(open(sys.argv[1])); c["evidence_force"] = ["stress", "expression", "flowering", "drought"]
json.dump(c, open(sys.argv[1], "w"), indent=1)
EOF
cd $FOLDER/../../../convergence
for step in "$PB -u drought_forest.py ALA6" "$PY -u neighbour_expression_figure.py $FOLDER" "$PY -u top_snp_ld.py $FOLDER" "$PY -u $FOLDER/selcoef_ALA6.py"; do
    echo "=== $step"; $step || echo "!!! FAILED: $step"
done
echo "=== evidence sheet"; $PY -u $FOLDER/evidence_ALA6.py || echo "!!! FAILED: evidence"
cd $FOLDER
order="evidence selection_coef garden_change grid ribbon ribbon_width manhattan_axes locus locus_zoom locus_nocall expr neighbour_expression atlas cold_expression drought flowering atac atac_slide dapseq cargo"
$PY -I - $order <<'EOF'
import os, sys
import pypdf
w = pypdf.PdfWriter(); missing = []
for k in sys.argv[1:]:
    f = f"{k}.pdf"
    if os.path.exists(f):
        w.append(f, outline_item=k)
    else:
        missing.append(k)
w.write("all_evidence.pdf"); print("all_evidence.pdf: pages", len(w.pages), "missing", missing)
EOF
ls -la --time-style=long-iso all_evidence.pdf evidence.pdf drought.pdf neighbour_expression.pdf selection_coef.pdf top_snp_ld.txt 2>&1 | cut -c20-
