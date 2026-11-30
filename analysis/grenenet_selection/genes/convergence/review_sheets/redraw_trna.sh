#!/bin/bash
# AT3G18952 only: its neighbours.csv has false zeros in two columns because no rivals.csv exists for a tRNA; blank them in place, redraw, rebuild the merge.
export KMATE_PANEL=arch3v2
F=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes/candidates/120_AT3G18952
/global/home/users/tbellg/miniforge3/envs/kmate/bin/python -I -c "
import csv, sys
p = sys.argv[1]; R = list(csv.DictReader(open(p))); h = list(R[0])
for r in R: r['hap_vars_in_gene'] = r['tx_divergence'] = ''
w = csv.DictWriter(open(p, 'w', newline=''), h); w.writeheader(); w.writerows(R)
print('blanked', len(R))" $F/neighbours.csv
touch $F/evidence_AT3G18952.py
if /global/home/users/tbellg/miniforge3/envs/kmate/bin/python -u $F/evidence_AT3G18952.py && [ $F/evidence.png -nt $F/evidence_AT3G18952.py ] && [ $F/evidence.pdf -nt $F/evidence_AT3G18952.py ]; then
  cp -f $F/evidence.pdf $F/evidence.png /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes/unranked/120_AT3G18952/; echo "== SHEET_OK"
else echo "!!! SHEET_FAILED"; fi
/global/home/users/tbellg/miniforge3/envs/kmate/bin/python -u /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes/convergence/review_sheets/merge_sheets.py
