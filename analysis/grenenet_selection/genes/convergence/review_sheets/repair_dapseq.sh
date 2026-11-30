#!/bin/bash
# Redo the DAP-seq row and the sheet for genes whose row the parallel run overwrote; one at a time. Nothing moves.
export KMATE_PANEL=arch3v2
G=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes; PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
cd $G/convergence
for P in ranked/170_GPT2 candidates/375_BLUS1 candidates/406_DPBF2 candidates/055_CYP89A9; do
  D=${P##*/}; SYM=${D#*_}; F=$G/$P; U=$G/unranked/$D
  [ -d $U ] && cp -f $F/candidate.json $U/candidate.json
  $PY -u dapseq_binding.py query $SYM || echo "!!! DAPSEQ FAILED $SYM"
  [ -d $U ] && { rm -f $U/candidate.json; for x in $U/dapseq*; do [ -e "$x" ] && mv -f "$x" $F/; done; }
  touch $F/evidence_$SYM.py
  if $PY -u $F/evidence_$SYM.py && [ $F/evidence.pdf -nt $F/evidence_$SYM.py ]; then
    [ -d $U ] && cp -f $F/evidence.pdf $F/evidence.png $U/
    echo "== SHEET_OK $P"
  else echo "!!! SHEET_FAILED $P"; fi
done
$PY -u $G/convergence/review_sheets/merge_sheets.py
