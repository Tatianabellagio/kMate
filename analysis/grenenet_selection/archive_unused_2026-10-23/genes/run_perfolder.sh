#!/bin/bash
# Re-run every per-gene script that makes a dossier's own figures (evidence sheet and its special panels), after a rebuild
# of the shared dossier panels (`convergence/submit_candidate_dossier.sh`). Each gene's evidence sheet is its own fork
# (evidence_<SYM>.py); the CRK cluster, AOP1, FLK, SIG5, ARAB-1 and HIP1 have extra scripts. Order inside the CRK cluster:
# region -> tube / flow maps -> SV loci -> evidence -> sheet (the sheet reads the others' outputs).
# Not run here (their inputs do not change with the dossier panels): AOP1's genotype / chemotype / synteny / structure
# scripts, the CRK graph_tools.
# Usage (compute node or sbatch; env kmate): bash run_perfolder.sh   -> one line per script, "ok" or "FAILED" + its last lines
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
NF=0
run() { local d=$1; shift; echo "== $d: $*"; local e; e=$(mktemp); ( cd "$d" && $PY "$@" ) > /dev/null 2> "$e" && echo "   ok" || { echo "   FAILED"; tail -3 "$e"; NF=$((NF + 1)); }; rm -f "$e"; }
for f in top_candidates/top_top_candidates/*/evidence_*.py top_candidates/top_top_candidates/*/*/evidence_*.py top_candidates/*/evidence_*.py ranked/*/evidence_*.py; do
  [ -f "$f" ] && run "$(dirname $f)" "$(basename $f)"
done
CRK=top_candidates/top_top_candidates/013_CRK_cluster
run $CRK scripts/crk_cluster_region.py
for o in "" --events --flow --by-axis; do run $CRK scripts/crk_cluster_tubemap.py $o; done
run $CRK scripts/crk_cluster_svlocus.py
run $CRK scripts/crk_cluster_evidence.py
run $CRK scripts/crk_cluster_sheet.py
for d in top_candidates/top_top_candidates/*_FLK; do run "$d" flc_expression_FLK.py; done
run top_candidates/top_top_candidates/073_MLE8.5/SIG5 sig5_evidence.py
for d in top_candidates/top_top_candidates/*_AOP1; do run "$d" scripts/aop_expression.py; run "$d" scripts/aop_configurations.py; done
for d in top_candidates/*_ARAB-1 top_candidates/top_top_candidates/*_HIP1; do
  run . /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes/convergence/neighbour_expression_figure.py "$d"
done
echo "failed: $NF"
