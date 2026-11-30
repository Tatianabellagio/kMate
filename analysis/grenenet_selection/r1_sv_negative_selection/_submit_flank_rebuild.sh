#!/bin/bash
# Rebuild everything that reads an SV's location, after the 2026-10-17 fix of its flanking bases (`_sv_sfs_context.flanks`:
# the shared bases next to the variable segment, trimming the anchor base REF and ALT share at their start or end; until
# then pos - 1 and pos + ref_len for every record). One job, steps in dependency order, each must succeed:
#   catalog              _sv_event_catalog.py            -> sv_event_catalog.csv (context, L_*, gene, flank_left / flank_right)
#   classes              _sv_event_classes.py            -> sv_event_classes.csv (loc, frame)
#   allele_table         _sv_allele_change_table.py      -> sv_allele_change.csv (Fig. 2E's alleles, context)
#   cds_genes ... notebook                               the steps of `_submit_cds_genes_refresh.sh`, plus the piN/piS checks
#   classic_sfs          _sv_classic_sfs.py              -> classic_sfs.npz, and _cr50 / _cr70 (SV_CALL_MIN=0.5 / 0.7)
#   main_fig1            _build_main_fig1_nb.py          -> notebooks/panel_description/sv_main_fig1.ipynb (paper: sfs_per_region)
# Then the burden analysis: `bash ../burden/run.sh`. Log: logs/flank_rebuild_<jobid>.out (status lines start with STEP).
# Usage (from r1_sv_negative_selection, any node): bash _submit_flank_rebuild.sh
#   KMATE_PANEL=arch3v2 bash _submit_flank_rebuild.sh   -> results/sv_adaptive_arch3v2/, logs in logs_arch3v2/; the notebook
#   steps (and any panel-independent table) are skipped: they stay arch3.
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
export KMATE_PANEL=${KMATE_PANEL:-arch3v2}          # panel version (lib.py); reaches the job through sbatch's environment
case $KMATE_PANEL in arch3) LOGS=logs ;; arch3v2) LOGS=logs_arch3v2 ;; *) echo "KMATE_PANEL must be arch3 or arch3v2" >&2; exit 1 ;; esac
mkdir -p $LOGS
H="--account=co_moilab --partition=savio4_htc --qos=moilab_htc4_normal --nodes=1 --ntasks=1 --cpus-per-task=1 --exclude=n4256.savio4"
K=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
B=/global/home/users/tbellg/miniforge3/envs/basic/bin/python

J=$(sbatch --parsable $H --mem=96G --time=12:00:00 --job-name=flank_rebuild -o $LOGS/flank_rebuild_%j.out --wrap="
cd $PWD
must() { echo \"STEP \$1: start \$(date +%H:%M)\"; shift; \"\$@\" || { echo \"STEP FAILED -- stopping\"; exit 1; }; echo \"STEP ok \$(date +%H:%M)\"; }
nb() { if [ \"\${KMATE_PANEL:-arch3v2}\" = arch3 ]; then must \"\$@\"; else echo \"STEP \$1: skipped for \$KMATE_PANEL (notebooks and panel-independent tables stay arch3)\"; fi; }
must catalog $K _sv_event_catalog.py
must classes $B _sv_event_classes.py
must allele_table $B _sv_allele_change_table.py
must cds_genes $B _sv_cds_genes.py
must carrier_expression $B _cds_sv_carrier_expression.py
must expression_lmm $B _cds_sv_expression_lmm.py
must gene_evolution $K _cds_gene_evolution.py
must gene_evolution_checks $K _cds_gene_evolution_checks.py
must matched_nulls $B _cds_genes_matched.py
nb cds_notebook $B _build_sv_cds_genes_nb.py
must classic_sfs $K _sv_classic_sfs.py
must classic_sfs_cr50 env SV_CALL_MIN=0.5 $K _sv_classic_sfs.py
must classic_sfs_cr70 env SV_CALL_MIN=0.7 $K _sv_classic_sfs.py
nb main_fig1 $B _build_main_fig1_nb.py
")
echo "flank_rebuild $J"
