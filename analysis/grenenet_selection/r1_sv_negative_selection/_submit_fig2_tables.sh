#!/bin/bash
# Fig. 2A / 2B and the coding-gene supplements: every table they read, in dependency order, then the two notebooks.
# Run after any change to the event catalogue / classes / carriers (sv_event_catalog.csv, sv_event_classes.csv,
# sv_event_gcargo.csv, sv_event_carriers.npz), the TE-derived gene list, the expression matrix (`_export_1001t_cpm.R`)
# or the coding-site annotation (`_coding_sites.py`); then re-run `burden/figures.ipynb`, which draws the paper panels.
#
#   cds_genes             _sv_cds_genes.py                -> cds_sv_genes.csv, cds_sv_event_genes.csv, cds_sv_goslim.csv
#   carrier_expression    _cds_sv_carrier_expression.py   -> cds_sv_carrier_expression_pairs.csv, cds_sv_pair_membership.npz,
#                                                            cds_sv_gene_expression_noncarriers.csv (Fig. 2B histogram)
#   expression_lmm        _cds_sv_expression_lmm.py       -> cds_sv_expression_lmm.csv (Fig. 2B inset, kinship-adjusted pairs)
#   gene_evolution        _cds_gene_evolution.py          -> cds_gene_evolution.csv (piN/piS supplement, panel A; kmate env)
#   gene_evolution_checks _cds_gene_evolution_checks.py   -> cds_gene_evolution_checks.csv (panel B, matched medians; kmate env)
#   matched_nulls         _cds_genes_matched.py           -> cds_matched_*.csv (gene families, GO depth; sv_cds_genes.ipynb)
#   cds_notebook          _build_sv_cds_genes_nb.py       -> notebooks/sv_cds_genes.ipynb
#   classic_sfs           _sv_classic_sfs.py              -> classic_sfs.npz (SNP spectra of Fig. 2A; kmate env), and
#                                                            classic_sfs_cr50.npz / _cr70.npz (call-rate checks)
#   main_fig1             _build_main_fig1_nb.py          -> notebooks/panel_description/sv_main_fig1{_arch3v2}.ipynb
#                                                            (paper: paper_figures/sfs_per_region/, from arch3v2 only)
# Each step must succeed before the next. Log: logs/fig2_tables_<jobid>.out; status lines start with "STEP".
# Usage (from r1_sv_negative_selection, any node): bash _submit_fig2_tables.sh
#   KMATE_PANEL=arch3v2 bash _submit_fig2_tables.sh   -> results/sv_adaptive_arch3v2/, logs in logs_arch3v2/; the
#   cds_notebook step (and any panel-independent table) is skipped: it stays arch3. main_fig1 is panel-aware (2026-10-22).
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
export KMATE_PANEL=${KMATE_PANEL:-arch3v2}          # panel version (lib.py); reaches the job through sbatch's environment
case $KMATE_PANEL in arch3) LOGS=logs ;; arch3v2) LOGS=logs_arch3v2 ;; *) echo "KMATE_PANEL must be arch3 or arch3v2" >&2; exit 1 ;; esac
mkdir -p $LOGS
H="--account=co_moilab --partition=savio4_htc --qos=moilab_htc4_normal --nodes=1 --ntasks=1 --cpus-per-task=1 --exclude=n4256.savio4"
K=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
B=/global/home/users/tbellg/miniforge3/envs/basic/bin/python

J=$(sbatch --parsable $H --mem=96G --time=10:00:00 --job-name=fig2_tables -o $LOGS/fig2_tables_%j.out --wrap="
cd $PWD
must() { echo \"STEP \$1: start \$(date +%H:%M)\"; shift; \"\$@\" || { echo \"STEP FAILED -- stopping\"; exit 1; }; echo \"STEP ok \$(date +%H:%M)\"; }
nb() { if [ \"\${KMATE_PANEL:-arch3v2}\" = arch3 ]; then must \"\$@\"; else echo \"STEP \$1: skipped for \$KMATE_PANEL (notebooks and panel-independent tables stay arch3)\"; fi; }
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
must main_fig1 $B _build_main_fig1_nb.py
")
echo "fig2_tables $J"
