#!/bin/bash
# Rebuild everything that reads the TE-derived gene flag (`tair10_te_derived_genes.csv`, `te_gene`) or the location rule,
# after the 2026-10-19 rule change (`_te_derived_genes.py`: 428 -> 214 genes; `lib.locate` now the one location rule).
# One job, steps in dependency order, each must succeed:
#   protein_db           _protein_databases.py           -> helixer_protein_check/ (Col-0 and TE proteins, Col-0 vs TE blastp)
#   te_genes             _te_derived_genes.py            -> tair10_te_derived_genes.csv
#   helixer              _helixer_only_protein_check.py  -> helixer_only_proteins.csv (REUSE_HITS=1: existing blastp hits re-scored)
#   catalog              _sv_event_catalog.py            -> sv_event_catalog.csv (location reads the TE-derived genes)
#   gcargo               _sv_gcargo_classes.py           -> sv_event_gcargo.csv (gene x TE content; burden model 3; reads the catalog)
#   classes ... main_fig1                                 the other steps of `_submit_flank_rebuild.sh`
#   cargo_notebook       _build_insertion_cargo_rm_nb.py -> notebooks/sv_insertion_cargo_repeatmasker.ipynb (paper: sv_classes/)
# Then the burden analysis: `bash ../burden/run.sh`. Log: logs/te_rule_rebuild_<jobid>.out (status lines start with STEP).
# Usage (from r1_sv_negative_selection, any node): bash _submit_te_rule_rebuild.sh
#   KMATE_PANEL=arch3v2 bash _submit_te_rule_rebuild.sh   -> results/sv_adaptive_arch3v2/, logs in logs_arch3v2/; the notebook
#   steps (and any panel-independent table) are skipped: they stay arch3.
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
export KMATE_PANEL=${KMATE_PANEL:-arch3v2}          # panel version (lib.py); reaches the job through sbatch's environment
case $KMATE_PANEL in arch3) LOGS=logs ;; arch3v2) LOGS=logs_arch3v2 ;; *) echo "KMATE_PANEL must be arch3 or arch3v2" >&2; exit 1 ;; esac
mkdir -p $LOGS
QOS=${QOS:-moilab_htc4_normal}; RQ=""; [ "$QOS" = savio_lowprio ] && RQ="--requeue"      # QOS=savio_lowprio when the group allocation is full
H="--account=co_moilab --partition=savio4_htc --qos=$QOS $RQ --nodes=1 --ntasks=1 --cpus-per-task=1 --exclude=n4256.savio4"
K=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
B=/global/home/users/tbellg/miniforge3/envs/basic/bin/python
RH=1; [ $KMATE_PANEL = arch3 ] || RH=""      # arch3v2: never re-score hits (its hits_*.tsv are its own, under sv_adaptive_arch3v2)

J=$(sbatch --parsable $H --mem=96G --time=14:00:00 --job-name=te_rule_rebuild -o $LOGS/te_rule_rebuild_%j.out --wrap="
cd $PWD
must() { echo \"STEP \$1: start \$(date +%H:%M)\"; shift; \"\$@\" || { echo \"STEP FAILED -- stopping\"; exit 1; }; echo \"STEP ok \$(date +%H:%M)\"; }
nb() { if [ \"\${KMATE_PANEL:-arch3v2}\" = arch3 ]; then must \"\$@\"; else echo \"STEP \$1: skipped for \$KMATE_PANEL (notebooks and panel-independent tables stay arch3)\"; fi; }
nb protein_db $K _protein_databases.py
nb te_genes $B _te_derived_genes.py
must helixer env REUSE_HITS=$RH $K _helixer_only_protein_check.py
must catalog $K _sv_event_catalog.py
must gcargo $B _sv_gcargo_classes.py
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
nb cargo_notebook $B _build_insertion_cargo_rm_nb.py
")
echo "te_rule_rebuild $J"
