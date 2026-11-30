#!/bin/bash
# arch3v2 SV event layer after kMate (needs sv_layer_pre_kmate.sh, _te_classify and store_and_pools.sh done), then the
# burden. All with KMATE_PANEL=arch3v2: every output goes to results/sv_adaptive_arch3v2/ and burden/results_arch3v2/.
# Dependency order (from each script's reads):
#   J1   _sv_event_catalog -> _build_event_units
#   J2   _sv_event_carriers                                (after J1)
#   J3   _insertion_asm_genes, array Chr1-5                (after J1; _submit_asm_genes.sh)
#   J4   _sv_garden_af GARDEN_STAT=af, gslope, gen         (after J1)
#   J5   _cds_gene_evolution                               (after J1)
#   J6   _helixer_only_protein_check (fresh blastp) -> _sv_gcargo_classes -> _sv_event_classes      (after J3)
#   J7   _sv_allele_change_table, _sv_cds_genes, _sv_classic_sfs (default, cr50, cr70),
#        _cds_sv_carrier_expression -> _cds_sv_expression_lmm, _cds_gene_evolution_checks, _cds_genes_matched
#                                                          (after J2, J4, J5, J6)
#   J8   burden/run.sh (founder_snps, build_tables, fits, thin, permutations, tests, allele_change, allele_matching)
#                                                          (after J7; it submits its own chain)
# Each step of a job must succeed before the next ("STEP" lines in the logs, logs_arch3v2/ of r1_sv_negative_selection).
# Usage (any node; it only submits): bash analysis/grenenet_selection/common/rerun_arch3v2/sv_layer_post_kmate.sh
set -euo pipefail
export KMATE_PANEL=arch3v2
unset SV_CALL_MIN SV_UNIT MIN_MAC GARDEN_STAT N_CARRIERS REUSE_HITS SV_TAG QOS   # tuning env vars: production defaults only
G=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection; R=$G/r1_sv_negative_selection
E=/global/home/users/tbellg/miniforge3/envs; K=$E/kmate/bin/python; B=$E/basic/bin/python
cd $R; LOGS=$R/logs_arch3v2; mkdir -p $LOGS
S="sbatch --parsable --export=ALL --account=co_moilab --partition=savio4_htc --qos=moilab_htc4_normal --exclude=n4256.savio4 --nodes=1 --ntasks=1"
MUST='must() { echo "STEP $1: start $(date +%H:%M)"; shift; "$@" || { echo "STEP FAILED -- stopping"; exit 1; }; echo "STEP ok $(date +%H:%M)"; }'
job() {   # job <name> <dependency or -> <cpus> <mem> <time> <body>
    local dep=""; [ "$2" = - ] || dep="--dependency=afterok:$2"
    $S $dep --job-name=$1 --cpus-per-task=$3 --mem=$4 --time=$5 -o $LOGS/$1_%j.out --wrap="set -uo pipefail; cd $R; $MUST
echo panel \$KMATE_PANEL
$6"
}
J1=$(job v2_catalog - 1 96G 4:00:00 "must catalog $K _sv_event_catalog.py
must event_units $K _build_event_units.py")
J2=$(job v2_carriers $J1 1 96G 4:00:00 "must carriers $K _sv_event_carriers.py")
J3=$(sbatch --parsable --export=ALL --dependency=afterok:$J1 -o $LOGS/asm_genes_%A_%a.out _submit_asm_genes.sh)
J4=$(job v2_garden_af $J1 1 96G 8:00:00 "for st in af gslope gen; do must garden_\$st env GARDEN_STAT=\$st $K _sv_garden_af.py; done")
J5=$(job v2_gene_evol $J1 1 64G 3:00:00 "must gene_evolution $K _cds_gene_evolution.py")
J6=$(job v2_cargo $J3 8 64G 14:00:00 "must helixer env KMATE_THREADS=8 $K _helixer_only_protein_check.py
must gcargo $B _sv_gcargo_classes.py
must classes $B _sv_event_classes.py")
J7=$(job v2_tables $J2:$J4:$J5:$J6 1 96G 12:00:00 "must allele_change_table $B _sv_allele_change_table.py
must cds_genes $B _sv_cds_genes.py
must classic_sfs $K _sv_classic_sfs.py
must classic_sfs_cr50 env SV_CALL_MIN=0.5 $K _sv_classic_sfs.py
must classic_sfs_cr70 env SV_CALL_MIN=0.7 $K _sv_classic_sfs.py
must carrier_expression $B _cds_sv_carrier_expression.py
must expression_lmm $B _cds_sv_expression_lmm.py
must gene_evolution_checks $K _cds_gene_evolution_checks.py
must matched_nulls $B _cds_genes_matched.py")
J8=$(job v2_burden_submit $J7 1 2G 0:30:00 "must burden_run bash $G/burden/run.sh")
echo "catalog+units $J1 | carriers $J2 | asm_genes $J3 | garden_af $J4 | gene_evolution $J5 | helixer+gcargo+classes $J6 | tables $J7 | burden run.sh $J8"
