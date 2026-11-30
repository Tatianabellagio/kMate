#!/bin/bash
# Refresh everything `sv_cds_genes.ipynb` reads, in dependency order, then rebuild the notebook.
# Needed after any change to the event set (sv_event_catalog.csv), the content classes (sv_event_gcargo.csv), the
# expression matrix (`lib.expression`) or the coding-site annotation (`_coding_sites.py`):
# the 2026-10-09 overnight minor-allele filter rebuilt the catalog and this notebook but not its tables, and the
# 2026-10-08 reclass refresh never re-ran the LMM or the gene-evolution table.
#
#   cds_genes            _sv_cds_genes.py               -> cds_sv_genes.csv, cds_sv_goslim.csv
#   carrier_expression   _cds_sv_carrier_expression.py  -> cds_sv_carrier_expression_pairs.csv, cds_sv_pair_membership.npz,
#                                                          cds_sv_gene_expression_noncarriers.csv (reads cds_sv_genes.csv)
#   expression_lmm       _cds_sv_expression_lmm.py      -> cds_sv_expression_lmm.csv (reads the pairs + membership)
#   gene_evolution       _cds_gene_evolution.py         -> cds_gene_evolution.csv (kmate env)
#   gene_evolution_checks _cds_gene_evolution_checks.py -> cds_gene_evolution_checks.csv (founder-set checks; kmate env)
#   matched_nulls        _cds_genes_matched.py          -> cds_matched_*.csv (every length-matched null; the notebook only plots)
#   notebook             _build_sv_cds_genes_nb.py      -> notebooks/sv_cds_genes.ipynb
# Each step must succeed before the next. Log: logs/cds_genes_refresh_<jobid>.out; status lines start with "STEP".
# Usage (from r1_sv_negative_selection, any node): bash _submit_cds_genes_refresh.sh
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
H="--account=co_moilab --partition=savio4_htc --qos=moilab_htc4_normal --nodes=1 --ntasks=1 --cpus-per-task=1 --exclude=n4256.savio4"
K=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
B=/global/home/users/tbellg/miniforge3/envs/basic/bin/python

J=$(sbatch --parsable $H --mem=96G --time=8:00:00 --job-name=cds_genes_refresh -o logs/cds_genes_refresh_%j.out --wrap="
cd $PWD
must() { echo \"STEP \$1: start \$(date +%H:%M)\"; shift; \"\$@\" || { echo \"STEP FAILED -- stopping\"; exit 1; }; echo \"STEP ok \$(date +%H:%M)\"; }
must cds_genes $B _sv_cds_genes.py
must carrier_expression $B _cds_sv_carrier_expression.py
must expression_lmm $B _cds_sv_expression_lmm.py
must gene_evolution $K _cds_gene_evolution.py
must gene_evolution_checks $K _cds_gene_evolution_checks.py
must matched_nulls $B _cds_genes_matched.py
must notebook $B _build_sv_cds_genes_nb.py
")
echo "cds_genes_refresh $J"
