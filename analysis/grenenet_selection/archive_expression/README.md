# archive_expression: expression code retired 2026-10-17

The project now computes 1001 Genomes rosette expression one way, everywhere: `lib.expression()`, reading the matrix
written by `r1_sv_negative_selection/_export_1001t_cpm.R`. That matrix is the lab's own transformation
(`SHARE/TUTORIALS/example_load_1001expression.R`: `TG.genes$d_log2_batch`, batch MU dropped: length-normalised,
batch-corrected) without its NA rule. `d_log2_batch` is NA wherever a sample is below 1 CPM (34% of values), which drops
exactly the accessions where a gene is not expressed; here every value is kept and 0 stays 0. Wherever `d_log2_batch`
has a value, log2 of the new matrix equals it (asserted, to 1e-15).

Retired here (`MANIFEST.csv`: original path, git-tracked or not, why):
- the export of the NA-below-1-CPM matrices (`_export_1001t_log2.R`, `export_expression.R`);
- the sensitivity of Fig. 2B to the earlier matrix variants (`_cds_expr_sensitivity.py`);
- orphan scripts that read expression by their own rule and that no driver or script calls (`dubin_cold_expression.py`,
  moved here on 10-17, was restored 10-18: it is run by hand for the dossiers' cold-expression panels, a separate dataset);
- one-off candidate render drivers superseded by `genes/convergence/candidate_dossier.py`.

The tree mirrors the original: a file's old path is its path here without the `archive_expression/` prefix. Moved with
plain `mv`, not committed. Data files of the retired matrices stay in `data/eqtl/` (gitignored) and are read by nothing
live: TG_genes_log2.tsv.gz, TG_genes_log2cpm*.tsv.gz, cand_expression_d_log2_batch.csv, expr_genes.csv.

Added 2026-10-18 (same rule, the remaining readers):
- the v2 candidate list's second expression layer and its export (`genes/convergence/v2/layer_expression_cpm.py`,
  `_submit_exprcpm.sh`, `export_expression_v2.R`) and their outputs (`v2_layer_expression_cpm.csv`, `rebuild_exprcpm/`):
  `v2/layer_expression.py` is the one v2 expression layer, on `carrier_expression_test.expression` / `control_matrix`;
  `data/eqtl_v2/expr_{genes,isoforms,control}.csv` (gitignored) are read by nothing live;
- `logs/jobs/neighbour_expr_full.py` (read TG_genes_log2.tsv.gz), the producer of the dossiers' neighbour_expression
  panel: it lives on as `genes/convergence/neighbour_expression_figure.py`, on the rule. Its original path is outside
  this folder (`../../logs/jobs/` relative to grenenet_selection), so it is archived under `logs/jobs/` here.
