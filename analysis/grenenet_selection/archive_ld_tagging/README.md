# archive_ld_tagging

Code retired on 2026-10-21 when the two LD figures of the paper (`notebooks/paper_figures/sv_indel_tagging_masked/`,
`notebooks/paper_figures/ld_decay_panels/`) were made panel-aware (KMATE_PANEL, `lib.py`) and moved to arch3v2.
Moved with plain `mv`, mirroring the original tree; `MANIFEST.csv` lists original path, archived path, git status and
what replaced each file.

- `r3_persite_gwas/compute_tagging_null.py`: a permuted-anchor null for the SNP-tagging r2, written to
  `r3_persite_gwas/results/sv_snp_ld_v2/tagging_null.npz` (arch3, 2026-07-14, left in place). The tagging notebook
  stopped plotting it; nothing live reads it. It hard-codes the arch3 output path.
- `r3_persite_gwas/_build_tagging_masked_nb.sbatch`, `qc/_build_ld_decay_panels_nb.sbatch`: single-step notebook jobs,
  replaced by the run-order scripts `r3_persite_gwas/_submit_tagging.sh` and `qc/_submit_ld_decay.sh`, which run every
  step (tables, then notebook) for the panel version in KMATE_PANEL.

The SV-SNP tagging code before these (`build_sv_snp_ld.py`, unmasked missing genotypes, no MAC floor) was archived
earlier, in `archive/sv_snp_ld_unmasked_superseded/`.
