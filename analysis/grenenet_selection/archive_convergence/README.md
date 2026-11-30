# archive_convergence: the frozen candidate list and its tools (retired 2026-10-18)

`genes/convergence/` built the first candidate list (2026-09-16/22, before the founder call-rate floor); its README marked
that list frozen on 2026-09-30, superseded by the call-rate-filtered re-run (the v2 list, `genes/convergence/v2/`,
`results/candidate_list_v2_events_cr50/`, and the dossiers in `genes/top_candidates/` and `genes/ranked/`). The frozen
list's own code and tables stayed beside the live ones, and some were still being read. This archive holds what nothing
live uses (checked 2026-10-18: no import, call, exec or file read from any live script, driver, dossier script or notebook
code cell in any section; references left only in docstrings or comments):

- the old list's review, render and slide chain (`review_genes.py`, `rerender_all_grids.sh`, `organize_figures.py`, ...)
- its evidence lines (gradient robustness, jackknife, mode of action, drop-axis, promoter deletion, stress elements)
- the withdrawn cargo line (`cargo_*`; replaced by `cargo/`)
- pre-floor one-off checks (GPX6, colliders, EPFL5/ELIP1 LD) and the FLC case-study builder (its notebook was already archived)
- builders of notebooks that no longer exist, the old per-gene script copies, empty RepeatMasker scratch
- the pre-floor signed LFMM (`lfmm_signed/`) and its readers
- the frozen copies of the old list (`results/candidate_list_OLD_frozen/`, read-only, `archive_pre_rerun_2026-09-21/`,
  `*_PRE_RERUN_2026-09-22.csv`), its final and review tables, outputs of dropped analyses, superseded versions, old logs
- `genes/attribution/` (stale per `genes/README.md`), two dissection plot scripts generalised by
  `plot_locus_combined.py` / `plot_variant_garden_grid.py`, and the backup snapshots in `genes/top_candidates/_*`

`MANIFEST.csv`: every item moved (original path, archived path, git-tracked or not, why). The tree mirrors the original:
an item's old path is its path here without the `archive_convergence/` prefix. Moved with plain `mv` (not `git mv`, not
committed). Archived data is git-ignored (`.gitignore`, block of 2026-10-18), code and docs are not.

The frozen evidence chain (`evidence_matrix.py`, `score_evidence.py`, `build_master_table.py`, `build_gwas_pool.py`, the
screen-table builders, ...) and its tables followed on 2026-10-18, once the dossier code (`candidate_dossier.py`,
`plot_atac.py`, `audit_candidate.py`, `tfbs_turnover.py`) read the v2 tables instead. Still in `genes/convergence/` on
purpose: the old pool's builders that v2 imports as library code (`build_gea_pool`, `build_convergence`,
`build_functional_variants`, `build_snp_tagging`, `build_repeat_variants`, ...) and the tables their own `main`s read.

2026-10-19, when the GEA screen took over the project's one location rule (`lib.locate`): three scripts that the
rule change left dead (`dissection/augment_snp_cosig.py`, `convergence/atac_enrich.py`,
`convergence/event_gea/annotate_event_units.py` and its unread output). See MANIFEST.csv for why each.
