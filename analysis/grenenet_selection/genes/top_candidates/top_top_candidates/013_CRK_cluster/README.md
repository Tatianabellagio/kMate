# CRK cluster (Chr4 ~12.13–12.17 Mb): CRK10, CRK14, CRK15

One folder for the three candidates of the CRK9–CRK17 tandem cluster (centralised 2026-10-13; earlier `055_CRK14/`
with `CRK10/` nested, and `013_CRK15/`).

- `CRK10/`, `CRK14/`, `CRK15/` — each gene's own dossier (audit, locus, grid, expression, DAP-seq, evidence sheet,
  score file), unchanged.
- Cluster-level, here:
  - `region_overview.*`, `region_sv_alleles.*`, `region_svs.csv` — `convergence/crk_cluster_region.py`: the region,
    the significant SV events (per-class LFMM p), every member allele and its carriers' home climate.
  - `sig_svs.csv` (the 5 significant SV events), `sv_carrier_overlap.csv`, `expr_by_sv.*` (1001T expression of every CRK
    gene by event), `dapseq_sv*_*`, `dapseq_variants.csv`, `locus_sigsv.*` (earlier region plot, bio1 only).

Leads: CRK10 +4,886 bp insertion Chr4:12,137,420 (event 1, bio15); CRK14 −115 / −63 bp deletions and +105 bp insertion
(events 2–4, bio1/bio11); CRK15 +600 bp replacement Chr4:12,159,355 (event 5, bio11). Event 1 is a separate haplotype
(no founder carries it with 2–5); events 2–5 are carried together.

Tools that find a folder by `<rank>_<SYM>` (dapseq_binding.py, plot_axes_manhattan.py, flowering_time_test.py, …) no longer
resolve these three by symbol; pass the gene folder path instead.

## Scripts (this cluster's own, `scripts/`)

Each candidate keeps its own scripts so changes for one gene never affect another (user rule, 2026-10-13). Shared
project helpers (`lib`, `units`, `plot_theme`, `carrier_expression_test`, tables in `convergence/results/`) are only
read; caches are written to `scripts/cache/`.

- `crk_cluster_region.py` → `region_overview.*`, `region_sv_alleles.*`, `region_svs.csv`
- `crk_cluster_tubemap.py` → `sv_tubemap.*`, `sv_tubemap_haplotypes.csv` (SV-only tube map: one node per SV site,
  one tube per founder SV haplotype, coloured by home bio1)
- `crk_cluster_evidence.py` → the cluster evidence sheet (being designed; started as a copy of
  `convergence/candidate_evidence_figure.py`, 2026-10-13)
Run from `013_CRK_cluster/`: `python scripts/<name>.py` (env kmate, compute node).
- `crk_cluster_tubemap.py --flow / --by-axis` → `sv_flow.*`, `sv_flow_by_axis.*` (flow view: tubes merged where paths
  agree; boxes tagged with location and what each event carries / removes, via `crk_cluster_content.py`)
- `crk_cluster_svlocus.py` → `sv_locus_CRK10.*` (window 12,133–12,147 kb, p and founder order on bio15),
  `sv_locus_CRK14_CRK15.*` (12,147–12,166.5 kb, on bio11), `sv_locus.*` (whole cluster, best axis): SV-only counterpart
  of `locus_sigsv`, with what each insertion / replacement carries at the bottom
- `crk_cluster_sheet.py` → `cluster_evidence_1.{pdf,png}` (A–C) and `cluster_evidence_2.{pdf,png}` (D–F): the cluster evidence sheet (draft, 2026-10-13). Top: per gene
  (CRK10 on bio15; CRK14, CRK15 on bio11) garden gradient, trajectories, 1001T expression. Middle: the whole cluster as
  one locus stack, significant SV events only (GEA on bio15 and bio11, events vs Col-0 with what they carry, motifs,
  ATAC, DAP-seq). Bottom: founders × significant events, CRK10 by bio15, CRK14 + CRK15 by bio11.
