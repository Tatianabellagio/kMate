# archive_pangenie_accuracy: the PanGenie benchmark before the panel-aware rebuild (retired 2026-10-21)

The PanGenie accuracy benchmark (`analysis/panel_qc/pangenie_accuracy/`, its `README.md`) is now run by one driver,
`run.sh` (per founder `_score_founder.sh`), for either panel version (`KMATE_PANEL=arch3 | arch3v2`), and drawn by
`notebooks/panel_description/pangenie_accuracy_events.ipynb` (paper figure `paper_figures/pangenie_accuracy_events/`).

Moved here:

- `notebooks/panel_description/pangenie_accuracy.ipynb`: the exact-matching version (every SV scored on its exact graph
  path). Superseded by the events version, which scores SVs as Truvari-collapse events (the event map every downstream
  SV analysis uses); SNPs and short variants are scored identically in both. It also read `scores/ingraph_*` (founder's
  own assembly left in the graph), which nothing live reads.
- `panel_qc/pangenie_accuracy/_build_pangenie_accuracy_nb.py`: wrote both notebooks (to `notebooks/`, their location
  before `panel_description/`); the events notebook has since been edited directly (paper figure cell, panel version).
- `panel_qc/pangenie_accuracy/_run_*.sh` (prepare, score, events, freq, filters, false calls): one submitter per step,
  without dependencies, arch3 only. Replaced by `run.sh`.

Before retiring them, the panel-aware scripts run with `KMATE_PANEL=arch3` in a fresh folder reproduced every arch3
cache and output exactly (caches, `event_stats.csv`, and all 73 files each of `scores/`, `events/`, `freq/`,
`filters/`, `false_calls/`; `events` and `event_stats` on the collapse095 map, the bench07 map having been dropped),
and the notebook reproduced every number of the paper figure.

The tree mirrors the original; paths outside `analysis/grenenet_selection/` are under `panel_qc/`. `MANIFEST.csv` lists
every file moved (paths relative to `analysis/grenenet_selection/`). None was git-tracked. Moved with plain `mv`. The
first version of the benchmark is in `analysis/panel_qc/pangenie_accuracy/archive/`.
