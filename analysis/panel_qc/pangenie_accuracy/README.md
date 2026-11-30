# PanGenie accuracy benchmark (paper figure `pangenie_accuracy_events/`)

How well does PanGenie genotype a founder it has never seen? Each long-read founder that also has short reads is
removed from the pangenome graph (its private alleles trimmed), genotyped from its own short reads, and the calls are
scored against the founder's own assembly genotypes, in the panel's atomic (biallelic) catalogue space. That is the
situation of the 153 short-read founders of the panel. SNPs and short variants are scored per atomic variant; SVs
(> 50 bp) are scored as SV events (the Truvari-collapse event map every downstream SV analysis uses), so calling a
near-identical sister allele of the founder's SV counts as correct.

The paper figure is drawn by `analysis/grenenet_selection/notebooks/panel_description/pangenie_accuracy_events.ipynb`
("Paper figure" cell); see `notebooks/paper_figures/README.md`.

## Panel version

Everything that depends on the panel follows the environment variable `KMATE_PANEL` (`arch3`, the default, or
`arch3v2`, `panel/arch3v2/README.md`), as `analysis/grenenet_selection/lib.py` does:

| depends on the panel | arch3 | arch3v2 |
|---|---|---|
| truth (the panel's long-read genotypes) | `panel/arch3/chrN/cactus_78_chrN_haploid.vcf.gz` | `panel/arch3v2/chrN/cactus_78_chrN_haploid_gapmasked.vcf.gz` (a founder's REF calls inside its own scaffold-gap bubble are missing, fix 4) |
| panel records: carriers and call rate behind the filter and the frequency strata | `panel/arch3/chrN/var_pa_231_arch3_chrN` | `panel/arch3v2/chrN/var_pa_231_arch3v2_chrN` |
| SV event map | `r1_sv_negative_selection/results/sv_adaptive/arch3_event_map.npz` | `.../sv_adaptive_arch3v2/arch3_event_map.npz` |
| outputs | `_cache_arch3/`, `scores/`, `events/`, `freq/`, `filters/`, `false_calls/`, `event_stats.csv` | the same names with `_arch3v2` |

The same for both: the PanGenie calls (`panel/pangenie_genotyping/data/trueloo_genotyped/`), the multi-allelic and
atomic catalogue (`panel/arch3/chrN/chrN_135_annotated*.vcf.gz`), the bubbles PanGenie's graph builder skips, and the
founder identity tiers. The PanGenie per-founder VCFs are matched to the catalogue directly (POS and REF, then each ALT
by sequence), not through the panel build's `transfer_id_annotation.py`; every record of all 73 runs matches
(`unmatched_records` = 0 in `scores/`).

Under `KMATE_PANEL=arch3v2` only the six scoring scripts below run (`score_loo_arch3.PANEL_AWARE`); any other script of
this folder that imports `score_loo_arch3` refuses to start, because it still reads arch3 files.

## Run order

```bash
KMATE_PANEL=arch3v2 bash run.sh      # submits every step with dependencies (savio4_htc, savio_lowprio)
```

| step | script (env `kmate`) | writes |
|---|---|---|
| 1 | `score_loo_arch3.py prepare <chrom>` (array 1-5) | `_cache_<panel>/chrN.pkl` (catalogue ALT -> atomic variants, size class, truth of the 78 long-read founders), `skipped_chrN.npy` (atomic variants PanGenie's graph builder never emits, from a full-graph run) |
| 2 | `panel_record_stats.py` | `_cache_<panel>/records_chrN.npz` (each catalogue variant's panel record, carriers, called founders; joined on POS, REF, ALT), `event_stats{_arch3v2}.csv` (per SV event: founders carrying any allele, founders called at any allele) |
| 3 | `_score_founder.sh <i>` (array 1-73, one founder each) runs `score_loo_arch3.py score`, `score_events.py`, `score_freq.py`, `score_filters.py`, `false_call_diagnostics.py` | `scores/trueloo_<eco>.csv` (per class, QC stage and filter: truth carriers, recovered, called REF, no call, skipped, absent, false calls, nRD terms), `events/trueloo_<eco>.csv.gz` (one row per SV event the founder carries or PanGenie calls), `freq/` (per frequency stratum), `filters/` (under the stricter downstream filters), `false_calls/<eco>.csv.gz` (every call with its GQ) |
| 4 | the notebook (env `basic`, `jupyter nbconvert --execute --inplace`) | the paper figure (only when `KMATE_PANEL` is the notebook's `PAPER_PANEL`, arch3v2) and the working plots in `notebooks/plots/pangenie_accuracy_events{_arch3v2}/` |

Under arch3v2 the truth still contains the records whose REF or ALT has an N (fix 3 drops them from the panel only):
they count under "no filter" (mostly as bubbles PanGenie skips) and fail the analysis filter, having no panel record.

Definitions (production QC on the PanGenie side: het -> missing per atomic variant, GQ < 20 -> missing):
recall = truth variants (events) PanGenie calls / truth variants; precision = correct calls / all calls; a call is a
hom-ALT dose. The analysis filter is judged on the panel record (for SV events on the event's union of carriers and
called founders): 2 or more carriers and called in 50% or more of the 231 founders. A variant outside the panel has
no record and fails it. Frequency strata use the folded carrier count of the panel record (event): ultra-rare 4 or
fewer, rare 5-11, common 12 or more. Founder set: the 60 founders of tier `verified` in `founder_identity.csv`.

## Inputs made elsewhere (not rerun here)

- PanGenie calls: `panel/pangenie_genotyping/scripts/pangenie_trueloo_one.sh` -> `data/trueloo_genotyped/` (founder
  removed from the graph); `data/loo_genotyped/` (full graph, used only for the skipped mask and founder identity).
- Founder identity: `reads_vs_assemblies.py` (`identity/`) -> `founder_identity.py` -> `founder_identity.csv`
  (panel-independent: reads against the 135 catalogue assemblies).
- SV event maps: `analysis/grenenet_selection/r1_sv_negative_selection/_build_event_map.py`.

## Other analyses in this folder (arch3 only, not part of the paper figure)

Read by the notebook's working sections, which run only under arch3: `grenenet_concordance_by_group.py`
(+ `loo_qc_stages_grenenet.py`), `old_only_snps.py`, `panel_vs_grenenet.py`, `panel_class_counts.py`
(`_run_grenenet_by_group.sh`, `_run_panel_vs_grenenet.sh`); `precision_by_context.py` (its `te_density` is imported
by the notebook). Not read by the notebook: `audit_sv_identity.py` (why SVs are scored as events),
`classical_vs_pangenie.py`, `identity_check.py`, `assembly_identity_fast.py`, `seedmix_identity_*.py`,
`loo_qc_stages.py`, `bin_loo_concordance.sh`, and `n_gaps/` (evidence for the arch3v2 fixes,
`notebooks/panel_description/pangenie_n_gaps_flc.ipynb`). `scores/ingraph_*` and `events/ingraph_*` (founder's own
assembly left in the graph) were read only by the archived exact-matching notebook.

Retired: the exact-matching notebook `pangenie_accuracy.ipynb`, its builder and the per-step `_run_*.sh` submitters of
the scoring (see `analysis/grenenet_selection/archive_pangenie_accuracy/`); the first version in `archive/`.
