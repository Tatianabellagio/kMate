# blocks — what a test unit *is*

Defines the analysis unit that r1/r2/r3 aggregate over. This is a small
**package**, not a pile of scripts: `recompute_blocks` and `block_haplotype_counts`
(`hap_counts`) are libraries. Do not move or retire a file here without checking
`from <name> import` first — several read as one-off Chr1 prototypes but are
libraries the production path depends on.

> **Retired 2026-10-09 — the block-coherence diagnostics.** They read the record-level class matrices, so SVs
> counted as arch3 records, not Truvari events (project rule: SVs are events). Moved, with their sbatch arms, to
> `archive_gea/blocks/` (rows in `archive_gea/MOVED.tsv`): `eval_block_coherence`, `delta_p_coherence`,
> `blockcoherence_data`, `coherence_vs_floor`, `unit_distributions`, `block_cluster_pc1ve`,
> `block_founder_vs_evolved`, `verify_founder_ve`, `block_unit_frontier`, `block_missing_sensitivity`,
> `block_panel_support_tag`, `_build_blockcoherence_nb` (+ `clq_sweep_mcf90`, `cluster_mcf90`, `coherence_vs_floor`,
> `diag_genomewide`, `unit_dist` sbatch). The production map (`recompute_blocks`, `blocks_tiling`) does not depend on
> them. `blocks_units_decision.ipynb` and `plot_unit_distributions.py` still read the per-unit metrics table those
> scripts wrote (`results/blocks_mcf90/final_units_dynld_K500_metrics.csv`), now with no live producer.

## Map construction

| script | what it builds |
|---|---|
| `recompute_blocks.py` | the faithful HapFM/BigLD recompute on our all-class founder `var_pa` |
| `blocks_tiling.py` | the **gap-free "tiling"** assignment (hapFIRE's own rule) — the production partition |
| `dynamic_ld_blocks.py` | LD-guided growth: relax r² only where blocks are too small |
| `make_coarse_blocks.py` | greedy adjacent merge to coarsen a map |
| `build_hap_membership.py` | founder → haplotype membership (the projection matrix M_b) |

sbatch arms: `blocks_recompute{,_mcf90,_p80}`, `blocks_clq05_mcf90`,
`dynld`, `hap_membership{,_clq50,_clq90,_clq90nosv}`, `install_bigld`. These are **parameter arms, not
generations** — `blocks_mcf90` is the locked production map.

> ⚠ **The tiling `merge_small_blocks` step has a known failure mode on sparse
> classes.** For SVs (~27k genome-wide) most tiling blocks hold 0–1 SVs, so
> merging chains empty blocks backward into the last SV-dense one. An SV-class
> block's genomic footprint can reach tens of kb — far wider than its ~1–2 kb LD
> island — which silently attributes a lead SV to distant, unlinked genes. This
> is what produced the CARK8/9 mis-attribution. **Never treat an SV block
> footprint as its LD island**; check the lead variant's own position
> (`genes/dissection/`).

## Coherence diagnostics — does a block move as one unit?

Retired 2026-10-09 to `archive_gea/blocks/` (record-level SVs; see the note at the top).

## Characterization

`block_haplotype_counts.py` (how multi-haplotype are the blocks, on founders) ·
`block_kmer_coverage.py` (panel k-mer count per block) ·
`plot_unit_distributions.py` (reads the retired `unit_distributions` table) ·
`build_sv_landscape.py` + `plot_sv_landscape.py` (per-block SV landscape and the
two confounds any enrichment must survive) ·
`_check_clq90_blocks.py` (disjointness + **inter-block gap fraction** — the loss
that motivated the tiling partition)

Notebooks: `blocks_units_decision.ipynb`,
`haploblock_r20{10,20}_eps0_validation.ipynb`,
`block_breakage_window_vs_global.ipynb` (retired window-mode subsystem, kept as
record). Standing decisions: `WINDOW_UNIT_VALIDATION.md`.
