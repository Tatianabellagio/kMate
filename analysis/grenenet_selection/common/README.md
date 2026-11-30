# common — shared inputs

Data preparation used by more than one results section. Nothing here answers a
question; everything downstream reads it.

## Panel versions

The production panel is **arch3v2** (since 2026-10-22, `panel/arch3v2/README.md`). `lib.py` reads `KMATE_PANEL`
(default arch3v2) and suffixes every panel-dependent folder with `lib.VSUF` (`_arch3v2`); a script not in
`lib.PANEL_AWARE` refuses to run under arch3v2. Site 33 is excluded everywhere (`lib.EXCLUDED_SITES`, 30 gardens). The
unsuffixed folders (`rerun_kfw_hb/`, `results/af_store/`, `results/pool_matrices/`, `results/gen_matrices/`,
`results/group_means.npz`) are the **previous panel** (arch3), kept only to reproduce old outputs (`KMATE_PANEL=arch3`).

## The chain (arch3v2)

```
kMate per-sample AF TSVs  (rerun_arch3v2/{seedmix,evolved}/; submit_arch3v2.sh, finish_arch3v2.sh, census_arch3v2.py)
      |  rerun_arch3v2/store_and_pools.sh submits, after the census:
      |  build_af_store.py (+ build_af_store_array.sh) -> results/af_store_arch3v2/      (per-sample NPY store, lib.AF_STORE)
      +--build_p0.py                                 -> af_store_arch3v2/p0_{snp,nonsnp}.npy (8 SEEDMIX reps)
      +--build_pool_matrix.py, gens 1-3              -> results/pool_matrices_arch3v2/  (flower-weighted site_gen_plot pools)
      +--../r2_gea_nonsnp/phase1_replication/assemble_lastgen.py -> pool_matrices_arch3v2/pool_gen9_*
      +--../r3_persite_gwas/ecotype_fitness.py      -> r3_persite_gwas/results/ecotype_fitness_arch3v2/
      |  separately:
      +--build_gen_matrices.py (+ build_gen_matrices_array.sh) -> results/gen_matrices_arch3v2/ (per-generation per-sample, float16)
      +--build_gen_matrix_sv.py                     -> gen_matrices_arch3v2/gen{g}_sv_af.npy (SV column subset)
      +--build_group_means.py                       -> results/group_means_arch3v2.npz (p0 + hot/cold pilot means, lib.GROUP_MEANS)
      +--build_garden_climate.py                    -> results/garden_climate.csv (30 gardens x 22 axes, lib.garden_climate)
      +--build_founder_climate.py                   -> results/founder_climate.csv (231 founders x bio1-19)
```

`rerun_arch3v2/sv_layer_pre_kmate.sh` and `sv_layer_post_kmate.sh` submit the arch3v2 SV event layer
(`r1_sv_negative_selection/results/sv_adaptive_arch3v2/`) and the burden chain around these steps (see their headers).

| script | writes (arch3v2) | driver |
|---|---|---|
| `build_af_store.py` | `results/af_store_arch3v2/` — the foundation store `lib.py` reads | `build_af_store_array.sh`, from `rerun_arch3v2/store_and_pools.sh` |
| `build_p0.py` | founding p0, aligned to the AF store | `rerun_arch3v2/store_and_pools.sh` |
| `build_pool_matrix.py` | `results/pool_matrices_arch3v2/` — the most-read derived product (~25 consumers across r1/r2) | `rerun_arch3v2/store_and_pools.sh` |
| `build_gen_matrices.py` | `results/gen_matrices_arch3v2/` per-sample AF by class | `build_gen_matrices_array.sh` |
| `build_gen_matrix_sv.py` | `gen_matrices_arch3v2/gen{g}_sv_af.npy`, `sv_column_index.csv` | — |
| `append_n_called_to_indexes.py` | appends `n_called` (founders with a called genotype) to the record indexes of `gen_matrices_arch3v2` and the class matrices | — |
| `build_group_means.py` | `results/group_means_arch3v2.npz` | — (sbatch on a compute node) |
| `build_garden_climate.py` | `results/garden_climate.csv` — the one garden-climate table, now 30 gardens (rebuilt 2026-10-22 from the arch3v2 pools) | — |
| `build_founder_climate.py` | `results/founder_climate.csv` | — |
| `build_sample_h_cache.py` | `results/fitness/` founder-h cache (previous panel; not panel-aware) | `run_sample_h_cache.sbatch` |
| `rebuild_group_means.sbatch` | the previous panel's `results/group_means.npz` (arch3; superseded by `build_group_means.py`) | — |
| `build_gen_matrix.py` | dead legacy (2026-06-15): per-generation per-timepoint stacked uint16 matrices, default output outside this tree; not panel-aware, nothing reads it, not archived | — |

> **`build_gen_matrices.py` (plural, live) and `build_gen_matrix.py` (singular, dead) are different scripts**, not a
> typo pair. Plural = per-generation per-**sample** AF matrices (float16).

`rerun_kfw_hb/` (1.6 TB) is the previous panel's (arch3) AF input: the `--unit chrom` + full-panel Kf_w rerun, see its
own `RERUN_MAP.md`. `rerun_arch3v2/submit_arch3v2.sh` reruns kMate with the same settings on the arch3v2 panel.
