# kMate phase-1 GEA results → MOI-LAB shared Drive

Pushed to `gdrive:PROJECTS/grenenet/GrENE-net_PHASE1SV/data/grenenet_gea/phase1_replication/`
by `push_gea_to_drive.sh`. **Results-only**, so the advisor can plot the phase-1
replication himself for talks. The Drive layout mirrors the cluster folder names
(`grenenet_gea/phase1_replication/wza`), rooted under `data/`.

> **⚠️ Stale exports (2026-07-08).** The WZA CSVs below were built on **PRE-FIX AF**
> (`results/grenenet_kmate_arch3/`, now retired) and **predate the full-panel Kf_w / `--unit chrom`
> regeneration**. They should be **re-exported** after the downstream regen (production AF is now
> `analysis/grenenet_selection/common/rerun_kfw_hb/{seedmix,evolved}/`) before being cited or presented.

## What's in the export (~7 MB)
| Drive path (under `data/grenenet_gea/phase1_replication/`) | Source on cluster | What it is |
|---|---|---|
| `wza/wza_*_gen9_bio1_deg7cap2000.csv` | same path under `results/` | Final per-block WZA p-values: last-gen (gen9), bio1, primary deg7-cap2000 correction, 3 models (kendall / lfmm / binomial) × 3 classes (snp / smallindel / sv) = 9 CSVs |
| `manhattan_3models_deg7cap2000.png` | same path under `results/` | Reference 3-model Manhattan figure |

Each WZA CSV is one row per LD block; the per-block significance is the `Z_pVal`
column (Manhattan y = −log10 `Z_pVal`).

---

# Allele-frequency tables → MOI-LAB shared Drive

Pushed by `push_af_matrices_to_drive.sh` so collaborators can run their own analysis
on the frequencies directly. **This supersedes the "raw allele frequencies are
deliberately not exported" line that used to sit here** — the AF matrices ARE exported
now (first push 2026-07-27; SV split + README added 2026-08-28).

Ported to the arch3v2 panel 2026-10-22 (sources built by `_submit_drive_af_export.sh`, not
yet pushed): production run `common/rerun_arch3v2/` (2026-10-20, `--unit chrom --normalize
per_founder --kmer-weight uniform`, arch3v2 panel, 8,536,388 records), 30 gardens (site 33
excluded). The arch3 sources (unsuffixed dirs, `rerun_kfw_hb`) are what the Drive held before.

| Drive path | Source on cluster | What it is |
|---|---|---|
| `data/class_matrices/{snp,sv,smallindel}_gen{0,1,2,3}_af.npy` + `.records.csv` + `gen{g}.pools.csv` | `r2_gea_nonsnp/phase1_replication/results/class_matrices_cr50_gen0123_arch3v2` | Analysis-ready, the GEA filter: MAF ≥ 0.05 and called in ≥ 50% of founders, LD-block tagged. `float32`, rows = `site`×`plot` flower-weighted pools, no NaN |
| `data-raw/gen_matrices/gen{1,2,3}_{snp,nonsnp,smallindel,sv}_af.npy` + `gen{g}.rowmeta.csv` + `{class}_column_index.csv` | `common/results/gen_matrices_arch3v2` | Unfiltered, every panel record. `float16`, rows = individual samples/timepoints |
| `data-raw/seedmix/SEEDMIX_S{1..8}.tsv` | `common/rerun_arch3v2/seedmix` | The 8 founding reps as raw kMate output, genome-wide, unsplit |
| `README_allele_frequencies.md` (in `data/class_matrices/` and `data-raw/`) | `DRIVE_AF_README.md` | Schemas, shapes, filters, load/join recipe, the `chrom:pos` multiallelic join trap |

Class split (both layers): `snp` = `ref_len==1 & alt_len==1`; `sv` = non-SNP with
`|alt_len-ref_len| > 50`; `smallindel` = the rest of the non-SNP; `nonsnp` = sv+smallindel.
The raw `sv` matrices are an exact column subset of `nonsnp` (`build_gen_matrix_sv.py`).

Verify sync with `rclone check <local> <remote> --size-only --one-way`.

## Still NOT exported
- **Code** — lives on GitHub (`Tatianabellagio/kMate`); no need to duplicate on Drive.
- **Intermediates** — `common/results/af_store/` (52 GB), `pool_matrices/` (35 GB),
  LFMM `*.f64` memmaps. Rebuildable from the pipeline (`build_af_store.py` →
  `build_gen_matrices.py` → `build_pool_matrix.py`).
- **`gen9`** — the last-timepoint-per-plot assembled set (346 pools on arch3v2, 30 gardens).
  Derived from gen1/2/3; push it if someone wants the GEA analysis unit.
- **Raw per-sample AF TSVs** — `common/rerun_arch3v2/evolved/` (2,168 libraries, ~0.39 GB each),
  the panel, benchmarks, archive.

## History
A previous push (2026-06-08, `kmate_gea_export/`) parked the full ~67 GB working set
(code + external inputs + all of `results/grenenet_gea/`) on Drive ahead of a cluster
outage. That bulk copy is superseded by this lightweight results-only export.
