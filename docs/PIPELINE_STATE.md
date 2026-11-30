# Pipeline state — production kMate

**This file is THE single source of truth for what kMate consumes in production.**
ALGORITHM.md, HANDOFF.md, and README.md all defer to the block below. If anything
anywhere disagrees with §0, §0 wins — fix the other place.

---

## §0 — PRODUCTION INPUTS (CANONICAL) — last set 2026-10-23

> **The production panel is `arch3v2` (adopted 2026-10-22; `panel/arch3v2/README.md`).** arch3v2 is the arch3
> symbolic-ID decomposition (annotate_vcf + `convert-to-biallelic`, not `bcftools norm`) of the 231-founder panel
> (78 long-read founders from the cactus graph + 153 short-read founders genotyped with PanGenie) with four changes:
> short-read genotypes restored in bubbles `bcftools merge` had trimmed (fix 1), records whose REF or ALT contains N
> dropped, long-read REF genotypes inside a founder's own assembly-gap bubble set to missing, and K_pa built from the
> merged VCF before the N and monomorphic filters. The final panel VCF is segregating-only (monomorphic records
> dropped, as in arch3): **8,536,388 records** genome-wide (Chr1-5: 2,164,425 / 1,472,467 / 1,603,653 / 1,375,550 /
> 1,920,293; `panel/arch3v2/logs/build_40201981_*.out`, and the var_pa meta files).
>
> **arch3 is the previous panel** (`panel/arch3/`, 8,489,646 records, `data/kmer_pa_231_arch3_filt2inv/`), kept only
> to reproduce arch3-era outputs (`KMATE_PANEL=arch3` in `analysis/grenenet_selection/lib.py`). arch3v2 is built from
> arch3's intermediates (catalogue, PanGenie genotypes, long-read multi-allelic genotypes), which stay in `panel/arch3/`.

| What | Production artifact (arch3v2) |
|---|---|
| **Panel VCF** | `panel/arch3v2/chr{N}/merged_231_chr{N}_final.vcf.gz` (`panel/arch3v2/build_arch3v2.sh`) |
| **V_pa** (`var_pa` / `var_called`, founder × record) | `src/build_var_pa.py` ← the final panel VCF → **`panel/arch3v2/chr{N}/var_pa_231_arch3v2_chr{N}.{var_pa,var_called,meta}.npz`** (8,536,388 records; built inside `build_arch3v2.sh`). No arch3v2 `_atomized` var_pa exists. |
| **K_pa** (`kmer_pa`, founder × k-mer) | `src/kmate/build_kmer_pa.py` ← in-house index `panel/pangenie_index/pang_135_haploid/ours_Chr{N}_kmers.tsv.gz` + **`panel/arch3v2/chr{N}/merged_231_chr{N}_kpa.vcf.gz`** (both sides merged, gap mask applied, no record dropped: 10,325,365 records, against 8,536,388 in the final VCF) + `TAIR10.chr.iupacN.fa`, `--treat-missing-as-n --filter-production` → **`data/kmer_pa_231_arch3v2_filt2inv/kmer_pa_Chr{N}.{kmer_pa,meta}.npz`** (`panel/arch3v2/build_kmer_pa_arch3v2.sh`). Columns kept Chr1-5: 10,988,924 / 6,595,838 / 8,377,167 / 6,445,323 / 9,998,966 (shapes of the `.kmer_pa.npz` files; logs `panel/arch3v2/logs/kmer_pa_40222120_*.out`). K_pa and V_pa therefore cover different record sets and never share an index. |
| **k-mer index** | in-house `panel/pangenie_index` builder (`ours_Chr{N}`), built once on the 135-assembly graph. Against PanGenie's own index (`analysis/panel_qc/index_pg_vs_ours_levelB.txt`, arch3 K_pa built off each index): carriers identical on 200,000 sampled shared k-mers per chromosome, 98.60-99.29% of k-mers shared, per-founder k-mer-count correlation 0.989-0.999 (the script's own verdict: REVIEW on Chr1-4, PASS on Chr5). No bubble-level (Level A) comparison output is on disk. See `panel/pangenie_index/kmer_index_construction.md` §7. |
| **K_pa filter** | `filt2inv` (keep 2 <= ac <= 230: drops ac=0, ac=1 singletons and ac=F invariants), applied inline by `--filter-production` |
| **EM normalization** | **`per_founder` (default, set 2026-07-06)** — M-step divides each founder by its own effective k-mer content $K^w_f$ (RSEM effective-length correction). Legacy multinomial kept as `--normalize global` (deprecated). See `docs/FOUNDER_NORMALIZATION_FIX.md`, `ALGORITHM.md` §4.3. |
| **EM weighting** | **GLOBAL mode (the GrENE-net production estimator; heavily selfing cohort):** `--kmer-weight uniform` + filt2inv. **WINDOW mode** (recombinant pools only): `--kmer-weight inv_mb`. |
| **Driver / recipe** | `per_sample_per_chrom.py --unit chrom --normalize per_founder --kmer-weight uniform` (`kmate run`). `--unit chrom` is the default. `--block-mode global|window` are deprecated aliases. |
| **Cohort run** | `analysis/grenenet_selection/common/rerun_arch3v2/submit_arch3v2.sh` (8 SEEDMIX replicates + evolved pools through `grenenet/run_site_array_perchrom.sh`, `BLOCK_MODE=global KMER_WEIGHT=uniform NORMALIZE=per_founder`, arch3v2 K_pa + V_pa); outputs in `common/rerun_arch3v2/{seedmix,evolved}/` (= `lib.SEEDMIX` / `lib.OUT` under `KMATE_PANEL=arch3v2`). |
| **Conda env** | **`kmate`** (mamba; `/global/home/users/tbellg/miniforge3/envs/kmate`) for the panel build and every kMate run. Other envs exist for other steps (e.g. `pangenie` for PanGenie genotyping, `r_env`, `basic`). |

**ARCHIVED — DO NOT CONSUME (they live under `archive/`):**
- `founders_231_v3qc*.vcf.gz` (the `bcftools norm` naive merge, any v3qc/v3qc_v2/v3qc_v3) — superseded by the arch decomposition, which avoids the carrier-loss bug of `norm -m -any`.
- `data/var_pa_231_v3qc_v3.*` and `data/kmer_pa_231_v3qc_v3[_filt2]/` — old matrices off the naive merge.
- The simple `build_var_pa_v3qc_v3.sh` path — V_pa comes from the arch build, never directly off the haploid VCF.

**Why the arch decomposition:** `bcftools norm -m -any` scatters/drops carriers at co-located
multi-allelic sites (up to ~99% carrier loss at one measured SNP). arch3's
symbolic-ID propagation handles convergence/position-shift by construction. See
`docs/INVESTIGATION_CN_VAR_DECOMPOSITION.md` (historical investigation).

**Panel-conditional caveat (not for the paper):** on the homogeneous p80 control,
$\omega_k=1/m_b$ slightly under-performs unweighted EM; `--kmer-weight uniform`
reproduces the MLE byte-identically for balanced-panel users. See `ALGORITHM.md` §10 M6.

---

## §0.1 — Run recipe (per sample)

`--unit chrom` (default) is the production selfing path; `--unit bp` is the
recombinant path (the legacy anchored+smoothed `★★`/star2 recipe — window-bp
10000, anchor 0.3, hmm passes 5 α 0.5 — is now opt-in behind `--no-local-only`).
Env: `kmate`. Replace `Chr1` / chrom paths as needed (loop Chr1..Chr5).

```bash
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
CHR=Chr1
$PY src/per_sample_per_chrom.py \
    --kmer-pa-prefix data/kmer_pa_231_arch3v2_filt2inv/kmer_pa \
    --var-pa     panel/arch3v2/${CHR,,}/var_pa_231_arch3v2_${CHR,,}.var_pa.npz \
    --var-called panel/arch3v2/${CHR,,}/var_pa_231_arch3v2_${CHR,,}.var_called.npz \
    --var-meta   panel/arch3v2/${CHR,,}/var_pa_231_arch3v2_${CHR,,}.meta.npz \
    --reads <r1.fq> <r2.fq> --sample <name> --out <name>.tsv \
    --threads 8 --chroms $CHR --normalize per_founder --kmer-weight uniform \
    --unit chrom              # DEFAULT (production selfing): per_founder + uniform.
                              # Recombinant pools: --unit bp --window-bp 10000 --kmer-weight inv_mb
```

Output TSV (8 cols): `chrom  pos  ref_len  alt_len  alt_freq  info  n_called  se`.
Also writes `*.h_per_chrom.npz` (global) or `*.h_blocks_per_chrom.npz` (window).

## §0.2 — Reproducibility / environment

- **Conda env**: `kmate` (mamba; `/global/home/users/tbellg/miniforge3/envs/kmate`): numpy/scipy/pysam/pandas +
  samtools/bcftools/htslib/jellyfish/kmer-jellyfish + bbmap/minimap2/wgsim. PanGenie itself runs from the
  `pangenie` env (`panel/pangenie_genotyping/`).
- **Reference FASTA**: `TAIR10.chr.fa` — **one reference for every step** (2026-09-29).
  `build_kmer_pa` normalises non-ACGTN bases to N internally, matching what cactus does
  inside the graph, so the separate `TAIR10.chr.iupacN.fa` copy is no longer needed
  (the two differed at exactly 469 positions, all IUPAC→N). Historical runs used the
  pre-N'd file; results are unchanged, the normalisation is equivalent.
- **Chrom naming**: GrENE-net VCF uses `1..5`; cactus / kMate / arch3 / arch3v2 use `Chr1..Chr5`.
- **Sample list**: the 231-founder VCF header has a blank trailing 232nd column; drop with
  `bcftools query -l … | grep -v '^$'`.
- **HARP binary** (hapFIRE comparator only): `external/HapFIRE/.../bin/harp`.

## TL;DR (historical framing; §0 is authoritative)

For each panel record, estimate per-record ALT allele frequency from pool-seq reads via a per-sample Poisson EM on the 231-founder simplex (M-step normalization `per_founder`, the default; window-mode weighting $\omega_k = 1/m_b$, global-mode weighting uniform — see `docs/FOUNDER_NORMALIZATION_FIX.md`), then project through `var_pa` to per-record AF. Production pipeline:

- **Panel**: 231 founders (78 long-read cactus + 153 short-read PanGenie), **arch3v2** → `panel/arch3v2/chr{N}/merged_231_chr{N}_final.vcf.gz` (§0). arch3 is the previous panel.
- **Decomposition**: arch (annotate_vcf + convert-to-biallelic), NOT `bcftools norm -m -any`
- **Matrices**: K_pa `kmer_pa_231_arch3v2_filt2inv` (from the `_kpa` VCF) + V_pa `var_pa_231_arch3v2` (from the final VCF). The SNP-level `var_pa_231_arch3_atomized` was an arch3-era Chr1-only matrix; none exists for arch3v2.
- **K-mer filter / kmer_pa build**: `filt2inv` (keep 2 <= ac <= F-1, inline `--filter-production`). EM weighting: window-mode $\omega_k=1/m_b$ (`--kmer-weight inv_mb`); global-mode (production) `--kmer-weight uniform` + `--normalize per_founder`.
- **Projection**: MAR — `(h @ var_pa) / (h @ var_called)` in both global and window modes. Patched 2026-05-21.
- **Haploblock collapse (2026-07-07, ON by default both modes)**: each unit (window, or whole chromosome in global) is fit `unit → distinct haplotypes (K_b ≤ F) → EM → equal-split back to members`, instead of assuming all F=231 founders are separately identifiable (`haploblock_collapse=True`; `em_solver.haploblock_collapse_indices`). `--haploblock-eps` sets the merge tolerance (default 0 = exact k-mer-identical → **exact byte-identical no-op when K_b==F**, which is essentially always true on the 231-founder panel at whole-chromosome / r²=0.1+ units, so the GLOBAL production path is numerically inert; it matters for window mode where a 10kb window may carry only a few haplotypes). `--emit-af-se` and the bootstrap compute uncertainty on the K_b classes (mapped to founders by the equal-split), not the singular full-F Fisher info. See `ALGORITHM.md` §4.4.
- **Estimation unit (`--unit`, 2026-07-07)**: one estimator; the mode is the unit, each fit locally (haploblock collapse → EM → project; no anchor / smoothing / fallback). **`--unit chrom`** (the CLI default) = one h per chrom (former `--block-mode global`; byte-identical alias retained; supports `--h-only` + `--emit-af-se`) is the **production estimator** for the heavy-selfing GrENE-net cohort — robust on uniform and sparse panels. `--unit ld --ld-r2 0.1` (r²-LD CompleteLDPartition blocks from var_pa; `src/kmate/ld_partition.py`) is a per-block option that **collapses in low-diversity blocks** (centromere) → **wrong for selfing pools**; it is NOT the corrected production estimator. `--unit bp` (fixed windows) / `--unit tsv` (explicit blocks) for recombinant pools. `--block-mode global|window` kept as deprecated aliases. The old fixed-bp *window* cohort outputs (`grenenet_kmate_window*`) are **STALE** (old multinomial EM; decision 2026-07-07) — archived (~1.6 TB) to `archive/results_archive_stale/`; see `docs/RERUN_AFTER_FIX.md` Group D. Anchored+smoothed "star2" recipe is now behind `--no-local-only`.
- **Naming**: the method is **kMate** (algorithm + math: `ALGORITHM.md`). Legacy code and result-dir paths (`*/cactus_em_*`) still use the prior name `cactus_em`. (The former `sims/visor_freqk` sub-repo was absorbed into `sims/` 2026-05-30; see `sims/README.md`.)

## What changed (dated)

| Change | Why |
|---|---|
| **arch3v2 adopted as the production panel (2026-10-22)** | Four fixes against arch3 (fix 1 restores short-read genotypes in trimmed bubbles; N records dropped; long-read REF masked inside a founder's own gap bubble; K_pa built from the `_kpa` VCF before the N and monomorphic filters). 8,489,646 → 8,536,388 records. `panel/arch3v2/README.md`. |
| **arch3 panel filtered to segregating-only (2026-06-02)** | A4 Step-3 filter widened from `AN=0`-only to `AC=0 \|\| AC=AN`. Dropped 1,835,718 monomorphic records (17.8%); arch3 VCF + V_pa overwritten in place, 10,325,364 → 8,489,646. The arch3 K_pa (`data/kmer_pa_231_arch3_filt2inv/`, files dated 2026-05-30) predates this and was built from the unfiltered `merged_231_chr{N}_final.vcf.gz` (`scripts/build_kmer_pa_arch3.sh`). See `analysis/panel_qc/panel_stats/PANEL_STATS.md`, `scripts/apply_monomorphic_filter.py`. |
| Arch decomposition replaces `norm -m -any` for var_pa (2026-05) | annotate_vcf + convert-to-biallelic produces a symbolic-ID biallelic catalogue with +17pp hapFIRE-SNP coverage gain |
| MAR projection in window mode (2026-05-21) | Previously window mode silently treated `.` as REF (different from global mode's called-mask normalization). Star2 numbers prior to this patch are stale. |

## 1. Persistent matrices feed the pipeline

| Matrix | Path | Built from | Build script |
|---|---|---|---|
| `kmer_pa` (K_pa) | **`data/kmer_pa_231_arch3v2_filt2inv/kmer_pa_Chr{N}.{kmer_pa,meta}.npz`** (filt2inv) | `panel/arch3v2/chr{N}/merged_231_chr{N}_kpa.vcf.gz` + in-house `ours_Chr{N}` index | `panel/arch3v2/build_kmer_pa_arch3v2.sh` |
| `var_pa` / `var_called` (V_pa) | **`panel/arch3v2/chr{N}/var_pa_231_arch3v2_chr{N}.{var_pa,var_called,meta}.npz`** | `panel/arch3v2/chr{N}/merged_231_chr{N}_final.vcf.gz` | `panel/arch3v2/build_arch3v2.sh` (step 4, `src/build_var_pa.py`) |

Previous panel (reproduction only): K_pa `data/kmer_pa_231_arch3_filt2inv/` (`scripts/build_kmer_pa_arch3.sh`, from the
arch3 `merged_231_chr{N}_final.vcf.gz` before its 2026-06-02 monomorphic filter) and V_pa
`panel/arch3/chr{N}/var_pa_231_arch3_chr{N}.*` (`panel/arch3/chr{N}/jobA5_build_cnvar.sh`); the arch3 atomized
`var_pa_231_arch3_chr1_atomized` (`jobD1_atomize_cnvar.sh`) is Chr1-only and predates the segregating filter.

The k-mer index is the in-house `pang_135_haploid/ours_Chr{N}` builder (`panel/pangenie_index`), built once on the
135-assembly pangenome graph and reused: it supplies bubble windows and candidate k-mers; the panel VCF supplies
founder carriers. Its comparison against PanGenie's index is summarised in §0 (k-mer index row).

## 2. Driver — `src/per_sample_per_chrom.py`

Reads FASTQs, runs k-mer Poisson EM on the simplex, projects through var_pa. Output TSV schema (post 2026-05-21 patch):

```
chrom  pos  ref_len  alt_len  alt_freq  info  n_called  se
```

- `alt_freq` = `(h @ var_pa)[r] / (h @ var_called)[r]` — MAR projection
- `info` = h-weighted called mass at record r (h-dependent, varies with method)
- `n_called` = integer count of called founders at record r (h-independent panel QC)
- `se` = Wald SE using `n_called` as effective sample size

All units (`--unit chrom` default; `ld`/`bp`/`tsv`) use the same projection semantics. The legacy anchored+smoothed `★★`/star2 window recipe (window-bp 10000, global-anchor-weight 0.3, hmm-smooth-passes 5, hmm-smooth-alpha 0.5) is now opt-in behind `--no-local-only`; the default `--unit bp` window is fit local-only. **EM weighting is unit-specific:** the recombinant `--unit bp` path uses `--kmer-weight inv_mb`, the production `--unit chrom` (selfing) path uses `--kmer-weight uniform` + `--normalize per_founder` (superseded 2026-07-06 — see §0 and `ALGORITHM.md` §4.3). The LD-block modes, overlapping windows, and the older k-mer-budget rebalancing / carrier-weighting / contamination-ω variants were archived to `src/archive/`; the authoritative file list + recipes are in `src/README.md`.

## 3. Outstanding production work

| Task | Why |
|---|---|
| Known, not fixed (arch3v2) | Indel calls next to an assembly gap kept and flagged; `build_kmer_pa.py` skips a founder record that starts before its bubble; the 104 segregating records whose only N is a TAIR10 IUPAC base are dropped by the N filter (decision pending). See `panel/arch3v2/README.md`. |
| Cohort on arch3v2 | `analysis/grenenet_selection/common/rerun_arch3v2/` (§0). Any TSV built on arch3 matrices is an arch3-era output (reproduction only); any predating MAR projection or the 2026-07-06 switch to `--normalize per_founder` + `--kmer-weight uniform` is stale. |
| Production scale-out on the evolved GrENE-net samples | SLURM template at `grenenet/run_site_array_perchrom.sh`; ~1.5–5 days at cluster-wide concurrency |

## 4. What's deprecated / archived (DO NOT USE — see §0)

- **`founders_231_v3qc*.vcf.gz` (any v3qc / v3qc_v2 / v3qc_v3 naive `norm` merge)** — superseded by the arch decomposition. Moved to `archive/`.
- **arch3** (`panel/arch3/`, `data/kmer_pa_231_arch3_filt2inv/`) — the previous panel, not deprecated as data but not production: use only to reproduce arch3-era outputs.
- **`data/var_pa_231_v3qc_v3.*` and `data/kmer_pa_231_v3qc_v3[_filt2]/`** — old matrices off the naive merge. Moved to `archive/`.
- `kmer_pa_231_v3qc_v3_mixedloose/`, mixed-loose / mixed-conserv / mixed-strict filters — evaluated, not production.
- "Star2 treats `.` as REF" projection — buggy, patched 2026-05-21. Any star2 result TSV without `info`/`n_called`/`se` columns is from the buggy code.
- Beagle imputation for SVs — hard-rejected (−25 to −30pp concordance loss).

## 5. Companion docs (still current)

- `BACKGROUND.md` — project framing
- `ALGORITHM.md` — kMate algorithm, math & production wiring (code-verified single source of truth; supersedes the old prose doc and `CACTUS_EM_MATH.md`)
- `old_docs/CACTUS_EM_MATH.md` — superseded formal-math doc (folded into `ALGORITHM.md`)
- `SIMULATIONS_METHODS.md` — methods-ready description of the pool-seq simulation framework
- `INVESTIGATION_CN_VAR_DECOMPOSITION.md` — context for the arch decomposition switch
- `NOCAP_INDEX_INVESTIGATION.md` — why PanGenie caps per-bubble k-mers, and why kMate's `inv_mb` weight makes them unnecessary in window mode (verdict: keep caps; global-mode production now uses `uniform` + per_founder, where the caps do matter — see that doc's 2026-07-06 note; no-caps untested on accuracy)
- `MISSINGNESS_231PANEL.md` — per-class missingness (long-read vs short-read side) on the arch3v2 panel
- `PIPELINE_FASTQ_PREPROCESSING.md` — read-side preprocessing pipeline (trim, dedup)
- `archive/exploration/panel_overlap_135_vs_82/RESULTS.md` — panel composition analysis
- `RESULTS_LOG.md` — chronological numerical record (large file; useful historical reference, not authoritative for current state)

## 6. Subprojects (own subfolder READMEs)

- `grenenet/` — **cohort scale-out** of kMate across the ~2,415 evolved GrENE-net pool-seq samples (SLURM). The runner, count-once DB reuse, and the shared-filesystem I/O fix (`JF_DIR` → node-local/RAM for the transient per-sample DB) are documented in `grenenet/README.md`. Production submit = single-phase `run_site_array_perchrom.sh` (`BLOCK_MODE=global`, `--mem=32G`, manifest `data/sample_manifest_usesample.tsv`).
- `benchmarks/p80/` — homogeneous 80-cactus-founder control experiment. See `benchmarks/p80/README.md`.
- `sims/` — pool-seq simulation framework (self-contained as of 2026-05-30; the former `visor_freqk` sub-repo was absorbed here). See `sims/README.md` and `docs/SIMULATIONS_METHODS.md`.

## 7. Historical record

All docs about prior pipeline states / superseded decisions are preserved in `old_docs/`. Useful for archaeology; do not treat as authoritative.
