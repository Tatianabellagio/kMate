# GrENE-net allele frequencies, years 1-3 (kMate, arch3v2 panel): what these files are

Per-record **ALT allele frequencies** for the GrENE-net evolve-and-resequence
experiment, estimated with **kMate** from pooled sequencing. Unlike the phase-1
SNP-only tables, these cover **SNPs, small indels, and structural variants in one
catalog**, because the frequencies are projected through a 231-founder pangenome
panel rather than called off a reference alignment.

Folder layout (years 4-5 sit next to years 1-3 and have their own README):

```
data-raw/seedmix/                    the founding population (gen0), shared by all years
data-raw/years1-3/gen_matrices/      per-sample, unfiltered          (this README)
data/years1-3/pool_matrices/         pools, unfiltered               (this README)
data/years1-3/class_matrices/        pools, filtered (GEA filter)    (this README)
data-raw/years4-5/, data/years4-5/   generations 4-5                 (README_allele_frequencies_years4-5.md)
```

Three layers are provided for years 1-3:

| | `data/years1-3/class_matrices/` | `data/years1-3/pool_matrices/` | `data-raw/years1-3/gen_matrices/` |
|---|---|---|---|
| **Filtering** | the GEA filter: MAF ≥ 0.05 and called in ≥ 50% of founders; LD-block tagged | **none**, every panel record | **none**, every panel record |
| **Rows** | pools (`site` × `plot`, flower-weighted) | pools (`site` × `plot`, flower-weighted) | individual samples / timepoints |
| **dtype** | `float32` | `float32` | `float16` |
| **Use it for** | GEA, WZA, anything phase-1-comparable | pool-level work with your own filtering | your own filtering / QC / custom units |

All layers are built from the same underlying per-sample estimates. If you want
the analysis-ready tables, use `class_matrices/`. If you want to do your own
filtering, use `pool_matrices/` or `gen_matrices/`.

**These files replace the earlier export (arch3 panel, run `rerun_kfw_hb`)**, which is kept
for reference in `_archive/class_matrices_arch3_2026-07/`. The record sets, record counts,
row counts and values all changed. Do not mix files from the two exports.

---

## Provenance

- **Method**: kMate, a k-mer-count Poisson EM for the founder mixture `h`, then a
  single-pass projection `(h @ var_pa) / (h @ var_called)` to a per-record ALT
  frequency. Code: <https://github.com/Tatianabellagio/kMate>
- **Panel**: 231 founders, `arch3v2` decomposition → **8,536,388 biallelic records**
  genome-wide (TAIR10, `Chr1`..`Chr5`): 6,269,335 SNPs and 2,267,053 non-SNP records.
- **Run**: `rerun_arch3v2` (2026-10-20), the 8 seed-mix reps plus 2,168 evolved pool
  libraries, estimator `--unit chrom --normalize per_founder --kmer-weight uniform` on the
  `filt2inv` k-mer matrix of the arch3v2 panel. This is the production run; anything
  generated on the arch3 panel is superseded.
- **Gardens**: **30**. Site 33 (Lausanne) is excluded from every table here, because it has
  no usable generation-1 data and its generation-2 plots had zero year-1 survivors, so its
  "generation 2" is not two generations of selection in a plot (GrENE-net phase 1 dropped it
  for the same reason). Of the 2,168 libraries, 7 are from site 33 and 16 more are
  QC-excluded (low usable data or contamination), leaving 2,145 samples.

## Variant classes (consistent across all layers)

| class | definition | records |
|---|---|---|
| `snp` | `ref_len == 1 and alt_len == 1` | 6,269,335 |
| `smallindel` | non-SNP and `abs(alt_len - ref_len) <= 50` (includes equal-length MNPs) | 2,036,262 |
| `sv` | non-SNP and `abs(alt_len - ref_len) > 50` | 230,791 |
| `nonsnp` | `smallindel` + `sv` combined (raw layer only; kept for continuity) | 2,267,053 |

`snp` + `nonsnp` = all 8,536,388 records. `smallindel` + `sv` = `nonsnp`.

---

## `data/years1-3/class_matrices/`: analysis-ready (filtered)

Rows are the **phase-1 analysis unit**: one pool per (`site`, `generation`, `plot`).
Note `site` is part of the key, since plot numbers repeat across sites. Within a
pool, that plot's individual collection timepoints are merged **weighted by flowers
collected**, not plain-averaged:

    p_pool[record] = sum_t (flowers_t * p_t[record]) / sum_t flowers_t

This is why the raw layer has 892/751/502 samples where this layer has 325/219/192
pools. Generations are the founding seed mix (`gen0`, the 8 seed-mix reps) plus the
three field years.

Files per (class, generation):

- `{class}_gen{g}_af.npy`: `float32 [n_pools × n_records]` (fully dense, no NaN)
- `{class}_gen{g}.records.csv`: one row per **column**, in column order:
  `chrom,pos,ref_len,alt_len,p_bar,maf,n_finite,col,block,n_called`
  - `p_bar` = mean AF across this generation's pools, `maf` = `min(p_bar, 1-p_bar)`
  - `col` = the record's column in the **raw** matrix it was cut from: `gen{g}_snp_af.npy`
    for `snp`, `gen{g}_nonsnp_af.npy` for `sv` and `smallindel` (i.e. the `col` of
    `snp_column_index.csv` / `nonsnp_column_index.csv`, and `orig_col` of `sv_column_index.csv`).
    It is the same for a record in every generation, so it is **the join key** (see below).
  - `block` = phase-1 hapFIRE LD block (every record has one)
  - `n_called` = panel support (see below)
- `gen{g}.pools.csv`: one row per **row**, in row order: `pool,site,plot,generation,
  n_timepoints,total_flowers,mean_coverage,bio1..bio19,pc1,pc2,pc3` (`gen0` has just `pool`).
  `pc1..pc3` are standardised principal components of the 19 bioclim variables over **this
  generation's pools** (PC1 oriented to +bio1; PC2/PC3 so that their largest loading is positive),
  so they are not comparable across generations.

Shapes (pools × records):

| class | gen0 (seed mix) | gen1 | gen2 | gen3 |
|---|---|---|---|---|
| `snp` | 8 × 1,949,874 | 325 × 1,922,766 | 219 × 1,901,565 | 192 × 1,946,373 |
| `smallindel` | 8 × 657,586 | 325 × 648,852 | 219 × 642,441 | 192 × 658,857 |
| `sv` | 8 × 25,278 | 325 × 25,093 | 219 × 25,037 | 192 × 25,791 |

Gardens per generation: 30 (gen1), 25 (gen2), 20 (gen3).

**Filters applied: the GrENE-net GEA's, MAF ≥ 0.05 and a founder call-rate floor of
50%.** `maf = min(p_bar, 1-p_bar)` where `p_bar` is the mean AF across *this generation's*
pools; invariant records fall out automatically (MAF 0 < 0.05). The call-rate floor keeps
records called in at least half the founders (`n_called ≥ 116` of 231); it removes 3.4% of
SNP, 3.1% of small-indel and 6.6% of SV records before the MAF filter. There is no coverage /
min-finite filter (it would be inert, see "no missing data" below). For any other filter
(e.g. the burden analysis's 90% call rate), start from `pool_matrices/` or `gen_matrices/`,
which are unfiltered and carry `n_called` in their column indexes.
Because MAF is computed per generation, the record sets **differ between
generations**: merge on `col`, don't assume the columns align.

## `data/years1-3/pool_matrices/`: pools, every record (unfiltered)

The same pools as `class_matrices/` (one per `site`, `generation`, `plot`, timepoints merged
weighted by flowers collected, formula above), with **no filter**: every panel record.

- `pool_gen{g}_{snp,nonsnp}_af.npy`: `float32 [n_pools × n_records]` (fully dense, no NaN),
  gen1 325 pools, gen2 219, gen3 192; `snp` 6,269,335 columns, `nonsnp` 2,267,053
- `pool_gen{g}_{snp,nonsnp}.meta.csv`: one row per **row**: `pool,site,plot,generation,
  n_timepoints,total_flowers,mean_coverage,bio1..bio19`
- `{snp,nonsnp,smallindel,sv}_column_index.csv`: one row per **column**, the same files as in
  `data-raw/years1-3/gen_matrices/`. Take `sv` columns from `nonsnp` with `orig_col` of
  `sv_column_index.csv`, and `smallindel` as the remaining `nonsnp` columns, in order.

Columns are identical across generations here and identical to the raw layer's. Pools are averaged
from the per-sample estimates before those are stored as `float16`, so a pool recomputed from
`gen_matrices/` differs from this file by up to ~2.5e-4 (float16 rounding), never more.

## `data-raw/`: unfiltered

### `data-raw/years1-3/gen_matrices/`: evolved samples, every record

Rows are **individual samples (collection timepoints)**, not pools. No MAF filter,
no coverage filter, no LD-block tag: the complete panel.

- `gen{g}_{class}_af.npy`: `float16 [n_samples × n_records]` (fully dense, no NaN)
- `gen{g}.rowmeta.csv`: one row per **row**: `sampleid,site,plot,generation,flowerscollected,coverage`
- `{class}_column_index.csv`: one row per **column**: `col,chrom,pos,ref_len,alt_len,n_called`
  (`sv_column_index.csv` additionally carries `orig_col`, the record's column index
  back in the `nonsnp` matrix). See **panel support** below for `n_called`.

Shapes (samples × records):

| class | records | gen1 | gen2 | gen3 |
|---|---|---|---|---|
| `snp` | 6,269,335 | 892 | 751 | 502 |
| `nonsnp` | 2,267,053 | 892 | 751 | 502 |
| `smallindel` | 2,036,262 | 892 | 751 | 502 |
| `sv` | 230,791 | 892 | 751 | 502 |

The `sv` matrices are an exact column subset of the corresponding `nonsnp` matrix
(same values, bit-for-bit, at `orig_col`), split at the 50 bp threshold above.
`smallindel` is likewise the `nonsnp` columns with `abs(alt_len - ref_len) <= 50`, in order.

### `data-raw/seedmix/`: the founding population

`SEEDMIX_S{1..8}.tsv`: the 8 seed-mix replicates as raw kMate output, one row per
record, all 8,536,388 records, **genome-wide and not split by class**:

```
chrom  pos  ref_len  alt_len  alt_freq  info  n_called  se
```

`alt_freq` is the estimate; `se` is its standard error; `n_called` is how many of
the 231 founders are genotyped (non-missing) at that record; `info` is an imputation-
quality-style score. Rows are in panel order: the SNP rows, in file order, are the
columns of the `snp` matrices and the non-SNP rows, in file order, are the columns of
the `nonsnp` matrices. Filter to a class with the same `ref_len`/`alt_len` rules above.

---

## Loading and joining

```python
import numpy as np, pandas as pd

# filtered layer: run from data/years1-3/class_matrices/
af   = np.load("sv_gen1_af.npy")                 # (325, 25093) float32, no NaN
rec  = pd.read_csv("sv_gen1.records.csv")        # 25093 rows, aligned to columns
pool = pd.read_csv("gen1.pools.csv")             # 325 rows, aligned to rows

# frequency of one record across all pools (pick it by its col, not by position)
c = rec["col"].iloc[100]                         # the record's raw-layer column number
i = rec.index[rec["col"] == c][0]
series = pd.Series(af[:, i], index=pool["pool"])

# the same record in gen3: join on col
rec3 = pd.read_csv("sv_gen3.records.csv")
both = rec[["col"]].reset_index().merge(rec3[["col"]].reset_index(), on="col",
                                        suffixes=("_g1", "_g3"))

# raw layer (data-raw/years1-3/gen_matrices/) is float16: cast before doing any arithmetic
raw = np.load("../../../data-raw/years1-3/gen_matrices/gen1_sv_af.npy", mmap_mode="r")   # (892, 230791) float16
block = raw[:, :1000].astype(np.float32)
```

### Panel support: `n_called` (and how to get an SE)

`n_called` is **how many of the 231 founders have a called (non-`./.`) genotype at that
record**, a property of the panel, identical for every sample. It is the quality axis
for these matrices. The full distribution, so you can pick a threshold rather than
guess at one:

| class | records | min | p1 | p5 | median | mean | <116 (½ panel) | <50 | <10 |
|---|---|---|---|---|---|---|---|---|---|
| `snp` | 6,269,335 | 4 | 74 | 150 | 220 | 205.9 | 3.35% | 0.12% | 0.01% |
| `smallindel` | 2,036,262 | 6 | 75 | 158 | 212 | 203.6 | 3.07% | 0.11% | 0.01% |
| `sv` | 230,791 | 4 | 70 | 77 | **193** | **188.5** | **6.64%** | 0.27% | 0.02% |
| `nonsnp` | 2,267,053 | 4 | 74 | 154 | 209 | 202.1 | 3.43% | 0.12% | 0.01% |

**Support is not uniform across classes, and this is a confound if you compare them.**
SVs are worse supported than SNPs: median 193 vs 220 founders, and **6.6% of SVs are
called in under half the panel versus 3.4% of SNPs**. Any SNP-vs-SV contrast
(differing selection signal, parallelism, effect sizes) will partly reflect the SV class
being estimated from a thinner slice of the panel. Match on `n_called`, or stratify by it,
before attributing a class difference to biology.

The tail is thin at the bottom: records exist with `n_called` as low as **4 of 231**.
They are rare (0.01–0.02% below 10) and they are retained rather than dropped, so
filtering is the user's decision; but an unfiltered analysis is including frequencies
projected from almost no panel information.

It also regenerates the per-record standard error exactly. The SE in kMate's raw output
is a Wald SE using `n_called` as the effective N, so from any AF matrix:

```python
col = pd.read_csv("sv_column_index.csv")
nc = col["n_called"].to_numpy()                  # aligned to columns
af = np.load("gen1_sv_af.npy", mmap_mode="r")[i].astype("float32")   # row i = one sample
se = np.sqrt(af * (1 - af) / nc)                 # same value kMate would have written
```

Two related columns that are NOT this, and are easy to confuse with it:

- **`info`** (raw per-sample TSVs only, not in the matrices): the *sample-specific*
  version, the h-weighted called mass, i.e. what fraction of **that sample's** inferred
  ancestry is genotyped at the record. Varies by sample; `n_called` does not.
- **`n_finite`** (filtered `records.csv`): how many pools were non-NaN. Since nothing
  is ever NaN, this equals the pool count everywhere and carries no information. It is
  retained only for provenance.

### ⚠ Do not join on `chrom:pos`, and not on `(chrom, pos, ref_len, alt_len)` either

The files carry allele **lengths**, not allele sequences, so different ALT alleles at
the same coordinate can look identical. In this panel **8.19% of positions carry more
than one record**, and **8.70% of records share even the full
`(chrom, pos, ref_len, alt_len)` key with another record** (6.7% of SNPs, for example
two different ALT bases at one site; 10.2% of small indels; 49.5% of SVs). Joining on
`chrom:pos`, or on the length key, will silently match the wrong ALT allele and can
manufacture apparent sign flips between generations. Join **positionally**: on `col`
within a class (filtered layer ↔ filtered layer ↔ raw layer), and on row order between
the raw matrices and the SEEDMIX TSVs.

### Other things worth knowing

- **There is no missing data, and that is a trap.** All layers are fully dense:
  zero NaN, everywhere (the SEEDMIX `alt_freq` columns too). kMate does not call genotypes
  from reads; it projects every record's frequency from the per-chromosome founder mixture
  `h`, so there is no coverage-driven missingness pattern. The consequence is that **every
  cell looks equally trustworthy when it is not**: a record genotyped in 50 of 231 founders
  is indistinguishable, in the matrix alone, from one genotyped in all 231. Use
  `n_called` (above) as the support/quality axis; nothing else encodes it.
- **The raw layer is `float16`**: ~3 decimal digits of precision, and it will
  overflow/underflow in naive accumulations. Cast to `float32` before summing.
- **Files are big.** `gen1_snp_af.npy` is ~11.2 GB (decimal GB throughout: the raw layer is ~46 GB,
  the unfiltered pools ~25 GB, the filtered layer ~8.5 GB with its records files); use `mmap_mode="r"` and slice rather than
  loading whole matrices.
- **The `class_matrices/` `.npy` files are column-major (Fortran order)**; every other matrix is
  row-major. With `mmap_mode="r"`, reading columns (records) of a class matrix is fast and reading
  rows (pools) is slow; for pool-wise access load the whole class matrix (they are small).
- **Record sets differ between generations** in the filtered layer (the MAF filter
  is per generation) but are **identical across generations** in the raw layer.
- **Frequencies are estimates, not counts.** There is no read-depth allele count
  behind a given cell; uncertainty comes from the EM (see `se` in the seed-mix TSVs).

## Not included here

Deliberately omitted because they are **derived views of what is already here**, not
extra information:

- **`gen9`**: the "last generation" set the GEA uses (346 pools over the 30 gardens), one
  pool per `site` × `plot` at the generation listed for that plot in GrENE-net phase 1's
  `final_gen.csv` (built by `assemble_lastgen.py`). Taking the highest generation per
  (`site`, `plot`) instead gives 348 pools (it adds `13_2_10` and `43_1_1`), so use
  `final_gen.csv` to reproduce the GEA unit. Shipping it would duplicate frequencies already
  present in `gen1`/`gen2`/`gen3`.
- **Per-sample kMate TSVs** (2,168 libraries × 8,536,388 records, ~0.39 GB each): the raw
  matrices in `data-raw/years1-3/gen_matrices/` are these same values, stacked (minus site 33 and
  the QC-excluded libraries). The only thing the TSVs add is the per-sample `info` and `se`
  columns; `se` is recoverable from `n_called` (above), and `info` is the sole quantity
  here that genuinely is not.
- **`af_store`**: a pipeline intermediate, rebuildable via `build_af_store.py`.

Ask if you need any of them anyway.
