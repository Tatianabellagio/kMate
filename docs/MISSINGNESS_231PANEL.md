# 231-panel missingness by variant class

**Panel**: arch3v2, the production panel (`panel/arch3v2/README.md`; `docs/PIPELINE_STATE.md` §0).
**Recomputed**: 2026-10-23, from `panel/arch3v2/chr{N}/var_pa_231_arch3v2_chr{N}.{var_called,meta}.npz` (Chr1-5) and,
for SV events, `analysis/grenenet_selection/r1_sv_negative_selection/results/sv_adaptive_arch3v2/arch3_event_map.npz`.
Script and per-chromosome tables: `/global/scratch/users/tbellg/claude_scratch/docs_refresh_20261023/`
(`miss.py`, `miss_rows.csv`, `miss_thr.csv`; SLURM log `miss_40417785.out`).
**History**: the first version of this document (2026-05-21) was computed on the archived v3qc_v3 `norm`-merge matrix
(6,293,085 records); its plot `benchmarks/p80/results/missingness_by_var_class_231panel.png` is from that version and
was not regenerated.

## TL;DR

The short-read (PanGenie) side is the limiting factor, worst for SVs: **25.7% of short-read genotypes are missing at SV
records** against 13.6% at SNPs and 16.0% at short variants. The long-read (cactus) side is about 95% called for every
class, and on it SNPs are now the worst class (5.6% missing, against 3.6% short variants and 4.2% SVs). The MAR
(called-mask) projection is required for SVs: "treat `.` as REF" would under-call SV AF.

## Numbers

Classes (as `analysis/grenenet_selection/lib.py`): SNP = `ref_len == 1 and alt_len == 1`; SV = `|alt_len - ref_len| > 50`
(`lib.is_sv`); short variant = every other record (indels and MNPs of at most 50 bp length change). SV events = Truvari
events of the SV records (every SV record is in the event map); a founder is called at an event if it is called at any
of the event's records (as `_sv_event_carriers.py`).

### Overall (231 founders × 8,536,388 records, density 88.69%)

| class | n | % panel | mean #miss / 231 | % fully called | % > 50 missing |
|---|---:|---:|---:|---:|---:|
| SNP | 6,269,335 | 73.44% | 25.13 | **22.91%** | 16.37% |
| short variant (<= 50 bp) | 2,036,262 | 23.85% | 27.35 | 14.90% | 15.89% |
| **SV (> 50 bp)** | **230,791** | **2.70%** | **42.54** | **3.98%** | **25.05%** |
| ALL records | 8,536,388 | — | 26.13 | 20.49% | 16.49% |
| SV events (Truvari) | 90,627 | — | 41.27 | 8.30% | 25.78% |

### Per-side decomposition (genome-wide)

| class | long-read #miss (of 78) | % long-read called | short-read #miss (of 153) | % short-read called | % records with no short-read call |
|---|---:|---:|---:|---:|---:|
| SNP | 4.33 | 94.45% | 20.81 | 86.40% | 2.80% |
| short variant | 2.82 | 96.39% | 24.53 | 83.97% | 2.64% |
| **SV** | **3.26** | **95.82%** | **39.28** | **74.33%** | **5.88%** |
| ALL records | 3.94 | 94.95% | 22.19 | 85.49% | 2.85% |
| SV events | 4.32 | 94.46% | 36.94 | 75.85% | 5.98% |

### Per chromosome: % of genotypes missing, by side

Long-read side (78 founders):

| class | Chr1 | Chr2 | Chr3 | Chr4 | Chr5 |
|---|---:|---:|---:|---:|---:|
| SNP | 3.47 | 5.98 | 9.56 | 6.65 | 3.32 |
| short variant | 2.44 | 3.87 | 6.60 | 4.21 | 1.98 |
| SV | 3.07 | 4.55 | 7.40 | 5.00 | 2.18 |
| SV events | 3.93 | 5.75 | 9.63 | 6.73 | 3.03 |
| ALL records | 3.20 | 5.45 | 8.82 | 6.02 | 2.96 |

Short-read side (153 founders):

| class | Chr1 | Chr2 | Chr3 | Chr4 | Chr5 |
|---|---:|---:|---:|---:|---:|
| SNP | 13.52 | 14.82 | 13.30 | 13.40 | 13.13 |
| short variant | 15.95 | 16.83 | 15.89 | 16.29 | 15.49 |
| SV | 25.01 | 25.32 | 26.35 | 27.14 | 25.16 |
| SV events | 23.52 | 24.38 | 24.61 | 25.94 | 23.00 |
| ALL records | 14.44 | 15.56 | 14.23 | 14.46 | 14.04 |

Records per chromosome (all classes): 2,164,425 / 1,472,467 / 1,603,653 / 1,375,550 / 1,920,293.
For comparison, arch3 Chr4 (the previous panel, 1,368,120 records) in the same script: long-read missing SNP 6.56%,
short variant 4.14%, SV 4.81%; short-read missing SNP 17.67%, short variant 21.21%, SV 38.25%. The lower short-read
missingness on arch3v2 is consistent with its fix 1 (short-read genotypes restored in trimmed bubbles), the only
change that adds short-read genotypes.

### Records retained by max-#missing threshold (genome-wide)

| max_miss | SNP %kept | short %kept | SV %kept | ALL %kept |
|---:|---:|---:|---:|---:|
| 0 | 22.91% | 14.90% | **3.98%** | 20.49% |
| 1 | 31.76% | 21.25% | 6.02% | 28.55% |
| 5 | 43.64% | 32.23% | 10.75% | 40.03% |
| 10 | 49.98% | 39.80% | 15.23% | 46.61% |
| 25 | 61.23% | 56.23% | 29.84% | 59.19% |
| 50 | 83.63% | 84.11% | 74.95% | 83.51% |
| 100 | 96.27% | 96.66% | 92.90% | 96.28% |
| 150 | 97.05% | 97.25% | 93.97% | 97.02% |

A strict `F_MISSING <= 0.05` filter (at most 11 missing of 231) would keep between 15.23% (10 missing) and 29.84%
(25 missing) of SV records, i.e. discard most of them. Not usable for SVs.

## Implications

1. **PanGenie + short reads is the SV genotyping bottleneck.** Not the long-read side, not the k-mer panel: the
   short-read side misses about a quarter of its genotypes at SVs, about twice its rate at SNPs.

2. **The MAR (called-mask) projection is the only defensible default for SVs.** At a typical SV record about 39 of the
   153 short-read founders are `.`; "treat `.` as REF" would count them as non-carriers and under-call SV AF.

3. **Both projection modes use the called mask** (patched 2026-05-21; `ALGORITHM.md` §6). The window/star2 path used to
   skip it.

4. **p80 doesn't probe this failure mode.** p80 is long-read-only, where missingness is about 5% genome-wide (2-10% by class and chromosome). The
   pathology lives on the short-read × SV intersection that p80 excludes by design; p80 results about SV inference
   quality do not transfer to the 231 panel.

5. **25.05% of SV records (25.78% of SV events) have more than 50 of 231 founders missing.** At very high missingness
   AF estimator variance grows whichever convention is used: propagate per-record uncertainty (`n_called`, `se`) or
   treat that slice as less reliable.

6. **Long-read missingness varies by chromosome** (SNPs 3.32% on Chr5 to 9.56% on Chr3) while the short-read side is
   flat across chromosomes; on the long-read side SNPs are missing more often than SVs.

## Methodology notes

- `var_called[f, r] = 1` iff founder f's GT at record r is not `.`. Built by `build_var_pa.py` alongside `var_pa`.
- Long-read side = the 78 samples of `panel/arch3v2/chr1/cactus_78_chr1_haploid_gapmasked.vcf.gz`; short-read side =
  the other 153 of the 231 founders. 5772 and 9947 are short-read founders: dropped as long-read founders (assembly
  problems, see `panel/graph/README.md`); genotyped from short reads instead. (`data/sv_panel_to_accession_id.tsv` has
  82 assemblies; minus `data/exclude_list.txt` (the assemblies of 5772 and 9947) gives 80; 6910 and 7275 are not among
  the 231 founders, which leaves the 78.)
- arch3v2's gap mask sets long-read REF calls inside a founder's own gap bubble to missing; that is counted here as
  long-read missingness.
- This is panel-side missingness (founder GT availability). Pool-side sampling noise is a separate, orthogonal source of
  AF variance.
