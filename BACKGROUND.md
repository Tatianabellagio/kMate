# Background — why this project exists, and why the approach is what it is

This file captures the reasoning that led to the current method. `HANDOFF.md` is the current-state pointer + next-steps queue. Read this if you need the *why*.

---

## The problem

Estimate **structural variant (SV) and SNP allele frequencies** in evolved Pool-seq populations from the **GrENE-Net** experiment.

- 2,415 evolved Pool-seq libraries (`MLFH*`), 8 SEEDMIX founder-pool replicates.
- Founder panel: 231 *A. thaliana* ecotypes, of which **78 are long-read founders** with assemblies in the cactus pangenome graph (5772 and 9947 were dropped as long-read founders, assembly problems, see `panel/graph/README.md`; genotyped from short reads instead); the remaining **153 are short-read founders genotyped with PanGenie** from public 1001 Genomes short reads.
- Existing SV frequency method: **freqk** (k-mer-based per-sample AF). Suffers at low coverage and for SVs with non-unique flanking k-mers.

Goal: a more accurate per-sample SV allele-frequency table that slots into the downstream GEA pipeline.

---

## The method, in one line

**`kMate`**: per-sample k-mer Poisson EM on the 231-founder simplex, projected through a founder × variant matrix (`var_pa_231_arch3`):

```
c_k ~ Poisson( λ · h^T · kmer_pa[:, k] )   for each panel k-mer k
AF_r = h^T · var_pa[:, r]                  for each VCF record r
```

Joint EM across all ~80M panel k-mers buys identifiability for the 231-vector `h`, then a linear projection through `var_pa` gives per-record SNP + INS + DEL + SV alt frequencies in one pass. See `ALGORITHM.md` (algorithm + math; the old `CACTUS_EM_MATH.md` is folded into it, in `old_docs/`).

The current kMate pipeline **replaced** an earlier hapFIRE-projection approach (run hapFIRE on SNPs, project its founder-frequency vector onto SVs via a founder × SV genotype matrix). The architectural pattern — recover `h` once, project to many variants — is the same; the inference is now k-mer-EM rather than HARP per-LD-block + CVXPY.

---

## Why a founder-mixture model (and not direct per-SV genotyping)

**hapFIRE** (Wu, Exposito-Alonso lab) and **HARP** (Kessner et al. 2013, PMID 23364324) demonstrated that recovering whole-genome founder frequencies from pool-seq is feasible and that per-SNP frequencies fall out as a linear projection. Conceptually similar to **HAF-pipe** but uses LD-defined haplotype blocks instead of fixed windows.

### Why we cannot just feed SVs into HARP

HARP's likelihood is **per-base**: each read contributes `P(observed base | true base, qual)` at SNP positions, summed over reads. The SNP-table format literally has A/C/G/T columns per haplotype per position. SVs don't fit that model — a deletion or insertion isn't a base substitution; the evidence is split reads / discordant pairs / coverage shifts. Making HARP SV-native would require replacing the entire per-base likelihood — a real rewrite.

### Why kMate instead of "hapFIRE then project"

Three reasons (see `old_docs/METHODS_TRIED.md` for the historical design-space map):

1. **Single pipeline handles SNPs + INS + DEL + SVs natively** — k-mer EM doesn't care what kind of variant the k-mer flanks.
2. **Graph-aware k-mers are richer evidence than per-SNP windows** — pangenome bubbles produce 16-32 k-mers per allele, capturing SV breakpoints directly.
3. **~3× faster end-to-end** than hapFIRE on real pool-seq samples (hapFIRE's Phase 2 HARP loop is serial across LD blocks).

kMate and hapFIRE agree at R²=0.996 on SNPs in real SEEDMIX_S1 — same inverse problem, different inference routes. kMate adds SVs; hapFIRE can't.

---

## Known limitations of this approach

In rough priority for downstream GrENE-Net analysis (current kMate era):

1. **Recombination violates the "every haplotype = a clean founder" assumption.** Evolved GrENE-Net samples have 1–3 generations of recombination → per-block ancestry. Production for the heavily-selfing GrENE-Net cohort is `--unit chrom` (one mixture per chromosome). For genuinely recombinant pools, a finer unit (`--unit bp`) can help; the anchored+smoothed 'star2' window recipe (global-anchor + HMM-smooth) is now an **opt-in** behind `--no-local-only`, not the default (windows are fit local-only). In the recombinant benchmarks the star2 window_200kb recipe won on the hardest n50_g3 regime by a narrow margin.
2. **Cactus-vs-PG k-mer asymmetry (+41% cactus h-bias).** Cactus founders have richer k-mer fingerprints (CV 2.6% across founders) than PanGenie-genotyped founders. The EM weighs k-mer evidence and over-credits cactus founders. Hurts the ~0.58% of records where carrier rates differ extremely (PG-specific variants, mostly Chr1q knob Mb 21-23). Mitigation strategies explored in `old_docs/BALANCING_KMERS.md`; the k-mer filter `filt2inv` is **decided** (chosen 2026-05-27, invariant-drop added 2026-05-29). The EM weight $\omega_k=1/m_b$ was the pre-fix mitigation; it remains the **window-mode** weight, but for **global mode** (the production estimator) it was **superseded 2026-07-06** by the per-founder M-step normalization + `--kmer-weight uniform` (which removes the imbalance at its source). See `docs/FOUNDER_NORMALIZATION_FIX.md` and `docs/PIPELINE_STATE.md` §0.
3. **`var_pa` GT disagreement at multi-allelic atomization sites.** `bcftools norm -m -any` produced spurious per-founder carrier calls at SNPs adjacent to INDELs/SVs (`old_docs/OUTLIERS_SUMMARY.md`). **Fix in current production**: arch decomposition (annotate_vcf + convert-to-biallelic) avoids `norm -m -any` entirely. See `docs/INVESTIGATION_CN_VAR_DECOMPOSITION.md`.
4. **231-simplex identifiability.** With many near-identical founder haplotypes, multiple `h` solutions are near-optimal. Per-ecotype recovery is noisy; aggregates (sums over multiple carriers) are accurate.
5. **Beagle imputation hard-rejected for SVs.** LOO testing showed −25 to −30 pp concordance loss on small/medium SVs. Production VCF keeps PanGenie SV calls unimputed. See `panel/archive_longread_side/pangenie_genotyping/data/merged/README_GOLDEN_STANDARD.md`.
6. **Centromere alignment dead zone (Chr1 Mb 14–17 and pericentromeric regions on all chroms).** Structural; not fixable at EM or `var_pa` level. ~30% of per-SNP outliers live there.

---

## Data provenance

- **Production panel VCF**: `panel/arch3v2/chr{N}/merged_231_chr{N}_final.vcf.gz` — arch3v2 (production since 2026-10-22), the 231-founder biallelic haploid panel (graph-annotated, symbolic-ID decomposed, four fixes against arch3; 8,536,388 records; `panel/arch3v2/README.md`). The previous panel, arch3 (`panel/arch3/chr{N}/merged_231_chr{N}_final.vcf.gz`), is kept for reproduction. `panel/pangenie_genotyping/data/merged/founders_231_chr.vcf.gz` is the pre-Arch 3 mixed-ploidy catalog *(archive)*; see `panel/archive_longread_side/pangenie_genotyping/data/merged/README_GOLDEN_STANDARD.md`.
- **GrENE-Net SNP VCF** (`greneNet_final_v1.1.recode.vcf`): 231 founders, ~3.24M SNPs. Used by hapFIRE in the methods-comparison column and as a `var_pa` second-source in the Fix 2 hybrid `var_pa`. Note: the VCF header lists 232 names but the 232nd is blank.
- **Pangenome graph**: the panel is built on the 135-assembly graph `pang_135` (`/global/scratch/users/tbellg/pang/pang_1001gplus/pang_all/output/pang_1001gplus_all.vcf.gz`; construction in `panel/graph/README.md`). `/home/tbellagio/scratch/pang/pang_1001gplus/pang/output/pang_1001gplus_82acc.vcf.gz` (minigraph-cactus on 82 long-read assemblies, the 82 rows of `data/sv_panel_to_accession_id.tsv`) is an earlier graph, not the panel's. The 78 long-read founders exclude 5772 and 9947: dropped as long-read founders (assembly problems, see `panel/graph/README.md`); genotyped from short reads instead. Historical labeling query: `old_docs/CACTUS_ASSEMBLY_LABELING_QUERY.md`.
- **PanGenie genotypes**: the 153 short-read (PG) founders — 151 genotyped from public short reads (ENA PRJNA273563 + PRJNA30811; incl. 100001/100002 via xwu BAMs) plus 2 leave-one-out genotyped founders (5772, 9947). See `panel/pangenie_genotyping/README.md` for the 151→153 breakdown.
- **Production kmer_pa matrices**: var_pa — `panel/arch3v2/chr{N}/var_pa_231_arch3v2_chr{N}.{var_pa,var_called,meta}.npz`; kmer_pa — `data/kmer_pa_231_arch3v2_filt2inv/` (in-house index + filt2inv, built from `panel/arch3v2/chr{N}/merged_231_chr{N}_kpa.vcf.gz`). arch3's `var_pa_231_arch3_*` and `kmer_pa_231_arch3_filt2inv/` are the previous panel's. The k-mer-filter decision is **closed** (filt2inv); global-mode production weighting is now per_founder + `--kmer-weight uniform` (window keeps $\omega_k=1/m_b$; superseded 2026-07-06 for global mode — see `docs/FOUNDER_NORMALIZATION_FIX.md`). See `docs/PIPELINE_STATE.md` §0. The earlier candidate builds under `data/kmer_pa_231_v3qc_v3*` (raw, `_filt2`, `_mixedloose`, `_subsamp*`, …) and `kmer_pa_231_v3`/`var_pa_231_v3` are all *(archived)*.
- **Existing hapFIRE outputs from Xing Wu** for the SEEDMIX samples: `/carnegie/nobackup/scratch/xwu/GrENE_net/hapFIRE_frequencies/seed_mix/s{1..8}_ecotype_frequency.txt`. For the 2,415 evolved samples: `…/hapFIRE_frequencies/samples/ecotype_frequency/MLFH*_ecotype_frequency.txt`.

---

## References

- **hapFIRE source**: github.com/xingwu2/hapFIRE (also github.com/moiexpositoalonsolab/HapFIRE). Local copy: `/carnegie/nobackup/scratch/xwu/haplotype_frequency_estimation/hapFIRE_sourcecode/`.
- **HARP**: Kessner et al. 2013, *Mol Biol Evol* — pubmed.ncbi.nlm.nih.gov/23364324/. Binary at `…/hapFIRE_sourcecode/bin/harp` (must be on PATH for hapFIRE to invoke it).
- **HAF-pipe**: Tilk et al. 2019 — conceptual sibling using fixed windows instead of LD blocks.
- **GrENE-Net pipeline / grenedalf** for downstream allele-frequency analysis once the SV table is produced.
