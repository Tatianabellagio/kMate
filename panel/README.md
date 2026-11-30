# panel/

Construction of the **231-founder reference panel** that kMate estimates against: 78 long-read founders (assemblies in
the cactus pangenome graph) + 153 short-read founders (genotyped with PanGenie). The production panel is **arch3v2**
(since 2026-10-22): `arch3v2/chr{N}/merged_231_chr{N}_final.vcf.gz`, 8,536,388 records, and its matrices
`arch3v2/chr{N}/var_pa_231_arch3v2_chr{N}.*` + `../data/kmer_pa_231_arch3v2_filt2inv/`. `docs/PIPELINE_STATE.md` §0 is
the canonical list of production inputs.

| dir | role |
|---|---|
| `graph/` | The pangenome graph of 135 assemblies (`pang_135`) and the long-read subset step that keeps the 78 long-read founders. The exact graph command and the reason 5772 and 9947 are not long-read founders are in `graph/README.md` (being added). |
| `pangenie_genotyping/` | Short-read side: PanGenie genotyping of the 153 short-read founders (download → preprocess → genotype → QC), plus the leave-one-out (LOO) concordance tooling. Writes the **multi-allelic** side VCFs `pangenie_genotyping/data/v3qc_tmp/{pangenie_153_raw,cactus_78}.vcf.gz` that `arch3/` ingests. See its README. |
| `arch3v2/` | **The production panel**: arch3 with four fixes (short-read genotypes restored in trimmed bubbles, records with N dropped, long-read REF masked inside a founder's own gap bubble, K_pa built before the N and monomorphic filters). Built from arch3's intermediates. See `arch3v2/README.md`. |
| `arch3/` | **The previous panel** (8,489,646 records; kept to reproduce arch3-era outputs, and because arch3v2 is built from its intermediates). The arch decomposition (annotate_vcf + `convert-to-biallelic`, NOT `bcftools norm -m -any`): annotates the graph catalogue, makes each multi-allelic side biallelic by symbolic-ID propagation, merges them into `merged_231_chr{N}_final.vcf.gz` and builds `var_pa_231_arch3_chr{N}.*` (`jobA1..A5`; `jobD1` the Chr1-only atomized matrix). See `arch3/README.md` and `docs/INVESTIGATION_CN_VAR_DECOMPOSITION.md` (why arch replaced norm). |
| `pangenie_index/` | The in-house k-mer index (`pang_135_haploid/ours_Chr{N}_kmers.tsv.gz`) that `kmer_pa` is built from; PanGenie's own index is a comparator only (`pangenie_index/kmer_index_construction.md` §7 has what the comparison shows). Heavy `*.tsv.gz` tables are gitignored (regenerable via `pangenie_index/scripts/build_kmers_tsv.py`). |

## Pipeline (production)

1. **Graph and long-read side** (`graph/`): the pangenome graph of the 135 assemblies (`pang_135`) → the 80
   assemblies of GrENE-net founders → **78 long-read founders** (5772 and 9947 dropped as long-read founders, assembly
   problems, see `graph/README.md`; genotyped from short reads instead) → `pangenie_genotyping/data/v3qc_tmp/cactus_78.vcf.gz`.
2. **Short-read side** (`pangenie_genotyping/`): **153 short-read founders** genotyped by PanGenie against the graph,
   GQ>=20-masked **multi-allelic** side VCF `pangenie_genotyping/data/v3qc_tmp/pangenie_153_raw.vcf.gz`. Het-mask and
   haploidization happen in the decomposition (arch3 A2), not here.
3. **Decomposition** (`arch3/`, A1–A3): graph catalogue annotated, each side made biallelic by `convert-to-biallelic`
   (symbolic-ID propagation). These intermediates stay in `arch3/chr{N}/`.
4. **arch3v2 build** (`arch3v2/build_arch3v2.sh`): short-read side redone with fix 1, long-read gap mask, `bcftools merge`,
   fill-tags, drop records with N, drop monomorphic records → `arch3v2/chr{N}/merged_231_chr{N}_final.vcf.gz`, then
   `src/build_var_pa.py` → `var_pa_231_arch3v2_chr{N}.{var_pa,var_called,meta}.npz`. The merged VCF before the N and
   monomorphic filters is kept as `merged_231_chr{N}_kpa.vcf.gz`.
5. **K_pa** (`arch3v2/build_kmer_pa_arch3v2.sh`): `src/kmate/build_kmer_pa.py` on the in-house index + the `_kpa` VCF,
   filt2inv → `data/kmer_pa_231_arch3v2_filt2inv/kmer_pa_Chr{N}.{kmer_pa,meta}.npz`.

`var_pa` plus `kmer_pa` are the two inputs to `kmate run` / `src/kmate/per_sample_per_chrom.py` (the shim
`src/per_sample_per_chrom.py` forwards to it). See `docs/PIPELINE_STATE.md` §0/§0.1 for the production recipe.
