# benchmarks/p231/ — inputs of the 231-founder benchmarks (arch3v2 panel)

The simulations and fits that use these inputs run from `../simulations/` (run table `runs.py`, config keys `arch3v2`
and `arch3v2_unfilt`). The arch3 inputs these replaced (2026-10-22) are in `../archive/p231_arch3_inputs_2026-10-22/`
(with what was wrong with them); the scripts that ran the benchmarks before `simulations/` are in
`../archive/scripts_before_simulations_2026-10-17/p231/`.

| path | what | built by (`scripts/`) |
|---|---|---|
| `fastas_231n_arch3v2/<founder>.chr.fa`, `.chain` | each founder's Chr1 as the VCF its k-mer panel is built from records it (`panel/arch3v2/chr1/merged_231_chr1_kpa.vcf.gz`), `bcftools consensus -H 1 -M N` (missing genotypes as N, as the k-mer panel treats them), with the TAIR10 → founder chain from the same call | `05_build_fastas_arch3v2.sh` |
| `data/kmer_pa_arch3v2_unfilt/` | the production arch3v2 k-mer panel without its private / invariant k-mer filter (founder-type figure, "all k-mers"); the build asserts that the production filter applied to it gives `data/kmer_pa_231_arch3v2_filt2inv` exactly | `03_build_kmer_pa_unfilt_arch3v2.sh` |
| `data/ld_blocks_arch3v2_r2_0.10_Chr1.tsv` | r² ≥ 0.1 LD blocks of the arch3v2 variant panel (`--unit ld`) | `../simulations/build_ld_blocks.py arch3v2` |
| `data/founders_231_order.txt` | the 231 founders, in the order of every panel's `founders` array (array index of the genome build) | — |

The production panels themselves (`data/kmer_pa_231_arch3v2_filt2inv`, `panel/arch3v2/chr1/var_pa_231_arch3v2_chr1*`)
come from the arch3v2 panel pipeline (`panel/arch3v2/README.md`). `results/` and `archive/` here hold pre-`simulations/`
outputs only.
