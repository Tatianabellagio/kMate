# pangenie_genotyping — building the 231-founder haploid panel VCF

Genotypes the **153 short-read founders** (no long-read founder assembly) with PanGenie,
QCs and het-masks them. This is the **short-read genotyping side** of the panel:
its per-side VCFs (under `data/v3qc_tmp/`) are the inputs that the `panel/arch3/`
decomposition ingests (A2/A3) and re-merges by symbolic-ID into the production
panel VCF `panel/arch3/chr{N}/merged_231_chr{N}_final.vcf.gz`.

> **Production panel VCF = `panel/arch3/chr{N}/merged_231_chr{N}_final.vcf.gz`**
> (`docs/PIPELINE_STATE.md` §0), NOT the v3qc_v3 outputs below. arch3 does **not**
> consume `founders_231_v3qc_v3.haploid.vcf.gz` — it re-merges the haploid
> biallelic *side* VCFs (cactus-78 + het-masked-haploid PG-153) from
> `data/v3qc_tmp/` via `bcftools merge --merge none`. The old
> `founders_231_v3qc*.vcf.gz` naive-`norm` merge is **archived / superseded** by
> arch3 (§0). The k-mer index used here for *genotyping*
> (`data/pang_135_pangenie_index`) is also distinct from the in-house production
> `kmer_pa` index in `panel/pangenie_index/`.

## Production chain (`scripts/`)

```
build_ena_manifest.py                         data/ena_manifest.tsv (151 missing ecotypes)
   │
launch_downloads.sh → download_one.sh         raw ENA fastqs  (+ concat_lanes.sh for multi-lane)
   │
launch_preprocess.sh → preprocess_one.sh      Trimmomatic + Clumpify → data/preprocessed/
   │
build_pangenie_index.sh                       data/pang_135_pangenie_index  (genotyping graph index)
   │
launch_pangenie.sh → pangenie_one.sh          PanGenie genotype each founder → data/genotyped/*.vcf.gz
   │
merge_vcfs.sh                                 → data/merged/pangenie_151.vcf.gz
   │
qc_pg_v4_filter.sh                            Step 2 merge (151 + 5772 + 9947) → v3qc_tmp/pangenie_153_raw.vcf.gz
   │
(chain ends here — the v3qc_v2/v3 `bcftools norm -m -any` steps were DELETED 2026-10-01)
```

> **There is only ONE biallelic conversion in this project, and it is not here.**
> `pangenie_153_raw.vcf.gz` is **multi-allelic**; `panel/arch3/` (A2/A3) converts it with the
> HPRC symbolic-ID scripts (`annotate_vcf.py` + `convert-to-biallelic.py`). The old
> `bcftools norm -m -any` route produced `*_bi.vcf.gz` / `founders_231_v3qc_v3.*`, which
> nothing read; those scripts and outputs are gone. See `panel/arch3/README.md` for why
> alignment-based decomposition loses up to ~99% of carriers at some sites.

The **production** 231-founder panel VCF is built downstream by `panel/arch3/`, which
decomposes each multi-allelic side VCF to biallelic by symbolic ID and then merges them
→ `merged_231_chr{N}_final.vcf.gz`.
The `founders_231_v3qc_v3.haploid.vcf.gz` produced by the last step above is the
old single-VCF `norm -m -any` merge, retained for provenance only.

### Long-read side (78 founders) and the 151 → 153 count

The chain above is the **short-read (PanGenie) side**. The **long-read side**
(`data/v3qc_tmp/cactus_78.vcf.gz`, consumed by `panel/arch3/` jobA3) is made in
`panel/graph/`: `subset_longread_founders.sh` subsets the 135-assembly graph VCF
to the 80 assemblies of GrENE-net founders (`data/merged/cactus_pang69_1001g.vcf.gz`;
the "pang69" in the name is historic, the graph is the 135-assembly pang_135) and
then drops 5772 and 9947 → 78 long-read founders, recomputing the INFO tags for
each subset. Why 5772 and 9947 were dropped as long-read founders is in
`panel/graph/README.md`.

The PanGenie side genotypes **151** founders (the `pangenie_151` set, which
already includes 100001/100002 via the xwu-BAM path in `preprocess_one.sh`);
`qc_pg_v4_filter.sh` then GQ≥20-masks those and merges in **5772 and 9947**
(`data/loo_genotyped/{5772,9947}_genotyping.vcf.gz`) at its Step-2 merge → the
**153** short-read founders. 5772 and 9947 were genotyped from their short reads
by PanGenie against the full 135-assembly index (`pangenie_loo_one.sh`), not
leave-one-out; `loo_genotyped/` is only where that script writes. 78 long-read +
153 short-read = the 231-founder panel.

Three short-read founders have the same accession in the graph under another ID:
7273 (No-0) as 7275 (assembly 100765), 7067 (Ct-1) as 6910 (assembly 100645), and
265 (PYL-6) as the pang_69 assembly Pyl-1; 7275 and 6910 are not panel founders.

## Validation (kept, off the build chain)

The PanGenie leave-one-out (LOO) concordance harness checks PG-genotyping
quality against cactus assembly truth for the founders that have both. It does
**not** feed the production panel; kept in place as reusable validation:
`download_loo_one.sh`, `launch_loo_downloads.sh`, `preprocess_loo_one.sh`,
`launch_loo_preprocess.sh`, `launch_loo_pangenie.sh`, `pangenie_loo_one.sh`, and
`loo_concordance.py` (with `data/smoke/smoke_concordance.sh` as a tiny smoke test
for the concordance scorer). Superseded LOO variants (`validate_loo.sh`, the
Beagle-imputed `loo_concord_imputed_one.sh`) are in `scripts/archive/`.

## Prerequisites

These are SLURM jobs written for the Berkeley Savio cluster; `#SBATCH` headers are
site-specific. Each script roots its paths at `$BASE`, which defaults to this
directory (resolved from the script location) — **override `$PANGENIE_GT`** when
launching from an sbatch spool copy outside the source tree. Tools
(`bcftools`/`bgzip`/`tabix`, Trimmomatic, Clumpify/BBMap, PanGenie, and a Python
with `pysam`/`numpy`/`scipy`) and the external inputs are referenced by absolute
conda-env / scratch paths near the top of each script; edit those or place
equivalents on `$PATH`. External inputs to supply:
- the cactus pangenome VCF + GFA, and the TAIR10 reference;
- ENA fastqs for the 151 short-read founders;
- the **graph assembly-ID → accession-ID rename map** (`$SAMPLE_RENAME`, required by
  `pangenie_loo_one.sh`; two columns, `assembly_id`↦`ecotype_id`). Its default
  `data/cactus_sample_rename.txt` is missing; the same 82 rows are columns 1 and 3 of
  `../../data/sv_panel_to_accession_id.tsv`
  (`awk -F'\t' 'NR>1{print $1"\t"$3}'`), which `panel/graph/subset_longread_founders.sh` uses.

## `scripts/archive/`

Superseded earlier panel generations and concluded one-offs (history preserved):
the v1 (`build_v3qc_merged.sh`) and v2 (`build_v3qc_v2_phase_b.sh`,
`haploidize_v3qc_v2_vcf.sh`) finals, older haploidizers
(`haploidize_v3qc_vcf.sh`, `haploidize_merged_vcf.sh`), the rejected
missingness/MAC-filter experiments (`build_v3qc_{lowmiss,nomiss,nomac_f50}_vcf.sh`,
`count_pg_missingness*.sh`, `count_no_pgmac_missingness.sh`,
`count_mac_on_correct_v2.py`), a one-off v2-index builder
(`build_pangenie_index_v3qc_v2.sh`), and the dead `build_cn_from_pangenie.sh`.

`panel/archive_longread_side/` (2026-10-23) holds the original three-step `merge_vcfs.sh`
(its long-read step A is now `panel/graph/subset_longread_founders.sh`, its v1 merge
step C is superseded), `README_GOLDEN_STANDARD.md` and the unused v1/v3qc outputs that
were in `data/merged/` and `data/v3qc_tmp/` (see its README and MANIFEST.csv).
