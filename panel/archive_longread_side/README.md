# panel/archive_longread_side

Superseded long-read-side scripts, docs and outputs, archived 2026-10-23 when the long-read subset step moved to
`panel/graph/subset_longread_founders.sh` (see `panel/graph/README.md`). Mirrors the original tree under `panel/`.
Moved with plain `mv` (files) or copied (the original `merge_vcfs.sh`, whose live version keeps one step). Nothing live
reads any of these (checked by grepping tracked files and the panel/ scripts).

| archived | what it was | replaced by |
|---|---|---|
| `pangenie_genotyping/scripts/merge_vcfs.sh` | the full original: step A (135-assembly graph VCF -> 80 GrENE-net founders, `cactus_pang69_1001g.vcf.gz`, INFO AF/NS/CONFLICT left at their 135-sample values), step B (merge of the 151 PanGenie VCFs), step C (the v1 `founders_231_chr.vcf.gz`) | step A: `panel/graph/subset_longread_founders.sh`; step B: still `pangenie_genotyping/scripts/merge_vcfs.sh`; step C: `panel/arch3` / `panel/arch3v2` |
| `pangenie_genotyping/data/merged/README_GOLDEN_STANDARD.md` | doc of the v1 `founders_231_chr` catalog (kept for its no-imputation and het-to-missing rationale, cited by `BACKGROUND.md`) | `panel/arch3v2/README.md` |
| `pangenie_genotyping/data/merged/cactus_overlap_80.txt` | the 80-founder list written by merge_vcfs.sh step A | computed inside `panel/graph/subset_longread_founders.sh` (same 80 IDs, same order) |
| `pangenie_genotyping/data/merged/founders_231_chr.vcf.gz.tbi`, `founders_231_chr.haploid.vcf.gz.tbi` | orphan indexes of deleted v1 VCFs | none |
| `pangenie_genotyping/data/merged/founders_231_chr.haploid.no_missing.vcf.gz(.tbi)` | v1 haploid catalog, no-missing variant | `panel/arch3v2` |
| `pangenie_genotyping/data/v3qc_tmp/pangenie_153_filled.vcf.gz(.tbi)` | fill-tags intermediate of `qc_pg_v4_filter.sh` steps 3-4 (their product `data/v3qc/pangenie_153_qc.vcf.gz` is not on the arch3 path; arch3 reads `pangenie_153_raw.vcf.gz`); the script regenerates it if rerun | none needed |
| `pangenie_genotyping/data/v3qc_tmp/pangenie_153_qc_mac2.vcf.gz(.tbi)` | MAC>=2 short-read side of the v1 `founders_231_v3qc` merge (`scripts/archive/build_v3qc_merged.sh`) | `panel/arch3` |
