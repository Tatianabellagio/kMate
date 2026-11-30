# panel/graph: the pangenome graph (pang_135) and the 78 long-read founders

The long-read side of the 231-founder panel starts here: a Minigraph-Cactus pangenome graph of 135 *A. thaliana*
assemblies plus TAIR10 (`pang_135`, Cactus output name `pang_1001gplus_all`), its VCF, and the subset of that VCF to the
78 GrENE-net founders whose genotypes come from their assemblies. The graph itself was built once, on the Carnegie
cluster, and lives outside the repo; this folder holds the exact scripts and inputs that built it, the evidence, and the
scripted subset step.

| file | what |
|---|---|
| `run_cactus_all.sh` | the script that built the graph, byte-for-byte as run (provenance header added) |
| `seqfile.txt` | its seqfile: 136 lines, TAIR10 + 82 + 53 assemblies, paths as on the Carnegie cluster |
| `setup_pang_1001gplus.sh` | made `TAIR10.chr.fa` (its step 1); its other steps set up the off-path 82-assembly graph |
| `chr_only_82.sh` | chromosome extraction for the 82 1001G+ assemblies (reconstructed; verified by `check_chr_only.sh`) |
| `extract_chr_only_pang69.sh`, `netnew_pang69.txt` | chromosome extraction for the 53 pang_69 assemblies, as run, and its input list |
| `check_chr_only.sh` | re-extracts all 136 inputs from their sources and compares (result of job 40419721: `check_chr_only_result.txt`; `logs/` is gitignored) |
| `assemblies_135.tsv` | one row per graph sample: collection, FASTA paths, accession name and ID, GrENE-net founder, panel role, collaborator QC flags |
| `versions.tsv` | tool versions with the evidence for each |
| `subset_longread_founders.sh`, `remap_conflict.py` | 135 -> 80 -> 78 subset with INFO tags recomputed for each subset |
| `private_alleles_per_assembly.{py,sh,tsv}` | private alleles and INFO/CONFLICT records per assembly in the graph VCF (QC table) |

## 1. Assemblies (external)

| set | n | source | chromosome-only FASTA used |
|---|---|---|---|
| reference | 1 | TAIR10 (Col-0), `/global/scratch/users/tbellg/pang/ref_gen/TAIR10.nuclear.Chr.fa` | `pang_1001gplus/20260209_Exposito-Alonso/chr_only/TAIR10.chr.fa` |
| 1001G+ | 82 | Exposito-Alonso collaboration delivery 2026-02-09, `pang_1001gplus/20260209_Exposito-Alonso/01_assemblies/<id>.scaffolds_contigs.fa.gz` (assembly IDs 1000xx-1010xx; accession mapping `data/sv_panel_to_accession_id.tsv`, collaborator QC `data/request_assemblies_for_Moi.csv`) | `.../chr_only/<id>.chr.fa` |
| pang_69 | 53 | Lian et al. 2024, 69 accessions (edmond.mpg.de doi:10.17617/3.AEOJBL), `pang_69/upload_genome/<acc>.fasta`: the 72 FASTAs there minus Col-0 (= TAIR10) and the 18 accessions already among the 82 | `pang_69/chr_only/<acc>.chr.fa` |

Paths are under `/global/scratch/users/tbellg/pang/` (= `/global/home/users/tbellg/scratch/pang`, a symlink; on the
Carnegie cluster `/home/tbellagio/scratch/pang`). Each input is Chr1-Chr5 only:

```bash
samtools faidx 01_assemblies/<id>.scaffolds_contigs.fa.gz Chr1 Chr2 Chr3 Chr4 Chr5 > chr_only/<id>.chr.fa   # the 82
samtools faidx pang_69/upload_genome/<acc>.fasta Chr1 Chr2 Chr3 Chr4 Chr5 > pang_69/chr_only/<acc>.chr.fa # the 53
samtools faidx ref_gen/TAIR10.nuclear.Chr.fa Chr1 Chr2 Chr3 Chr4 Chr5 > chr_only/TAIR10.chr.fa             # reference
```

`check_chr_only.sh` re-ran these on 2026-10-23: TAIR10 and the 82 are byte-identical, the 53 identical in sequence
(they differ only in line wrapping). Organelle and unplaced contigs are not in the graph.

## 2. The graph (exact command)

`run_cactus_all.sh`, SLURM job 56180 on the Carnegie BSE cluster, 2026-04-27 16:08 -> 2026-05-01 00:46 (-0700),
Cactus v3.1.0 (commit 16fae1c8), Toil 9.1.2, conda env `pang`:

```bash
cactus-pangenome jobstore seqfile.txt --outDir output --outName pang_1001gplus_all --reference TAIR10 \
    --haplo --vcf --gfa --gbz --giraffe \
    --mgCores 16 --mapCores 16 --consCores 32 --indexCores 32 --workDir <toil_work> --maxDisk 500G
```

No `--maxLen` and no `--clip` option, so Cactus defaults apply. The steps it ran, copied from the run log
(`/global/scratch/users/tbellg/pang/pang_1001gplus/pang_all/logs/pang_1001gplus_all.log`; `ChrN` per chromosome):

1. SV graph, incremental from TAIR10 in three batches: `minigraph -c -xggs -t 16 TAIR10.fa <assemblies...>`
   (minigraph 0.21-r606; assembly order chosen by Cactus from `mash dist`).
2. Each assembly mapped to it: `minigraph mg.gfa <asm>.fa -o <asm>.gaf -c -xasm -t 16`, then
   `gaf2unstable <asm>.gaf -g mg.gfa | gaffilter - -r 5.0 -m 0.25 -q 5 -b 250000 -o 0 -i 0.5`.
3. Split by chromosome and aligned per chromosome with `cactus_consolidated` (base-level alignment).
4. Full graph per chromosome: `gfaffix ChrN.vg.gfa --check_transformation --dont_collapse TAIR10#[.]*`, then
   `clip-vg ChrN.vg.gfaffixed -f -e TAIR10 -d _MINIGRAPH_ -L | vg mod -X 1024 - | vg paths -x - -n -Q TAIR10 | vg clip -d 1 - -P TAIR10 | vg ids -s -`.
5. **Clipped graph** (the default output: `.gbz`, `.gfa.gz`, and the source of the VCF):
   `clip-vg ChrN.vg -f -e TAIR10 -d _MINIGRAPH_ -u 10000 -a _MINIGRAPH_ -o ChrN.vg.clip.bed | vg clip -d 1 - -P TAIR10 | vg clip -sS - -P TAIR10`.
   `-u 10000` removes every stretch of assembly sequence of 10 kb or more that is not aligned to the rest of the graph
   (alignment to the `_MINIGRAPH_` backbone path alone does not count, `-a`). Novel sequence of 10 kb or more that
   aligns nowhere is therefore absent from the graph, the VCF and the panel; shorter unaligned sequence stays.
6. VCF: `vg deconstruct pang_1001gplus_all.ChrN.clip.vg -P TAIR10 -C -a -t 31` (all snarls, nested included, reference
   TAIR10; written as `pang_1001gplus_all.raw.vcf.gz`), then
   `vcfbub --input pang_1001gplus_all.ChrN.clip.raw.vcf.gz --max-ref-length 100000 --max-level 0 | bcftools view -e AC=0`,
   and `bcftools concat` of the five chromosomes -> **`output/pang_1001gplus_all.vcf.gz`** (5,214,959 records, 135
   haploid samples, multi-allelic bubbles, INFO CONFLICT/AC/AF/NS/AN/LV/PS/AT). vcfbub drops sites whose REF allele is
   longer than 100 kb and replaces them by their child sites ("bubble popping"), and keeps only top-level sites
   (`--max-level 0`) apart from those children; so no record has a REF allele over 100 kb, and nested variation inside
   a kept top-level site is represented only through that site's alleles.
7. Giraffe indexes come from a further-filtered graph (`vg clip -d 2 -P TAIR10 -m 1000`, `.d2.*`); they are not used by
   the panel.

The graph has 135 samples because TAIR10 is the reference path, not a sample. The PanGenie genotyping index
(`panel/pangenie_genotyping/data/pang_135_pangenie_index*`) and the in-house k-mer index (`panel/pangenie_index/`) are
built from this same VCF/graph.

## 3. Long-read founders: 135 -> 80 -> 78

`sbatch panel/graph/subset_longread_founders.sh` (env kmate):

1. rename the 82 1001G+ samples from assembly ID to accession ID (`data/sv_panel_to_accession_id.tsv`, columns 1 and 3);
2. keep the accessions that are GrENE-net founders (`data/vcf_samples_231.txt`): 80 (the other two of the 82, 6910 Ct-1
   and 7275 No-0, are not founders; the 53 pang_69 assemblies keep their names and are not used as founders)
   -> `panel/pangenie_genotyping/data/merged/cactus_pang69_1001g.vcf.gz`;
3. drop the two assemblies in `data/exclude_list.txt` (101003 = 5772 Set-1, 100852 = 9947 Ped-0)
   -> `panel/pangenie_genotyping/data/v3qc_tmp/cactus_78.vcf.gz`, the input of `panel/arch3` jobA3.

At each step the INFO tags are recomputed for the samples in the file: `remap_conflict.py` renames the INFO/CONFLICT
sample names to accession IDs and keeps only the file's samples, then `bcftools +fill-tags -- -t AC,AN,AF,NS`. Records
are not filtered (records with AC=0 in the subset stay, as before). The file name `cactus_pang69_1001g` is historic:
it is the 135-assembly graph, not the 69-assembly pang_69 graph; it is kept because arch3 and the docs cite it.

Three short-read founders have the same accession in the graph under another ID: 7273 (No-0) as 7275 (assembly 100765),
7067 (Ct-1) as 6910 (assembly 100645), and 265 (PYL-6) as the pang_69 assembly Pyl-1.

### Why 5772 and 9947 are not long-read founders

Set-1 (5772, assembly 101003) and Ped-0 (9947, assembly 100852) have assemblies in the graph, but their genotypes in the
panel come from their short reads, genotyped by PanGenie against the full 135-assembly index (`pangenie_loo_one.sh`;
not leave-one-out) like the other short-read founders. The collaborators who
produced them did not recommend either one (`data/request_assemblies_for_Moi.csv`, "Best for Moi" = "?"): 101003 for
heterozygosity ("too many variants"), 100852 for low coverage (about 10x ONT, low for an ONT assembly). Their k-mers do
not fit the accession: the k-mer content of the 101003 assembly is almost identical to that of the T980 assembly 100954
(Jaccard 0.964) and far from Set-1's own 1001 Genomes short reads (0.300), so 101003 appears to be a mislabelled copy of
T980 (`data/flag_list.tsv`). 101003 is also named in INFO/CONFLICT (sites where an assembly aligns to more than one
place) at 11,992 records of the graph VCF, against 0 for the median assembly and 441 for the next highest, which fits a
duplicated or collapsed-heterozygous assembly. The founders' short-read genotypes disagreed with their assemblies more than for almost any
other founder (genotype concordance 86.3% for 5772 and 89.6% for 9947, two of the five lowest of 75 founders,
`docs/RESULTS_LOG.md` 2026-05-02; for 100852, 30.3% disagreement, fourth worst, `data/flag_list.tsv`); the errors of
the low-coverage 100852 assembly are fixed into the graph, while short-read genotypes can be filtered by genotype
quality (`data/flag_list.tsv`). Both assemblies are therefore excluded as long-read founders (`data/exclude_list.txt`).

### Tag fix (2026-10-23)

Before 2026-10-23 the 80- and 78-sample files kept INFO/AF and INFO/NS from the 135-sample graph VCF (e.g. Chr1:751
AF=0.0095, NS=105 in a 78-sample file with AC=0, AN=57) and INFO/CONFLICT listed graph names of assemblies not in the
file (CONFLICT=101003 in cactus_78). `bcftools view -s` had already recomputed AC and AN. The files below were backed up
to `/global/scratch/users/tbellg/claude_scratch/longread_tags_backup_20261023/` and rewritten with the step above;
genotypes are unchanged (digest of `bcftools query -f '[%GT]'` identical before and after, as are CHROM/POS/ID/REF/ALT,
the other INFO tags and the sample list; logs in that folder):

| file | records | '[%GT]' md5, before = after | record digest, before = after |
|---|---|---|---|
| `panel/pangenie_genotyping/data/merged/cactus_pang69_1001g.vcf.gz` | 5,214,959 | `35d4628ca95872e0439a164cdfb76635` | `5959752a01026024183c6bad1283ca6e` |
| `panel/pangenie_genotyping/data/v3qc_tmp/cactus_78.vcf.gz` | 5,214,959 | `d0cfa7ed5d69f0b72fb2b9bf4131f3bb` | `e6f0e4a919a1721672714734a15812ff` |
| `panel/arch3/chr1/cactus_78_chr1.vcf.gz` | 1,320,800 | `2a8d18d43314641d868b693ad564f5f2` | `b33056c5b385d47d3168cfe5c3cf76a6` |
| `panel/arch3/chr1/cactus_78_chr1_annotated.vcf` | 1,320,800 | `2a8d18d43314641d868b693ad564f5f2` | `abbec632d254ef55f6350f0e1da0002c` |
| `panel/arch3/chr2/cactus_78_chr2.vcf.gz` | 846,877 | `1e6aaf00f0de17bf7938a40aa5578f4b` | `91e6cfc746d8666ab5c081bb239a8e29` |
| `panel/arch3/chr2/cactus_78_chr2_annotated.vcf` | 846,877 | `1e6aaf00f0de17bf7938a40aa5578f4b` | `7fe70920983a6b212f4abfa57ac46bd2` |
| `panel/arch3/chr3/cactus_78_chr3.vcf.gz` | 1,005,720 | `86177564afaf4a2cf12eafbc536b9318` | `3bbcb37f959356ba8b28da03bb8148f8` |
| `panel/arch3/chr3/cactus_78_chr3_annotated.vcf` | 1,005,720 | `86177564afaf4a2cf12eafbc536b9318` | `3e004d44573965cb6fdfae7164dd4eda` |
| `panel/arch3/chr4/cactus_78_chr4.vcf.gz` | 848,811 | `a65c26f536a43c851876b967ea9491f8` | `c39716f19b54ffba85e06aa9dd7172bc` |
| `panel/arch3/chr4/cactus_78_chr4_annotated.vcf` | 848,811 | `a65c26f536a43c851876b967ea9491f8` | `17dc7e2eaa29542e484680ad68e0724e` |
| `panel/arch3/chr5/cactus_78_chr5.vcf.gz` | 1,192,751 | `a9c119099a551eb37d234e8ac1522a8f` | `3aa7efdcadf936dcae44adf47f7f3795` |
| `panel/arch3/chr5/cactus_78_chr5_annotated.vcf` | 1,192,751 | `a9c119099a551eb37d234e8ac1522a8f` | `335053c2adca47c8f00ac41e98232b41` |

Nothing downstream read the changed tags: the arch3 biallelic/haploid files carry only INFO/ID, and arch3v2 recomputes
AC/AN after merging; arch3v2's step 0 digest compares CHROM/POS/REF/ALT/GT only. The subset rebuilt from the graph VCF
reproduces the May files genotype for genotype, which also confirms that `cactus_pang69_1001g.vcf.gz` was cut from
`pang_1001gplus_all.vcf.gz`.

## 4. Off-path graphs (archived)

`/global/scratch/users/tbellg/pang/archive_offpath_2026-10-23/` (README + MANIFEST): the 82-assembly no-cap test graph
(`pang_nocap`), the first 69-assembly graph (`pangraph_output`, `run_cactus*`), the vg giraffe and vg construct tests,
the `sv_panel` experiments and Toil leftovers. The 82-assembly graph with `--maxLen 10000`
(`pang_1001gplus/pang`, "pang_82") is off-path but stays in place because `benchmarks/p80` and `benchmarks/vs_vg_giraffe`
read it.
