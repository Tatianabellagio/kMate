# panel/arch3v2 — the 231-founder panel, arch3 with four fixes

**Status: the production panel (adopted 2026-10-22; cohort run `analysis/grenenet_selection/common/rerun_arch3v2/`).** `analysis/grenenet_selection/lib.py` defaults to
`KMATE_PANEL=arch3v2`; every arch3v2 output carries `arch3v2` in its path. arch3 (`panel/arch3/`,
`data/kmer_pa_231_arch3_filt2inv/`) is left untouched and is used only to reproduce arch3-era outputs
(`KMATE_PANEL=arch3`). Scripts not yet ported refuse to start under arch3v2 (`lib.PANEL_AWARE`).

## What changed against arch3 (decided 2026-10-19)

1. **Fix 1 — short-read genotypes restored in bubbles `bcftools merge` had trimmed.**
   `panel/arch3/transfer_id_annotation.py` dropped every PanGenie record whose REF string differed from the catalogue's.
   `bcftools merge` (`panel/pangenie_genotyping/scripts/merge_vcfs.sh`) trims a base shared by REF and every ALT, so
   1,490-2,497 large bubbles per chromosome lost all 153 short-read genotypes although PanGenie had genotyped them
   (e.g. Chr1:759, catalogue `TTT>TGT,TT`, merged PanGenie `TT>TG,T`; every per-founder PanGenie VCF has the catalogue
   form). `transfer_id_annotation.py` here restores the trimmed suffix and matches each ALT to the catalogue allele
   with the same sequence (the arch3 version matched IDs by position when ALT strings differed).
2. **Not applied — fix 2 (re-genotyping the bubbles PanGenie skips because an allele contains N).** Tested on Chr5 and
   rejected on precision: in those bubbles PanGenie's carrier calls are far less precise than elsewhere (SVs 0.35-0.66)
   and no GQ threshold rescues them. Those bubbles stay long-read-only, FLC included.
3. **Records whose REF or ALT contains N are dropped.** They are partly scaffold-gap placeholder sequence.
   The filter also drops records whose only N is a TAIR10 IUPAC ambiguity base (a non-ACGT code in `TAIR10.chr.fa`,
   written as N in the graph and in `TAIR10.chr.iupacN.fa`; no N in ALT): 152 such records in
   `chr{N}/merged_231_chr{N}_kpa.vcf.gz`, 104 of them segregating (0 < AC < AN), i.e. 104 records the final panel would
   otherwise contain (Chr1-5: 46 / 22 / 8 / 28 / 0; e.g. Chr1:13646647, REF `N` where TAIR10 has `W`). Counted 2026-10-23
   (`/global/scratch/users/tbellg/claude_scratch/docs_refresh_20261023/refn.py`). Kept dropped (decided
   2026-10-23: too few to justify a rebuild); state it in the Methods.
4. **Long-read REF genotypes inside a founder's own gap bubble are set to missing.** Where a long-read founder's
   assembly allele crosses a scaffold gap (N), the biallelic decomposition calls it REF at every other variant of the
   bubble, which its assembly does not resolve (`mask_gap_alleles.py`). Carrier calls are kept.
5. **K_pa is built from the merged arch3v2 VCF before the N and monomorphic filters** (`chr{N}/merged_231_chr{N}_kpa.vcf.gz`:
   both sides, gap mask applied, fill-tagged, no record dropped), as arch3's K_pa was built before arch3's monomorphic
   filter. Not from the final panel VCF: `build_kmer_pa.py` rebuilds each founder's haplotype from the records it is
   given and writes REF wherever no record is, so a dropped record would turn a gap founder's N, a missing genotype, or
   an AC=AN carrier into REF k-mers. var_pa and K_pa therefore cover different record sets (they never share an index).
   `src/kmate/build_kmer_pa.py` no longer reads the literal `nan` of k-mer-less bubbles as a k-mer (those columns were
   always removed by the production filter, so this changes no filtered output).

Evidence for 1-4: `analysis/grenenet_selection/notebooks/panel_description/pangenie_n_gaps_flc.ipynb` (data:
`analysis/panel_qc/pangenie_accuracy/n_gaps/`).

## Build (env kmate, compute nodes)

```bash
sbatch panel/arch3v2/build_arch3v2.sh                 # panel, Chr1-5 (array); reads panel/arch3/chr{N}/ intermediates
sbatch --dependency=afterok:<build job> panel/arch3v2/build_kmer_pa_arch3v2.sh   # K_pa (refuses to start before the build)
# then, per chromosome, on a compute node with ~128 GB:
python panel/arch3v2/compare_arch3v2.py N        # var_pa before/after + checks
python panel/arch3v2/compare_kmer_pa.py N        # K_pa before/after: every changed bubble must be a fix-1 or gap-mask one
# variant B (evaluation only): gap founders' carrier calls within 10 bp of their own gap also set to missing
sbatch --export=ALL,VARIANT=adj10 panel/arch3v2/build_kmer_pa_arch3v2.sh   # -> data/kmer_pa_231_arch3v2_adj10_filt2inv/
python panel/arch3v2/compare_kmer_pa.py N adj10                            # -> compare/kmer_chr{N}_adj10*.csv
```

`build_arch3v2.sh`, per chromosome: (0) re-merges the arch3 intermediates with arch3's A4 steps and stops unless the
result equals the production panel (REF, ALT and every genotype); (1) short-read side with fix 1 (transfer → HPRC
`convert-to-biallelic` → fill-tags → het/missing → missing, as arch3 A2); (2) long-read side gap mask; (3) merge,
fill-tags, drop N records, drop monomorphic records; (4) `src/build_var_pa.py`. The PanGenie genotypes themselves,
the catalogue and the long-read multi-allelic genotypes are arch3's, unchanged.

`compare_arch3v2.py` fails unless every change is an intended one: fix 1 only adds records and short-read genotypes
(no long-read genotype and no existing short-read genotype changes); the gap mask and N filter only turn long-read REF
into missing and drop records.

## Outputs

| file | what |
|---|---|
| `chr{N}/merged_231_chr{N}_final.vcf.gz` | the arch3v2 panel VCF |
| `chr{N}/var_pa_231_arch3v2_chr{N}.{var_pa,var_called,meta}.npz` | founder × record matrices |
| `../../data/kmer_pa_231_arch3v2_filt2inv/kmer_pa_Chr{N}.*` | founder × k-mer matrix (filt2inv) |
| `chr{N}/merged_231_chr{N}_kpa.vcf.gz` | the VCF K_pa is built from (before the N and monomorphic filters) |
| `chr{N}/pg_153_chr{N}_haploid.vcf.gz`, `cactus_78_chr{N}_haploid_gapmasked.vcf.gz` | the two sides before merging |
| `chr{N}/gapmask_per_founder.tsv`, `gapmask.log`, `transfer_id.log` | what fix 1 and the gap mask did |
| `chr{N}/merged_231_chr{N}_fix1only_final.vcf.gz`, `chr{N}/fix1only/` | fix 1 alone, for attribution only |
| `compare/chr{N}_classes.csv`, `compare/chr{N}_checks.csv` | var_pa before/after per class, and the checks |
| `compare/kmer_chr{N}.csv`, `compare/kmer_chr{N}_founders.csv` | K_pa before/after, and k-mers per founder |
| `chr{N}/gapmask_adj10*`, `compare/kmer_chr{N}_adj10*.csv` | variant B (evaluated 2026-10-20, not adopted; its K_pa was byte-identical to arch3v2's on Chr1-5; its VCFs and K_pa were deleted) |

## Switching an analysis to arch3v2

- Code reads arch3 by path in many places (e.g. `analysis/grenenet_selection/lib.py` `founder_record_keep` builds
  `panel/arch3/chrN/var_pa_231_arch3_chrN`). Give such code a panel-version parameter; do not edit it in place to point
  at arch3v2, and write every arch3v2-based output under a path or name that says `arch3v2`.
- Never join arch3 and arch3v2 by record order: on Chr1 the records sharing a position come out of `bcftools merge` in a
  different order (bcftools 1.23.1 vs the 1.20 that built arch3 Chr1). Join on `pos:ref>alt`.
- kMate runs on arch3v2 need both new matrices: `--var-pa-prefix` / var_pa from `chr{N}/var_pa_231_arch3v2_chr{N}` and
  `--kmer-pa-prefix ../../data/kmer_pa_231_arch3v2_filt2inv/kmer_pa`.

## Provenance notes

- Reproduction gate: Chr2-5 re-merged from arch3's intermediates identical to production including record order; Chr1
  identical in records and genotypes, order of same-position records different (see above).
- Chr2-5 were built with the first version of `build_arch3v2.sh` (without `annotate -x INFO/F_MISSING`, added for
  Chr1, whose arch3 intermediates carry an older F_MISSING header; F_MISSING is recomputed either way) and its exact
  line-order reproduction gate; Chr1 with the current version.
- arch3's Chr1 merge was run without `--merge none` (its header says so) although `panel/arch3/chr1/jobA4_merge_chr1.sh`
  now has it; arch3 Chr1 has no multi-allelic rows, so this changed nothing.

## Known, not fixed here

- **Indel calls next to an assembly gap may be artefacts (kept, flagged).** Where a long-read assembly stops short of a
  scaffold gap, the reference bases it did not reach decompose as a deletion (or an insertion) in that founder. A
  read-level check with each founder's own short reads (`analysis/panel_qc/gap_adjacent/`) of the founders' indel calls
  within 50 bp of their own gap: simple (anchored) deletions 74 contradicted / 51 supported, simple insertions 22 / 93,
  complex deletions 6 / 55, complex insertions 1 / 48 (the rest undecided); SNPs and MNPs there are 97-98% supported.
  Decided 2026-10-20 to keep them (about a hundred calls genome-wide, too few to matter for burden; keeping them leaves
  the k-mer panel as built). **Any GEA or candidate hit on one of these records must be checked first:** the list is
  `analysis/panel_qc/gap_adjacent/results/gap_adjacent_indel_flags.tsv` (`chrom` = ChrN; join on `key` = `pos:ref>alt`
  within the chromosome; one row per flagged founder, with its read verdict and the record's carriers / called founders).

- The atomic catalogue is built by `annotate_vcf.py` without `vcfwave` (checked 2026-10-24, see the arch3 README);
  the earlier "~0.8% missing" note was wrong.
- `src/kmate/build_kmer_pa.py` skips a founder's VCF record that starts before its bubble (~12 per chromosome), so a
  founder with such an overlapping deletion gets REF k-mers there.
