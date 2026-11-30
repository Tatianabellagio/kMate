# SV classification: location, TE content, gene content, classes

How every structural-variant event of the panel (arch3v2 since 2026-10-22; arch3 before) gets the labels the paper groups it by: where it lands (location),
what its sequence is (TE content), whether it carries a gene (gene content), and the classes built from them. Each fact
is written once, in one master table, and every analysis reads it from there (burden models: `burden/build_tables.py`;
spectra: `_build_main_fig1_nb.py`; classes figures: `_build_insertion_cargo_rm_nb.py`).

| master table (`results/sv_adaptive_arch3v2/` = `lib.SV_ADAPTIVE`; arch3 in `results/sv_adaptive/`) | one row per | fact | written by |
|---|---|---|---|
| `sv_event_catalog.csv` | SV event (90,627 on arch3v2; 89,940 on arch3) | key (= representative record), kind, size, carriers, call rate, `passes`, flanking bases, location (`context`, the `L_*` layers) | `_sv_event_catalog.py` |
| `graffite/sv_repeat_class_records.csv`, `..._events.csv` | SV record (232,187 on arch3v2; 227,851 on arch3) / event | TE and simple-repeat fraction of the sequence, top family | `_te_classify.py` |
| `asm_genes/insertion_asm_genes_Chr*.csv` | insertion event | placement in a carrier assembly; Liftoff and Helixer genes inside it | `_insertion_asm_genes.py` |
| `tair10_te_derived_genes.csv` | TAIR10 protein-coding gene | `te_gene`: TE-derived, never counted as a gene (also dropped from the location rule) | `_te_derived_genes.py` |
| `helixer_only_proteins.csv` | Helixer-only gene model in a placed insertion | protein class (non-TE paralogue counts as a gene) | `_helixer_only_protein_check.py` |
| `sv_event_gcargo.csv` | SV event | gene content and the classes: `content` (5, burden model 3), `cls` (8), `cls5` | `_sv_gcargo_classes.py` |
| `sv_event_classes.csv` | SV event | `te` (>= 50% TE, burden model 2), `content`, superfamily, size, frame, `replacement`; `loc` (5 locations, no reference-TE layer: "intergenic" there includes SVs in reference TEs; the six-location `context` of the catalogue is the burden models' location) | `_sv_event_classes.py` |

**Location** (`lib.locate`, the project's one rule, called by `_sv_event_catalog.py`): an SV is located by the two
reference bases next to its variable segment (REF and ALT trimmed of their shared first, then last bases;
`lib.flanks`), each flank assigned the first match of CDS > UTR > intron (gene body outside exons) > reference TE
(`transposable_element`) > promoter (1 kb upstream of the TSS, on the gene's strand) > intergenic, the higher-priority
flank winning. Gene models: every `gene` of the TAIR10 GFF (protein-coding and non-coding) without the TE-derived genes
of `tair10_te_derived_genes.csv`. The event takes its representative record's flanks (first by position, as Truvari
`--keep first`).

**Gene content** (`_sv_gcargo_classes.py`): an insertion carries a gene when, in the first carrier assembly that places
it, it holds >= 50% of the CDS of a Liftoff TAIR10 gene, or a Helixer-only model whose protein best matches a non-TE
Col-0 gene; insertions placed in no carrier (no long-read carrier, or placement failed) are classified by TE content
alone. A deletion carries a gene when its REF span holds >= 50% of a TAIR10 gene's CDS (union over isoforms). TE-derived
genes never count.

**Classes**: TE content (mostly TE >= 50%, partly TE 10-50%, simple repeat >= 50% with < 10% TE, nothing identified)
x gene content (known, unannotated, none) -> the 8 classes of `cls`; burden model 2 splits on `te`, burden model 3 on
`content` (TE + partial TE / gene + gene with TE / other).

The rest of this document is the TE content (sections 0-7), then the run order.

---

## 0 · Input: the arch3 panel

`panel/arch3/chr{N}/merged_231_chr{N}_final.vcf.gz`: 231 founders, biallelic, 8.49 M records, from the HPRC
Minigraph-Cactus decomposition (`prepare-vcf-MC/annotate_vcf.py` + `convert-to-biallelic.py`), not from `vcfwave`.
`annotate_vcf.py` writes a type into every record ID (`Chr5-2-INS-…`): `INS` if REF is 1 bp, `DEL` if ALT is 1 bp,
otherwise `COMPLEX` (the ALT path runs through different graph nodes from REF: a replacement, not a pure gain or loss).
Here: 136,621 INS, 36,999 DEL, 54,231 COMPLEX among the SV records.

## 1 · Sites-only SV VCF

`_make_graffite_vcf.py` (via `_submit_graffite_vcf.sh`) → `graffite/sv_sites.vcf`: biallelic, sequence-resolved records
with |len(ALT) − len(REF)| ≥ 50 (**227,851 records**: 173,010 insertions, 54,841 deletions), genotypes dropped, IDs
rewritten as `{chrom}_{rec}` (`rec` = the record's position in its chromosome VCF; the key `Chr|rec` used everywhere).

## 2 · The sequence: every SV allele

`_te_mask_prep.py` → `graffite/mask/chunk_{00..23}/indels.fa`. One sequence per record, GraffiTE's convention: the
longer allele, whole (ALT of an insertion, REF of a deletion; anchor and replaced bases included). 632.6 Mb in 24
chunks of ~26 Mb, filled longest-first so the array tasks take similar time. Every record goes through the same run:
there is no separate route for records GraffiTE would skip.

## 3 · Masking: RepeatMasker with GraffiTE's settings, RepBase library

`_submit_te_mask.sh` (array 0–23, 32 CPUs each; job 39710683, ≤ 3 h 31 m per chunk): the RepeatMasker call of GraffiTE's
`bin/repmask_vcf.sh` (container `graffite.sif`, GraffiTE `f37674b`), i.e. RepeatMasker 4.2 `-s` (slow / sensitive) with
low-complexity masking on, which GraffiTE recommends (with it off, TE consensus sequences claim microsatellites).
617,520 hits.

**Library: `telib/repbase_athrep.rm.lib`**, RepBase 31.09 `athrep.ref`: 1,136 *A. thaliana* consensus sequences, headers
converted to `>name#Class/Superfamily` (three entries with a family name in the class field passed through as
`Unknown`). Chosen in `te_library_choice.ipynb`: RepBase masks 73.4% of the burden model's SV sequence against 59.2%
for the TAIR10 families; adding the TAIR10 families to RepBase adds 1.1 points and doubles the masking of TE-free coding
sequence. Until 2026-10-07 the classification used TAIR10 families + RepBase (outputs kept in
`results/sv_adaptive/graffite_combinedlib/`).

**Why not GraffiTE itself.** GraffiTE builds its query with `bcftools view --types indels`, which silently skips every
record that is not a pure gain or loss after trimming shared bases (`COMPLEX` records, and INS/DEL records that also swap
a reference base): 71,865 of the 227,851 records here (31.5%), biased towards long SVs. Its authors consider complex
SVs out of scope ([issue #20](https://github.com/cgroza/GraffiTE/issues/20)). Running its masking step ourselves on
every allele removes the need for a second route. GraffiTE's OneCode step is not used either (§5).

## 4 · Classification

`_te_classify.py` (env `basic`) → the two output tables, from the raw RepeatMasker `.out`, as the union of hit intervals
over the classified allele (`seq_len`). It asserts that every record was masked exactly once and that each chunk's
output belongs to its own FASTA.

| column | definition |
|---|---|
| `span_te` | union of TE-class hits / allele length. TE = every class except `Simple_repeat`, `Low_complexity`, `Satellite` |
| `span_simple` | union of `Simple_repeat` + `Low_complexity` + `Satellite` hits / allele length |
| `span_any` | union of all hits / allele length |
| `cargo` | on `span_te`: `te_full` ≥ 0.80 · `te_most` ≥ 0.50 · `te_partial` ≥ 0.20 · `te_trace` > 0 · `non_te` = 0 (GraffiTE's pME filter is > 0.80) |
| `dominant` | what covers most of the allele: `te`, `simple`, or `unmasked` |
| `top_family`, `top_superfamily`, `top_family_frac`, `top_div` | the TE family covering the most of the allele (union bp per family), its RepeatMasker class, its coverage, the lowest divergence among its hits |
| `te_bp`, `helitron_bp`, `n_te_families` | |
| `hprc_type`, `unshared_bp` | the panel record's type; bases of the shorter allele not covered by the prefix/suffix it shares with the longer one (> 0 = a replacement) |
| `tsd_status`, `tsd_seq`, `tsd_len` | from GraffiTE's TSD search (§6); `not_run` until it is merged |
| `event_key`, `is_rep` | event from `arch3_event_map.npz` (Truvari collapse defaults); representative = first record by position (`--keep first`) |

Event table: the representative record's class, plus `n_records`, `n_records_te_full`, `frac_records_same_cargo`,
`frac_records_same_superfamily`, `any_replacement` and the TSD counts. The representatives (90,627 on arch3v2, 89,940 on arch3) are exactly the keys of
`sv_event_catalog.csv`. The records of exactly 50 bp (1,396 on arch3v2, 1,383 on arch3) are outside the event map (> 50 bp) and have no event.

**Records vs events.** Masking is per record (allele); analyses use events. An event has no sequence of its own: it takes
its representative record's class. Records of one event agree: only 823 of the 25,532 multi-record events have records
in different `cargo` classes.

### Counts (RepBase)

Events:

| | non_te | te_full | te_most | te_partial | te_trace | total |
|---|---|---|---|---|---|---|
| insertions | 18,140 | 20,912 | 4,721 | 3,936 | 2,522 | 50,231 |
| deletions | 22,364 | 11,633 | 2,197 | 2,093 | 1,422 | 39,709 |

Most common superfamilies among `te_full` events: insertions RC/Helitron 4,738 · LTR/Copia 3,769 · DNA/MULE-MuDR 3,069 ·
LTR/Gypsy 2,680 · LINE/L1 2,236; deletions LTR/Gypsy 3,900 · DNA/MULE-MuDR 1,941 · RC/Helitron 1,706.

58.3% of the classified sequence (632.6 Mb) is masked as TE.

## 5 · OneCode is not used

OneCodeToFindThemAll (which GraffiTE uses to stitch fragments into copies) emits no RC/Helitron copies at all: on the
earlier run, 41,555 raw Helitron hits and 0 in its output. GraffiTE's `total_match_span` and `pangenome.vcf` are therefore
Helitron-blind, and the classification works from the raw `.out`. GraffiTE still uses OneCode internally to choose its
TSD candidates (§6).

## 6 · TSDs: GraffiTE, for this only

`_submit_graffite.sh` runs GraffiTE (`--vcf sv_sites.vcf --genotype false`, RepBase library) only for its TSD search.
The local checkout (`telib/graffite_src`) carries `graffite_prepTSD_flank_names.patch`: upstream commit `3f062c1`
names the reference flanks by region while `TSD_Match_v2.sh` looks them up as `{id}__L` / `{id}__R`, so without the
patch every TSD is searched without its flanking sequence (on the earlier run: 395 PASS of 42,837 tested before the
patch, 17,124 after). The script refuses to run unpatched. `_te_classify.py` merges `run/3_TSD_search/TSD_summary.txt`
when it exists.

**Result (RepBase run, job 39710684, 2026-10-07):** 43,792 records tested, 18,388 PASS (16,803 insertions, 1,585
deletions), 25,404 FAIL; the other 184,059 records are `not_tested`. Per event (representative record): 6,802 PASS,
10,347 FAIL, 72,791 not tested; 7,157 events have at least one PASS record. TSD lengths of PASS calls: median 6 bp,
26.1% exactly 4 bp, 40.5% 4–5 bp.

As a frequency diagnostic (`_sv_event_polarity.py`, all events): among TSD-PASS insertions the segment-carrying allele
is the minor allele in 98.7% (median presence frequency 0.013), as expected for recent transpositions. Among TSD-PASS
deletions it is the minor allele in only 19.2% (median presence frequency 0.947): mostly old, near-fixed TE copies
that a few founders have lost, so a TSD does not make a deletion's absence allele ancestral.

Limits:
- **Scope is GraffiTE's own**: indel-typed records (replacements are skipped), single-copy (`n_hits = 1`), OneCode span
  > 0.80. Everything else is `not_tested`: not evidence of absence, and neither is `FAIL` for an old element, whose TSDs
  erode.
- **Short calls are suspect.** 26.1% of PASS calls are exactly 4 bp (27% on the earlier run), the shortest the BLAST
  step can report. Upstream fixes (#117, #119) are merged only into GraffiTE's `v1.1dev` branch, not adopted here. Treat 4–5 bp
  PASS calls as weak evidence.
- TSDs are a diagnostic: nothing in the classification is defined by them.

## 7 · Caveats

- **Library-limited.** `non_te` / `unmasked` means "not in RepBase", not "not a TE". Families absent from RepBase are
  invisible; a pangenome-derived library is the way to close that gap (`te_library_choice.ipynb`).
- **Replacement records** (`COMPLEX`, or `unshared_bp > 0`: 71,913 records): the class describes the whole longer
  allele, including sequence that replaces the other allele. Above 300 bp they are less often whole TEs than clean
  records; analyse them as their own group or check them separately.
- **Superfamily labels are the library's.**
- **Detection power falls with length.** Below ~100 bp an alignment search finds little, so TE content and size are
  confounded for both biological and technical reasons. Stratify on size.
- **No deletions over ~94 kb**: the flattened VCF caps them, while insertions reach 291 kb.

## Re-running

From `analysis/grenenet_selection/r1_sv_negative_selection`, on a compute node, in this order (each step reads the
outputs of the steps above it). Steps 1-6 change only when the panel or the event map changes; steps 7-12 are one job,
`bash _submit_te_rule_rebuild.sh`, which also rebuilds every table and notebook that reads them.

```bash
sbatch _submit_graffite_vcf.sh                    # 1 -> graffite/sv_sites.vcf
python _te_mask_prep.py                           # 2 (basic) -> graffite/mask/chunk_NN/indels.fa
sbatch _submit_te_mask.sh                         # 3 -> graffite/mask/chunk_NN/repeatmasker_dir/indels.fa.out
sbatch _submit_graffite.sh                        # 4 (TSDs) -> graffite/run/3_TSD_search/  (needs the flank patch)
python _te_classify.py                            # 5 (basic) -> graffite/sv_repeat_class_*.csv
sbatch _submit_asm_genes.sh                       # 6 -> asm_genes/insertion_asm_genes_*Chr*.csv (needs a catalogue: keys)
# one job from here: bash _submit_te_rule_rebuild.sh
python _protein_databases.py                      # 7 (kmate) -> helixer_protein_check/ (Col-0 / TE proteins, Col-0 vs TE blastp)
python _te_derived_genes.py                       # 8 (basic) -> tair10_te_derived_genes.csv
REUSE_HITS=1 python _helixer_only_protein_check.py   # 9 (kmate) -> helixer_only_proteins.csv
python _sv_event_catalog.py                       # 10 (kmate) -> sv_event_catalog.csv
python _sv_gcargo_classes.py                      # 11 (basic) -> sv_event_gcargo.csv
python _sv_event_classes.py                       # 12 (basic) -> sv_event_classes.csv
python _build_insertion_cargo_rm_nb.py            # (basic) -> notebooks/sv_insertion_cargo_repeatmasker{_arch3v2}.ipynb; paper_figures/sv_classes/, sv_insertion_genes/ under KMATE_PANEL=arch3v2 only
```

`_sv_event_catalog.py` keys the events by their representative record, so step 6 needs a catalogue from an earlier run
(the keys depend only on the event map); none of the asm_genes columns copied from the catalogue (`context`, `passes`,
`size_bp`, `n_carriers`) is read downstream, the catalogue is.
