# FLC and big-bubble investigation: handoff (2026-10-31)

Written at the user's request so another agent can continue. **Everything here is provisional and unconfirmed by the user** (see the
CLAUDE.md rule on findings). Do not copy it to memory or the manuscript without asking. Nothing is committed. Read `CLAUDE.md` and
`analysis/grenenet_selection/AUDITING.md` first, and audit every new script with an independent agent before relying on it (user rule).

## The question

The advisor (Moisés Expósito Alonso) wants FLC in the manuscript and made figures on it:
https://drive.google.com/drive/u/0/folders/1_HLMe-xRMYq1_rnCixJ-UVm0wdbcFDbH (figures only, no code).
Manuscript: https://docs.google.com/document/d/1x5M1cMH60E5puN6tDq6LvsGmnprKSiR1LjJd3GLhuQE/edit
FLC is absent from the GEA because of the call-rate floor. The user wants to know why, whether FLC would be significant with what we
have, and how to raise recall in this region because it is important.

## Why FLC is missing

- FLC sits in one 46.7-kb bubble, Chr5:3,163,568-3,210,278, 132 ALT alleles, 135 assemblies, 2,313 panel records, 13 genes.
- Two alleles contain N (5784: 1 base in 46 kb; 9594: a 100-bp gap in a 2.4-kb allele). PanGenie skips any bubble with an N allele, so no
  short-read founder is genotyped. Every record is called in 76-77 of 231 founders (floor is 116), so production tests nothing there.
- The N is only the trigger, not the cause of low accuracy. Masking those two alleles barely matters: 5784's helps 2 of 76 founders by
  <= 0.017 F1, 9594's helps none. Fix 2 (masking) was rejected in arch3v2 on precision, by a comparison confounded by bubble size.

## Results so far

**Production panel, 0.30-floor genome-wide GEA** (`results/lfmm_cr30_arch3v2`, audited; only the floor changed). In the FLC gene 1 SNP passes
(3,177,330, bio6, 7.73 vs 7.60), the 6-bp deletion at 3,175,803 just misses (7.03 vs 7.13; it passed at 7.81 in the old arch3 run), and no SV
in the gene reaches MAF 0.05. Best p in the bubble: two tied SNPs near 3,185,704 and 3,185,978 at 9.36, outside FLC. Lowering the floor everywhere
shifts existing hits (3% of SNP, 10% of SV test-level hits drop out), so the recommendation is to keep 0.50.

**That SNP hit depends on the 76 founders.** hapFIRE's panel genotypes it in all 231 (49 carriers). LFMM bio6 falls from 7.45 to 2.98 (kMate h, all
49) and 2.70 (hapFIRE SNP frequency). Those genotypes look imputed but agree 75/76 where testable. Recommendation: not an FLC hit. Decision is the user's.

**Advisor's tests, arch3v2, 76 founders** (`results/flc_advisor_arch3v2`, audited, `flc_advisor_tests.py`, `flc_hapfire.py`). No selection specific to
FLC or its TE insertions. Null comparison: 14 carrier sets, 98 tests, min q 0.33. LFMM with rare SVs added: 0 of 418 tests pass (best -228 at 4.90, COPIA63 4.75, threshold 5.72).
Expression and flowering mostly null, FRI not controlled. His kMate-hapFIRE slopes reproduce (1.94, 2.34, 3.58) and fall to about 0.9 with the same
denominator, but random founder sets do the same: this is founder-abundance agreement, not validation of FLC alleles.
**Founder-set signal, not locus signal:** same carriers with h from unlinked chromosomes give the same bio6 LFMM (the -6 carriers reach 6.7-8.2 on Chr1-4
vs 6.83 on Chr5), and 0/300 random sets reach 7.03. Year-1 bio6 tau p-values are too small under random sets (SNP 0.0009 -> 0.04, -228 0.002 -> 0.06,
-6 0.009 -> 0.15), and residual p after carriers' home climate is 0.5-0.9. SNP, -6 and -228 are one haplotype contrast, not three results.

**Bubble size accuracy** (`analysis/panel_qc/pangenie_accuracy/big_bubbles/`, 60 verified founders, whole genome; first audit passed, fixes not re-audited).
SNP precision/recall: <100 bp 0.97/0.86, >=50 kb 0.83/0.61. A size rule gains little: dropping >=20 kb moves SNP precision 0.951 -> 0.959, costs 6.4% of correct calls, loses 28 of
242 SV blocks with hits, including AOP (51.9-kb bubble). 61 of 19,575 burden events are in such bubbles. Recommendation: no size rule.

**N vs kept, same size.** SNP and short variants are about equal (6 founders, Chr5, atomic: precision 0.84 vs 0.84, 0.77 vs 0.81; recall 0.57 vs 0.53, 0.52 vs 0.50). SV events on 10 verified founders:
precision 0.69 vs 0.82, recall 0.43 vs 0.54, wide intervals (N precision 0.48-0.86, 30 bubbles). So excluding N bubbles is not supported for SNPs, weakly supported for SVs.

**Splitting the FLC bubble into its 1,975 level-1 children** (raw VCF; PanGenie merges these to about 400 units). Leave-one-out on 12 long-read founders, audited (`claude_scratch/flc_sizematch/popped/`).
Bubble GQ>=20: precision 0.75 -> 0.97, recall 0.52 -> 0.81. Gene: precision 0.61 -> 0.94, recall flat (0.64 -> 0.61). Six of the founders were picked as hard cases, so pooled gain is overstated; founders with a close allele lose recall
(9606 0.95 -> 0.79). Only 15 SV carriers scorable, so this says little about SV accuracy. 9594's 44-kb deletion has no child representation.

**153 short-read founders on the split graph: genotyped** (`claude_scratch/flc_sizematch/popped/genotyped_153/`, then `results/flc_short_read/`). **`flc_short_read.py` is NOT audited, and these are not in any panel.**
Median called goes from 76 to 194-229 of 231, all but one record pass 116 (whole-bubble fix 2: 179, only 103 of 153 founders called). Read check (junction k-mers, `junction_summary.csv`) has few false positives on long-read founders except +4411, +2073 and +5313, which fail (60+ false positives, ignore them); many alleles are uninformative, including ONSEN +4949 and +5182.
Excluding those three, read-checked carriers: split 39 confirmed, 3 contradicted; whole bubble 30 confirmed, 17 contradicted. Split fixes Ler-type (+1233: 1 carrier, confirmed; whole had 4 of 5 wrong).
**The big TE insertions look truly rare in the founders:** reads find 0 short-read carriers for COPIA63 (146 absent) and +4769 (145 absent), 1 for Ler-type. So they would stay below MAF 0.05 regardless of the floor.

## Next steps

1. **Rerun the GEA with the 153 genotypes (the decisive test, was about to start).** New pa and called for bubble rows = production long-read + `D_split` in `genotypes.npz` (`cols` = panel rows, `short` = founders). Recompute per-sample AF = (h @ pa)/(h @ called) from `{lib.OUT}/{sample}_Chr5.h_per_chrom.npz`, flower-average per pool as `common/build_pool_matrix.py` (per-sample ratio, then weighted mean). Seed-mix p0 is the mean over 8 `{lib.SEEDMIX}/SEEDMIX_S*_Chr5.h_per_chrom.npz`. Pools are `gen9.pools.csv` (346). Apply MAF >= 0.05 and called >= 116, SV events by summed members capped at 1. Append to the production class Y and run `multiaxis/run_lfmm_nogif.R` K=16 per class x 22 axes; Bonferroni on rows including added ones. Include founder-set controls: same carriers with h from Chr1-4, not counted in the threshold.
2. Score short-read SNP calls against hapFIRE's panel (`/global/scratch/projects/fc_moilab/projects/grenenet-phase1/zenodo/greneNet_final_v1.1`, see `classical_vs_pangenie.py`). Audit `flc_short_read.py`.
3. Rerun the advisor's tests with the added carriers. Figures for these were promised and not made (load the dataviz skill; no titles per CLAUDE.md).
4. Promised, not started: split all bubbles >= 5 kb on Chr5 with 73 founders in both arms; hybrid of whole-bubble and child calls. Any panel change reruns all downstream numbers, so ask the user first.
5. Not resolved: a locus-level FLC claim needs evidence beyond a founder projection (kMate frequencies are chromosome-wide h times carriers).

## Decisions for the user and Moisés

- Keep the SNP out of an FLC claim? Recommended yes. Drop "positive control" wording in the FLC paragraph? Recommended yes unless step 1 changes things.
- Relabel the hapFIRE figures "founder-abundance agreement"? Recommended yes.
- Rescue N bubbles, split big bubbles, or leave the panel? Wait for step 4.
- **Manuscript check:** the FLK paragraph says bio4 -log10 p = 7.12. On arch3v2 the record that seems to match (Chr3:1,255,168, 1-bp insertion, matched by position only) reaches 6.66, threshold about 7.11. It may be from an older run; other candidate numbers could be stale too.

## Files changed outside new folders (uncommitted)

- `analysis/grenenet_selection/lib.py` PANEL_AWARE: `genes/flc_callrate/{flc_cr30_report,flc_advisor_tests,flc_hapfire,flc_short_read}.py`, `qc/big_bubble_impact.py`.
- `analysis/panel_qc/pangenie_accuracy/score_loo_arch3.py` PANEL_AWARE: `size_rule.py`, `n_vs_kept.py`, `flc_short_read.py`.
- `.gitignore`: `genes/flc_callrate/results/`, `big_bubbles/results/`. Production panel, GEA outputs and manuscript are untouched.

## Where things are

| What | Path |
|---|---|
| FLC scan, tests, read check | `analysis/grenenet_selection/genes/flc_callrate/` (results/, results/logs/) |
| Size study | `analysis/panel_qc/pangenie_accuracy/big_bubbles/` |
| GEA impact by bubble size | `analysis/grenenet_selection/qc/big_bubble_impact.py` |
| Split test, 153 runs | `/global/scratch/users/tbellg/claude_scratch/flc_sizematch/popped/` (scratch, not backed up) |
| N-masked runs | `/global/scratch/users/tbellg/claude_scratch/panel_fix2_chr5/`, `loo_nmask_chr5/` |
| Evidence for rejecting fix 2 | `analysis/grenenet_selection/notebooks/panel_description/pangenie_n_gaps_flc.ipynb`, `panel/arch3v2/README.md` |
