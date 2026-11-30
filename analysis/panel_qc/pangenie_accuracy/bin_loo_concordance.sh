#!/bin/bash
# Per-10 kb-bin PanGenie leave-one-out concordance, summed over the 75 LOO founders.
#
# The LOO harness (panel/pangenie_genotyping/scripts/loo_concordance.py) genotyped each
# founder that HAS a long-read assembly with that founder held out of the panel, and scored
# the calls against its own assembly. Its per-founder summaries give genome-wide rates; this
# keeps the position, so accuracy can be read against genomic context (TE density, the
# PanGenie dropout regions, distance to a hard locus like FLC).
#
# Columns of the input records: chrom pos ref_len alt_len size_class truth_dose pg_dose match
# Out: chrom bin size_class n n_match n_nonref n_nonref_disc   (bin = pos / 10 kb)
set -uo pipefail
IN=/global/scratch/projects/fc_moilab/tbellg/kmate/panel/pangenie_genotyping/data/loo_concordance
OUT=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/panel_qc/pangenie_accuracy
echo -e "chrom\tbin\tsize_class\tn\tn_match\tn_nonref\tn_nonref_disc" > $OUT/loo_bins.tsv
zcat $IN/*_records.tsv.gz | awk -F'\t' '
  $1=="chrom" {next}                                  # per-file headers
  {
    b = int($2/10000); k = $1 "\t" b "\t" $5
    n[k]++; m[k] += $8
    nonref = ($6>0 || $7>0) ? 1 : 0
    nr[k] += nonref
    if (nonref && $8==0) nrd[k]++
  }
  END { for (k in n) printf "%s\t%d\t%d\t%d\t%d\n", k, n[k], m[k], nr[k], nrd[k] }
' >> $OUT/loo_bins.tsv
gzip -f $OUT/loo_bins.tsv
echo "wrote $OUT/loo_bins.tsv.gz  ($(zcat $OUT/loo_bins.tsv.gz | wc -l) rows)"
