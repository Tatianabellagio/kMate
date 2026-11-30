#!/bin/bash
# Every per-founder score of one true leave-one-out founder (line $1 of trueloo_founders.tsv after the header), for the
# panel version in KMATE_PANEL. Called by run.sh (one array task per founder); env kmate, ~25 min.
set -euo pipefail
cd "$(dirname "$0")"
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
PG=/global/scratch/projects/fc_moilab/tbellg/kmate/panel/pangenie_genotyping/data
ECO=$(sed -n "$(($1 + 1))p" $PG/trueloo_founders.tsv | cut -f1)
VCF=$PG/trueloo_genotyped/${ECO}_genotyping.vcf.gz      # founder removed from the graph (pangenie_trueloo_one.sh)
echo "KMATE_PANEL=${KMATE_PANEL:-arch3v2} founder $ECO"
$PY -u score_loo_arch3.py score "$ECO" "$VCF" trueloo     # scores/        SNPs, short variants (and exact SV records)
$PY -u score_events.py "$ECO" "$VCF" trueloo              # events/        SVs as events
$PY -u score_freq.py "$ECO" "$VCF" trueloo                # freq/          by frequency stratum
$PY -u score_filters.py "$ECO" "$VCF" trueloo             # filters/       under the downstream filters
$PY -u false_call_diagnostics.py "$ECO" "$VCF"            # false_calls/   every call with its GQ
