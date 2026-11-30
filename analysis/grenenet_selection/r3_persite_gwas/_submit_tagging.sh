#!/bin/bash
# Run order of the SNP-tagging figure (paper_figures/sv_indel_tagging_masked/snp_tagging.{pdf,png}):
#   1. per chromosome x founder set (all 231; the 78 long-read founders), one job (env kmate):
#        build_tagging_events.py                                   SV events, panel SNPs + short-read SNPs
#        build_tagging_events.py --modes panel --snp-min-callrate 0.9
#        build_tagging_masked.py --anchor-class indel --panel-mode panel
#        build_tagging_masked.py --anchor-class indel --panel-mode shortread
#        build_tagging_masked.py --anchor-class indel --panel-mode panel --snp-min-callrate 0.9
#      -> results/sv_snp_ld_v2{VSUF}/tagging_{svevent,indel}_{panel,shortread}[_snpcr90][_lr78]_ChrN.npz
#   2. _build_tagging_masked_nb.py (env basic, after every step-1 job): notebooks/ld/sv_indel_tagging_masked{VSUF}.ipynb
#      and the paper figure.
# Panel version from KMATE_PANEL (arch3 = default, arch3v2). OUT_DIR=<dir> runs step 1 only, into that directory
# (reproduction checks); it must belong to the panel version (lib.check_version_dir).
#   KMATE_PANEL=arch3v2 bash r3_persite_gwas/_submit_tagging.sh
set -euo pipefail
G=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection
PANEL=${KMATE_PANEL:-arch3v2}
KPY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
BPY=/global/home/users/tbellg/miniforge3/envs/basic/bin/python
R=$G/r3_persite_gwas
LR78=$R/results/sv_snp_ld_v2/longread_founders_78.txt          # panel-independent founder list
LOG=$G/logs/tagging_$PANEL; mkdir -p "$LOG"
SB=(sbatch --parsable --account=co_moilab --partition=savio4_htc --qos=savio_lowprio --export=ALL,KMATE_PANEL=$PANEL)
OD=${OUT_DIR:+--out-dir $OUT_DIR}
ids=()
for C in Chr1 Chr2 Chr3 Chr4 Chr5; do
  for FS in all lr78; do
    FL=""; [ "$FS" = lr78 ] && FL="--founder-list $LR78"
    A="--chrom $C $FL $OD"
    ids+=("$("${SB[@]}" -c 4 --mem=64G -t 3:00:00 -J tag_${C}_$FS -o "$LOG/tag_${C}_$FS.log" --wrap "set -e; hostname
$KPY $R/build_tagging_events.py $A
$KPY $R/build_tagging_events.py $A --modes panel --snp-min-callrate 0.9
$KPY $R/build_tagging_masked.py $A --anchor-class indel --panel-mode panel
$KPY $R/build_tagging_masked.py $A --anchor-class indel --panel-mode shortread
$KPY $R/build_tagging_masked.py $A --anchor-class indel --panel-mode panel --snp-min-callrate 0.9")")
  done
done
echo "step 1 ($PANEL): ${ids[*]}"
if [ -z "${OUT_DIR:-}" ]; then
  dep=$(IFS=:; echo "${ids[*]}")
  nb=$("${SB[@]}" -c 2 --mem=24G -t 1:00:00 -J tag_nb --dependency=afterok:$dep -o "$LOG/tag_nb.log" \
       --wrap "set -e; hostname; $BPY $R/_build_tagging_masked_nb.py")
  echo "step 2 ($PANEL): $nb"
fi
