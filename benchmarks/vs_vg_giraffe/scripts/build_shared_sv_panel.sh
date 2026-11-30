#!/bin/bash
# Build the p231 shared SV panel VCF -- the SV analog of build_shared_snp_panel.sh.
# Source = production arch3 231-founder panel VCF (merged_231_chr<N>_final.vcf.gz),
# the SAME source kMate's var_pa meta + the SV truth derive from, so the panel-SV
# subset here aligns (same order) with kMate's SV rows and truth_sv's svidx
# (score_sv.py join key). Conventions (disclosed):
#  - SV = |alt_len - ref_len| >= SVLEN (default 50), matching score_sv.py's SV mask;
#  - biallelic records only (arch3 is canonical biallelic w/ sequence-resolved REF/ALT
#    -- required: vg autoindex cannot index symbolic <DEL>/<INS> alleles);
#  - haploid founder GT -> phased homozygous diploid (inbred ecotypes): 0->0|0,
#    1->1|1, MISSING '.' -> 0|0, so vg autoindex builds a complete phased GBWT.
# Relative paths (repo relocated); run from repo root.
set -eo pipefail
PANEL=${1:-p231}
CHR=${2:-Chr1}
SVLEN=${3:-50}
case "$PANEL" in
  p231) SRC=panel/arch3/chr${CHR#Chr}/merged_231_${CHR/Chr/chr}_final.vcf.gz ;;
  *) echo "unknown/unsupported panel: $PANEL (SV panel is p231-only)"; exit 1 ;;
esac
WORK=benchmarks/accuracy_vs_competitors/work
OUT=$WORK/panel_sv_${PANEL}_${CHR}.vcf.gz
mkdir -p "$WORK"
echo "[$(date)] build shared SV panel: $SRC -> $OUT (SVLEN>=$SVLEN) on $(hostname)"
test -f "$SRC" || { echo "missing source VCF: $SRC"; exit 1; }

# Stream biallelic non-SNP records; keep |alt_len-ref_len|>=SVLEN; haploid->phased-homo.
# REF/ALT lengths from the sequence fields ($4,$5); vg needs explicit sequences.
bcftools view -m2 -M2 "$SRC" \
 | awk -v svlen="$SVLEN" 'BEGIN{OFS="\t"}
        /^#/ {print; next}
        { rl=length($4); al=length($5);
          d=rl-al; if(d<0)d=-d;
          if(d<svlen) next;                       # SV mask: |ref_len-alt_len|>=SVLEN
          if($5 ~ /[<>\[\]]/) next;                # skip symbolic ALTs (vg cannot index)
          for(j=10;j<=NF;j++){ g=$j;
            if(g=="0") $j="0|0"; else if(g=="1") $j="1|1"; else $j="0|0"; }
          print }' \
 | bcftools view -Oz -o "$OUT" -
bcftools index -t "$OUT"
echo "[$(date)] done. shared SV records: $(bcftools index -n "$OUT")"
echo "  sample SV records (pos ref_len alt_len):"
# SIGPIPE-safe under `set -o pipefail`: head closing early must not fail the script
{ bcftools view -H "$OUT" 2>/dev/null | head -3 | awk '{print "   ", $2, length($4), length($5)}'; } || true
