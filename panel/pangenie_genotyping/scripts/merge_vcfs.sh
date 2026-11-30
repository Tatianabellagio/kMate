#!/bin/bash
#SBATCH --job-name=merge_pg
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=2:00:00
#SBATCH --output=logs/merge_%j.out
#SBATCH --error=logs/merge_%j.err

# =============================================================================
# merge_vcfs.sh
# Merge the 151 per-sample PanGenie VCFs (data/genotyped/*.vcf.gz) into
# data/merged/pangenie_151.vcf.gz, the input of qc_pg_v4_filter.sh.
#
# Trimmed 2026-10-23. The full original (in panel/archive_longread_side/) also had
#   step A  the long-read subset of the 135-assembly graph VCF to the 80 GrENE-net
#           founders (data/merged/cactus_pang69_1001g.vcf.gz). The variable was
#           called PANG69_VCF, but the input is the 135-assembly pang_135 graph
#           (pang_1001gplus_all.vcf.gz), not the 69-assembly pang_69 graph; the
#           output keeps its historic file name. Now done, with the INFO tags
#           recomputed for the subset, by panel/graph/subset_longread_founders.sh.
#   step C  a bcftools merge of that 80 + this 151 into founders_231_chr.vcf.gz,
#           the v1 panel superseded by panel/arch3 / panel/arch3v2.
# =============================================================================
mkdir -p logs
set -euo pipefail

# Repo dir for this stage; override $PANGENIE_GT for sbatch spool copies.
BASE="${PANGENIE_GT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
GT_DIR=$BASE/data/genotyped
OUT_DIR=$BASE/data/merged
mkdir -p $OUT_DIR

BCF=/global/home/users/tbellg/miniforge3/envs/sequencing_pipeline/bin/bcftools
TABIX=/global/home/users/tbellg/miniforge3/envs/sequencing_pipeline/bin/tabix

# Optional GQ filter on PanGenie cells. PanGenie reports GQ per genotype call;
# cells below this are masked to ./. so they don't pollute the merged catalog.
# Set to 0 (or unset) to disable. Production: 0 here; the GQ>=20 mask is applied
# by qc_pg_v4_filter.sh.
PG_GQ_MIN=${PG_GQ_MIN:-0}

# ---- collect & merge per-sample PanGenie VCFs ------------------------------
echo "[$(date)] collect PanGenie per-sample VCFs"
PG_VCFS=$(ls $GT_DIR/*.vcf.gz 2>/dev/null | sort)
N_PG=$(echo "$PG_VCFS" | wc -l)
echo "  found $N_PG PanGenie VCFs (expected 151)"
[ "$N_PG" = "151" ] || { echo "ERROR: expected 151 PanGenie VCFs, got $N_PG"; exit 1; }

# Optional per-sample GQ filter — mask cells with GQ < $PG_GQ_MIN to ./.
if [ "$PG_GQ_MIN" -gt 0 ]; then
    echo "[$(date)] applying GQ < $PG_GQ_MIN → ./. on each PanGenie VCF"
    FILT_DIR=$OUT_DIR/pangenie_gqfilt
    mkdir -p $FILT_DIR
    NEW_PG_VCFS=""
    for v in $PG_VCFS; do
        out=$FILT_DIR/$(basename $v)
        if [ ! -s $out ]; then
            $BCF +setGT $v -Oz -o $out -- -t q -n . -e "FMT/GQ>=${PG_GQ_MIN}"
            $TABIX -p vcf $out
        fi
        NEW_PG_VCFS="$NEW_PG_VCFS $out"
    done
    PG_VCFS="$NEW_PG_VCFS"
fi

PG_MERGED=$OUT_DIR/pangenie_151.vcf.gz
if [ ! -s $PG_MERGED ]; then
    $BCF merge $PG_VCFS -Oz -o $PG_MERGED --threads 8
    $TABIX -p vcf $PG_MERGED
fi
N_FINAL=$($BCF query -l $PG_MERGED | wc -l)
echo "[$(date)] DONE  samples=$N_FINAL"
[ "$N_FINAL" = "151" ] || { echo "ERROR: expected 151 samples in $PG_MERGED, got $N_FINAL"; exit 1; }
ls -lh $PG_MERGED
