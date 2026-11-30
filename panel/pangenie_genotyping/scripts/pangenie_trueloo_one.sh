#!/bin/bash
#SBATCH --job-name=trueloo_pg
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=12
#SBATCH --mem=100G
#SBATCH --time=5:00:00
#SBATCH --output=logs/trueloo_pg_%A_%a.out
#SBATCH --error=logs/trueloo_pg_%A_%a.err

# =============================================================================
# pangenie_trueloo_one.sh
# TRUE leave-one-out PanGenie genotyping of one assembly founder.
#
# Why this exists: pangenie_loo_one.sh genotypes every "LOO" founder against the
# shared pang_135 index, which is built from ALL 135 assemblies -- so the founder's
# own haplotype is in the graph. PanGenie v4 samples the 16 panel paths that best
# match the reads, so it recovers the founder's own path: 10002 gets 86% of its
# assembly-private Chr1 alleles called 1/1, alleles no other assembly carries. That
# is not the situation of the 153 short-read founders, whose haplotypes are never in
# the graph.
#
# Here the founder's assembly is removed from the graph VCF and alleles no remaining
# assembly carries are trimmed (records left with no ALT are dropped) before
# indexing, so the graph is exactly "the 134 others". REF strings and the surviving
# ALT strings are unchanged, so calls map back onto the full-graph arch3 catalog by
# allele string (see analysis/panel_qc/pangenie_accuracy/score_loo_arch3.py).
#
# Indexed by SLURM_ARRAY_TASK_ID over data/trueloo_founders.tsv rows (1..73).
# Launch (from this dir): sbatch --export=ALL,PANGENIE_GT=$PWD --array=1-73%10 scripts/pangenie_trueloo_one.sh
# Out:    data/trueloo_genotyped/<ecotype>_genotyping.vcf.gz
# ~1 h per founder (index ~45 min, genotype ~15 min); ~15 GB transient scratch.
# =============================================================================
mkdir -p logs
set -euo pipefail
export PYTHONPATH="${PYTHONPATH:-}"
export LD_LIBRARY_PATH="${LD_LIBRARY_PATH:-}"
eval "$(conda shell.bash hook)"
conda activate pangenie        # PanGenie v4.2.1, same as the original LOO run

BASE="${PANGENIE_GT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
MANIFEST=$BASE/data/trueloo_founders.tsv
PREP_DIR=$BASE/data/loo_preprocessed
GT_DIR=$BASE/data/trueloo_genotyped
FULL_VCF=$BASE/data/pang_1001gplus_all.dipl.vcf.gz     # same VCF the pang_135 index was built from
REF=/global/scratch/users/tbellg/pang/pang_1001gplus/20260209_Exposito-Alonso/chr_only/TAIR10.chr.fa
T=${SLURM_CPUS_PER_TASK:-8}

IDX=${SLURM_ARRAY_TASK_ID:-1}
LINE=$(sed -n "$((IDX+1))p" $MANIFEST)
[ -n "$LINE" ] || { echo "ERROR: no row at $IDX" >&2; exit 1; }
ECOTYPE=$(echo "$LINE" | cut -f1)
ASM=$(echo "$LINE" | cut -f2)

OUT_PREFIX=$GT_DIR/${ECOTYPE}
TMP=$BASE/data/trueloo_tmp/${ECOTYPE}
mkdir -p $GT_DIR $TMP
trap "rm -rf $TMP" EXIT

if [ -s ${OUT_PREFIX}_genotyping.vcf.gz.tbi ]; then
    echo "[$(date)] $ECOTYPE: already done"; exit 0
fi

echo "[$(date)] $ECOTYPE (assembly $ASM): graph VCF without the founder"
bcftools view -s ^$ASM --trim-alt-alleles $FULL_VCF -Ou \
  | bcftools view -e 'ALT="."' -Ov -o $TMP/graph_loo.vcf
echo "  records: full $(bcftools index -n $FULL_VCF)  loo $(grep -vc '^#' $TMP/graph_loo.vcf)"
echo "  samples: $(bcftools query -l $TMP/graph_loo.vcf | wc -l)"

echo "[$(date)] $ECOTYPE: PanGenie-index"
PanGenie-index -r $REF -v $TMP/graph_loo.vcf -o $TMP/idx -t $T -k 31
rm -f $TMP/graph_loo.vcf

echo "[$(date)] $ECOTYPE: reads"
R1=$PREP_DIR/${ECOTYPE}_1P_dedup.fq.gz; R2=$PREP_DIR/${ECOTYPE}_2P_dedup.fq.gz; SE=$PREP_DIR/${ECOTYPE}_dedup.fq.gz
if [ -f "$R1" ] && [ -f "$R2" ]; then zcat "$R1" "$R2" > $TMP/reads.fq
elif [ -f "$SE" ]; then zcat "$SE" > $TMP/reads.fq
else echo "ERROR: no preprocessed reads for $ECOTYPE" >&2; exit 1; fi

echo "[$(date)] $ECOTYPE: PanGenie genotype against the 134-assembly graph"
PanGenie -f $TMP/idx -i $TMP/reads.fq -o $TMP/$ECOTYPE -s $ECOTYPE -t $T -j $T
bgzip -f -@ $T -c $TMP/${ECOTYPE}_genotyping.vcf > ${OUT_PREFIX}_genotyping.vcf.gz
tabix -p vcf ${OUT_PREFIX}_genotyping.vcf.gz

echo "[$(date)] $ECOTYPE: DONE"
