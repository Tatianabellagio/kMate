#!/bin/bash
#SBATCH --job-name=fa_arch3v2
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=savio_lowprio
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=2:00:00
#SBATCH --array=1-231
#SBATCH --requeue
#SBATCH --output=/global/scratch/projects/fc_moilab/tbellg/kmate/benchmarks/p231/logs/fa_arch3v2_%A_%a.out
# =============================================================================
# The simulated founder genomes of the arch3v2 benchmarks: each founder's Chr1 with its TAIR10 -> founder chain, from
# the VCF the arch3v2 K_pa is built from (panel/arch3v2/chr1/merged_231_chr1_kpa.vcf.gz), so the reads carry exactly
# the sequence the k-mer panel assigns the founder:
#   - missing genotypes (including the long-read REF calls the gap mask set to missing) are written as N
#     (bcftools consensus -M N), as K_pa (--treat-missing-as-n) gives a founder no k-mer there;
#   - the records the final panel drops (N alleles, records monomorphic among the called founders) are applied, as in
#     K_pa; built from the final panel VCF instead, every founder would read REF where the panel says its called
#     founders carry the ALT (1,553 records on Chr1).
# The chain (make_recomb_mosaics.py cuts each TAIR10 segment at the founder's own coordinates) comes from the same
# bcftools consensus call. Output: fastas_231n_arch3v2/<founder>.chr.fa (+ .fai, .chain, .consensus.log).
# Founder i = line i of data/founders_231_order.txt. Env: kmate. Usage: sbatch 05_build_fastas_arch3v2.sh
# =============================================================================
set -euo pipefail
K=/global/scratch/projects/fc_moilab/tbellg/kmate
P=$K/benchmarks/p231
VCF=$K/panel/arch3v2/chr1/merged_231_chr1_kpa.vcf.gz
REF=/global/scratch/users/tbellg/pang/pang_1001gplus/20260209_Exposito-Alonso/chr_only/TAIR10.chr.iupacN.fa
E=/global/home/users/tbellg/miniforge3/envs/kmate/bin
OUT_DIR=$P/fastas_231n_arch3v2; mkdir -p $OUT_DIR $P/logs
SAMPLE=$(sed -n "${SLURM_ARRAY_TASK_ID:?}p" $P/data/founders_231_order.txt)
[[ -n "$SAMPLE" ]] || { echo "no sample at index $SLURM_ARRAY_TASK_ID" >&2; exit 1; }
$E/bcftools query -l $VCF | grep -qx "$SAMPLE" || { echo "$SAMPLE not in $VCF" >&2; exit 1; }
FA=$OUT_DIR/$SAMPLE.chr.fa
[ -s $FA.fai ] && [ -s $OUT_DIR/$SAMPLE.chain ] && { echo "already done: $FA"; exit 0; }
$E/bcftools consensus -f $REF -H 1 -M N -s $SAMPLE -c $OUT_DIR/$SAMPLE.chain.tmp $VCF \
    2> $FA.consensus.log > $FA.tmp
grep -q "^>Chr1" $FA.tmp || { echo "no Chr1 in consensus" >&2; exit 1; }
mv $OUT_DIR/$SAMPLE.chain.tmp $OUT_DIR/$SAMPLE.chain; mv $FA.tmp $FA
$E/samtools faidx $FA
echo "[$(date)] DONE $FA ($(cut -f2 $FA.fai) bp)"; tail -c 300 $FA.consensus.log
