#!/bin/bash
#SBATCH --job-name=arch3v2
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=savio_lowprio
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
#SBATCH --time=12:00:00
#SBATCH --array=1-5
#SBATCH --requeue
#SBATCH --output=/global/scratch/projects/fc_moilab/tbellg/kmate/panel/arch3v2/logs/build_%A_%a.out
#
# arch3v2 panel, one array task per chromosome. Reads the arch3 intermediates (never writes to panel/arch3/) and writes
# panel/arch3v2/chr{N}/. See README.md for what changed and why.
#
#   0  reproduce: re-merge the arch3 intermediates with the arch3 A4 steps -> must equal the production final VCF
#   1  short-read side, fix 1: transfer_id_annotation.py (this dir) -> convert-to-biallelic -> fill-tags -> het->missing
#   2  long-read side, gap mask: mask_gap_alleles.py (REF genotypes inside a founder's own N-allele bubbles -> missing)
#   3  merge both sides; fill-tags; drop records whose REF or ALT contains N; drop monomorphic (AC=0 or AC=AN)
#      -> merged_231_chr{N}_final.vcf.gz       (also merged_231_chr{N}_fix1only_final.vcf.gz: fix 1 alone, for the
#                                               before/after attribution; not a product)
#   4  var_pa_231_arch3v2_chr{N}.{var_pa,var_called,meta}.npz   (src/build_var_pa.py, as arch3 A5)
# Env: kmate. Usage: sbatch panel/arch3v2/build_arch3v2.sh   (or --array=N for one chromosome)
set -euo pipefail
K=/global/scratch/projects/fc_moilab/tbellg/kmate
E=/global/home/users/tbellg/miniforge3/envs/kmate/bin
BCF=$E/bcftools; TABIX=$E/tabix; BGZIP=$E/bgzip; PY=$E/python
CONVERT=$K/external/pangenie-tools/pipelines/run-from-callset/scripts/convert-to-biallelic.py
N=${SLURM_ARRAY_TASK_ID:?}; c=chr$N
OLD=$K/panel/arch3/$c; D=$K/panel/arch3v2/$c
mkdir -p $D; cd $D
echo "[$(date)] arch3v2 $c"

merge_filter() {   # $1 long-read haploid VCF, $2 short-read haploid VCF, $3 output prefix, $4 = dropN|keepN
    $BCF merge --merge none $1 $2 --threads 8 -Oz -o $3.merged.vcf.gz
    # drop F_MISSING first: Chr1's arch3 intermediates carry it from an older bcftools with a different header definition
    $BCF annotate -x INFO/F_MISSING $3.merged.vcf.gz -Ou | $BCF +fill-tags - --threads 8 -Ou -- -t AC,AN,F_MISSING \
      | { if [ "$4" = dropN ]; then $BCF view -Ov | awk -F'\t' '/^#/ || ($4 !~ /[Nn]/ && $5 !~ /[Nn]/)' | $BCF view -Ou; else cat; fi; } \
      | $BCF view -e 'INFO/AC=0 || INFO/AC=INFO/AN' --threads 8 -Oz -o $3.vcf.gz
    $TABIX -f -p vcf $3.vcf.gz; rm -f $3.merged.vcf.gz
    echo "  $3: $($BCF index -n $3.vcf.gz) records"
}
# content digest (records + every genotype, order-free) and position-order digest. Records sharing a position can come out
# of bcftools merge in a different order across bcftools versions (Chr1's arch3 intermediates were merged in May with an
# older one): content and position order must match; order within a position is reported, not required.
gt_digest() { $BCF query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' $1 | LC_ALL=C sort -S 8G --parallel=4 | md5sum | cut -d' ' -f1; }
pos_digest() { $BCF query -f '%POS\n' $1 | md5sum | cut -d' ' -f1; }
line_digest() { $BCF query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' $1 | md5sum | cut -d' ' -f1; }

# 0. reproduce the production panel from the arch3 intermediates
echo "[$(date)] 0. reproduce arch3"
merge_filter $OLD/cactus_78_${c}_haploid.vcf.gz $OLD/pg_153_${c}_haploid.vcf.gz reproduce_arch3 keepN
a=$(gt_digest reproduce_arch3.vcf.gz); b=$(gt_digest $OLD/merged_231_${c}_final.vcf.gz)
[ "$a" = "$b" ] || { echo "ERROR: re-merge does not reproduce the records/genotypes of $OLD/merged_231_${c}_final.vcf.gz ($a vs $b)"; exit 1; }
pa=$(pos_digest reproduce_arch3.vcf.gz); pb=$(pos_digest $OLD/merged_231_${c}_final.vcf.gz)
[ -n "$pa" ] && [ "$pa" = "$pb" ] || { echo "ERROR: position order differs"; exit 1; }
if [ "$(line_digest reproduce_arch3.vcf.gz)" = "$(line_digest $OLD/merged_231_${c}_final.vcf.gz)" ]; then echo "  identical to production, including record order"
else echo "  same records and genotypes as production; order of records sharing a position differs (bcftools version)"; fi
rm -f reproduce_arch3.vcf.gz*

# 1. short-read side with fix 1
if [ ! -s pg_153_${c}_haploid.vcf.gz.tbi ]; then
    echo "[$(date)] 1. short-read side (fix 1)"
    $PY $K/panel/arch3v2/transfer_id_annotation.py --cactus $OLD/${c}_135_annotated.sorted.vcf.gz \
        --pg $OLD/pg_153_${c}.vcf.gz --out pg_153_${c}_annotated.vcf 2> transfer_id.log
    cat transfer_id.log
    $BCF view pg_153_${c}_annotated.vcf 2>/dev/null | $PY $CONVERT $OLD/${c}_135_annotated_biallelic.sorted.vcf.gz \
        > pg_153_${c}_biallelic.vcf 2> pg_convert.log
    rm -f pg_153_${c}_annotated.vcf
    $BCF +fill-tags pg_153_${c}_biallelic.vcf --threads 4 -Ov -- -t AC,AN,AC_Het,F_MISSING \
      | awk 'BEGIN{OFS="\t"} /^##/{print; next} /^#CHROM/{print; next}
             {$9="GT"; for(i=10;i<=NF;i++){split($i,q,":"); g=q[1];
              if(g=="0/0"||g=="0|0"){$i="0"} else if(g=="1/1"||g=="1|1"){$i="1"} else {$i="."}} print}' \
      | $BGZIP -@ 4 -c > pg_153_${c}_haploid.vcf.gz       # haploidize exactly as arch3 A2 (het and ./. -> missing)
    $TABIX -f -p vcf pg_153_${c}_haploid.vcf.gz; rm -f pg_153_${c}_biallelic.vcf
fi

# 2. long-read side: gap mask
if [ ! -s cactus_78_${c}_haploid_gapmasked.vcf.gz.tbi ]; then
    echo "[$(date)] 2. long-read side (gap mask)"
    $PY $K/panel/arch3v2/mask_gap_alleles.py --annotated $OLD/cactus_78_${c}_annotated.vcf --haploid $OLD/cactus_78_${c}_haploid.vcf.gz \
        --out cactus_78_${c}_haploid_gapmasked.vcf --log gapmask_per_founder.tsv 2> gapmask.log
    cat gapmask.log
    $BGZIP -@ 4 -f cactus_78_${c}_haploid_gapmasked.vcf; $TABIX -f -p vcf cactus_78_${c}_haploid_gapmasked.vcf.gz
fi

# 3. merge + filters
echo "[$(date)] 3. merge"
merge_filter $OLD/cactus_78_${c}_haploid.vcf.gz pg_153_${c}_haploid.vcf.gz merged_231_${c}_fix1only_final keepN
merge_filter cactus_78_${c}_haploid_gapmasked.vcf.gz pg_153_${c}_haploid.vcf.gz merged_231_${c}_final dropN

# 4. var_pa
echo "[$(date)] 4. var_pa"
$PY -u $K/src/build_var_pa.py --vcf merged_231_${c}_final.vcf.gz --out var_pa_231_arch3v2_${c}
ls -lh merged_231_${c}_final.vcf.gz var_pa_231_arch3v2_${c}.*
echo "[$(date)] arch3v2 $c DONE"
