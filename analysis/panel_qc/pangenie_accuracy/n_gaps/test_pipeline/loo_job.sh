#!/bin/bash
set -euo pipefail
cd /global/scratch/users/tbellg/claude_scratch/loo_nmask_chr5
B=/global/home/users/tbellg/miniforge3/envs/kmate/bin/bcftools
V=/global/scratch/users/tbellg/pang/pang_1001gplus/pang_all/output/pang_1001gplus_all.vcf.gz
i=$((SLURM_ARRAY_TASK_ID - 1)); row=$((i / 2 + 1)); arm=$([ $((i % 2)) = 0 ] && echo unmasked || echo masked)
ECO=$(sed -n "${row}p" founders.tsv | cut -f1); ASM=$(sed -n "${row}p" founders.tsv | cut -f2)
W=work/${ECO}_$arm; mkdir -p $W; trap "rm -rf $W" EXIT
if [ $arm = unmasked ]; then
  $B view -r Chr5 -s ^$ASM --trim-alt-alleles $V -Ou | $B view -e 'ALT="."' -Ov | awk 'BEGIN{OFS="\t"} /^#/{print; next} {for(i=10;i<=NF;i++) $i=$i"|"$i; print}' > $W/graph.vcf
else
  $B view -s ^$ASM --trim-alt-alleles ../panel_fix2_chr5/chr5.masked.dipl.vcf -Ou | $B view -e 'ALT="."' -Ov -o $W/graph.vcf
fi
echo "$ECO $arm: samples $($B query -l $W/graph.vcf | wc -l), records $(grep -vc '^#' $W/graph.vcf)"
/global/home/users/tbellg/miniforge3/envs/pangenie/bin/PanGenie-index -r ../panel_fix2_chr5/chr5.fa -v $W/graph.vcf -o $W/idx -t 8 -k 31
P=/global/scratch/projects/fc_moilab/tbellg/kmate/panel/pangenie_genotyping/data/loo_preprocessed
if [ -f $P/${ECO}_1P_dedup.fq.gz ]; then zcat $P/${ECO}_1P_dedup.fq.gz $P/${ECO}_2P_dedup.fq.gz > $W/reads.fq; else zcat $P/${ECO}_dedup.fq.gz > $W/reads.fq; fi
/global/home/users/tbellg/miniforge3/envs/pangenie/bin/PanGenie -f $W/idx -i $W/reads.fq -o $W/$ECO -s $ECO -t 8 -j 8
echo "skips: $(grep -c 'skip variant' logs/loo_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.err || true)"
/global/home/users/tbellg/miniforge3/envs/kmate/bin/bgzip -c $W/${ECO}_genotyping.vcf > gt/${ECO}_$arm.vcf.gz && /global/home/users/tbellg/miniforge3/envs/kmate/bin/tabix -p vcf gt/${ECO}_$arm.vcf.gz
/global/home/users/tbellg/miniforge3/envs/kmate/bin/python -u score_one.py $ECO gt/${ECO}_$arm.vcf.gz chr5$arm
