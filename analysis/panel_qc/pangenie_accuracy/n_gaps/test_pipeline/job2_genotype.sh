#!/bin/bash
set -euo pipefail
cd /global/scratch/users/tbellg/claude_scratch/panel_fix2_chr5
D=/global/scratch/projects/fc_moilab/tbellg/kmate/panel/pangenie_genotyping/data
S=$(sed -n "${SLURM_ARRAY_TASK_ID}p" samples_153.txt)
[ -s genotyped/${S}_genotyping.vcf.gz ] && exit 0
FQ=tmp/${S}.fq; trap "rm -f $FQ" EXIT
if [ -f $D/preprocessed/${S}_1.dedup.fq.gz ]; then zcat $D/preprocessed/${S}_1.dedup.fq.gz $D/preprocessed/${S}_2.dedup.fq.gz > $FQ
elif [ -f $D/preprocessed/${S}.dedup.fq.gz ]; then zcat $D/preprocessed/${S}.dedup.fq.gz > $FQ
elif [ -f $D/loo_preprocessed/${S}_1P_dedup.fq.gz ]; then zcat $D/loo_preprocessed/${S}_1P_dedup.fq.gz $D/loo_preprocessed/${S}_2P_dedup.fq.gz > $FQ
else zcat $D/loo_preprocessed/${S}_dedup.fq.gz > $FQ; fi
/global/home/users/tbellg/miniforge3/envs/pangenie/bin/PanGenie -f idx/chr5_masked -i $FQ -o genotyped/$S -s $S -t 8 -j 8
/global/home/users/tbellg/miniforge3/envs/kmate/bin/bgzip -f genotyped/${S}_genotyping.vcf && /global/home/users/tbellg/miniforge3/envs/kmate/bin/tabix -p vcf genotyped/${S}_genotyping.vcf.gz
