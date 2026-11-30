#!/bin/bash
set -euo pipefail
cd /global/scratch/users/tbellg/claude_scratch/panel_fix2_chr5
V=/global/scratch/users/tbellg/pang/pang_1001gplus/pang_all/output/pang_1001gplus_all.vcf.gz
REF=/global/scratch/users/tbellg/pang/pang_1001gplus/20260209_Exposito-Alonso/chr_only/TAIR10.chr.fa
/global/home/users/tbellg/miniforge3/envs/kmate/bin/bcftools view -r Chr5 $V | /global/home/users/tbellg/miniforge3/envs/kmate/bin/python -u mask_n_alleles.py > chr5.masked.dipl.vcf
/global/home/users/tbellg/miniforge3/envs/kmate/bin/samtools faidx $REF Chr5 > chr5.fa
/global/home/users/tbellg/miniforge3/envs/pangenie/bin/PanGenie-index -r chr5.fa -v chr5.masked.dipl.vcf -o idx/chr5_masked -t 8 -k 31
grep -c "skip variant" logs/job1_*.err || true
