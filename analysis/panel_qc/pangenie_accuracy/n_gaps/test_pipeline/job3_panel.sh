#!/bin/bash
set -euo pipefail
cd /global/scratch/users/tbellg/claude_scratch/panel_fix2_chr5
B=/global/home/users/tbellg/miniforge3/envs/kmate/bin/bcftools; TABIX=/global/home/users/tbellg/miniforge3/envs/kmate/bin/tabix; PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
# GQ>=20 mask per founder, merge in the production sample order (= pg_153_chr5 header)
mkdir -p gq20
while read s; do [ -s gq20/$s.vcf.gz ] || { $B +setGT genotyped/${s}_genotyping.vcf.gz -Oz -o gq20/$s.vcf.gz -- -t q -n . -e 'FMT/GQ>=20'; $TABIX -p vcf gq20/$s.vcf.gz; }; done < samples_153.txt
$B merge $(sed 's#^#gq20/#; s#$#.vcf.gz#' samples_153.txt) --threads 8 -Oz -o fix2/pg_153_chr5.vcf.gz
$TABIX -p vcf fix2/pg_153_chr5.vcf.gz
[ "$($B query -l fix2/pg_153_chr5.vcf.gz | diff - samples_153.txt | wc -l)" = 0 ]
# check: v2 transfer on the production PanGenie input reproduces the first test's fixed transfer exactly
$PY transfer_id_annotation_v2.py --cactus /global/scratch/projects/fc_moilab/tbellg/kmate/panel/arch3/chr5/chr5_135_annotated.sorted.vcf.gz --pg /global/scratch/projects/fc_moilab/tbellg/kmate/panel/arch3/chr5/pg_153_chr5.vcf.gz --out check_v2.vcf
cmp check_v2.vcf ../panel_fix_chr5/fix/pg_153_chr5_annotated.vcf && echo "v2 == fix-1 transfer on production input: IDENTICAL"; rm -f check_v2.vcf
# panel A2 -> A4 -> A5 with the v2 transfer
S=/global/scratch/projects/fc_moilab/tbellg/kmate/panel/arch3/chr5
for f in chr5_135_annotated.sorted.vcf.gz chr5_135_annotated.sorted.vcf.gz.tbi chr5_135_annotated_biallelic.sorted.vcf.gz chr5_135_annotated_biallelic.sorted.vcf.gz.tbi cactus_78_chr5_haploid.vcf.gz cactus_78_chr5_haploid.vcf.gz.tbi; do ln -sf $S/$f fix2/$f; done
sed -e "s#^TRANSFER=.*#TRANSFER=/global/scratch/users/tbellg/claude_scratch/panel_fix2_chr5/transfer_id_annotation_v2.py#" -e "s#^CONVERT=.*#CONVERT=/global/scratch/projects/fc_moilab/tbellg/kmate/external/pangenie-tools/pipelines/run-from-callset/scripts/convert-to-biallelic.py#" $S/jobA2_pg_chr5.sh > fix2/jobA2.sh
cp $S/jobA4_merge_chr5.sh fix2/jobA4.sh
sed -e "s#^BUILD_CN=.*#BUILD_CN=/global/scratch/projects/fc_moilab/tbellg/kmate/src/build_var_pa.py#" $S/jobA5_build_cnvar.sh > fix2/jobA5.sh
export ARCH3_CHR1_DIR=/global/scratch/users/tbellg/claude_scratch/panel_fix2_chr5/fix2
bash fix2/jobA2.sh && bash fix2/jobA4.sh && bash fix2/jobA5.sh
