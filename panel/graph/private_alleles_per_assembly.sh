#!/bin/bash
#SBATCH --job-name=private_alleles
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=6
#SBATCH --mem=8G
#SBATCH --time=4:00:00
#SBATCH --output=/global/scratch/projects/fc_moilab/tbellg/kmate/panel/graph/logs/private_alleles_%j.out
# Private alleles and CONFLICT records per assembly in the pang_135 graph VCF -> private_alleles_per_assembly.tsv.
# env: kmate. Usage: sbatch panel/graph/private_alleles_per_assembly.sh
set -euo pipefail
E=/global/home/users/tbellg/miniforge3/envs/kmate/bin
G=/global/scratch/projects/fc_moilab/tbellg/kmate/panel/graph
$E/python -u $G/private_alleles_per_assembly.py --bcftools $E/bcftools \
  --vcf /global/scratch/users/tbellg/pang/pang_1001gplus/pang_all/output/pang_1001gplus_all.vcf.gz \
  --out $G/private_alleles_per_assembly.tsv
