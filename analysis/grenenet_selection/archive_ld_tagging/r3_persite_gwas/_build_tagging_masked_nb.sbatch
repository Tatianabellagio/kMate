#!/bin/bash
#SBATCH -A co_moilab
#SBATCH -p savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -t 00:45:00
#SBATCH -J tag_nb
#SBATCH -o /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/logs/tag_nb_%j.log
hostname
export PATH=/global/home/users/tbellg/miniforge3/envs/basic/bin:$PATH
cd /global/scratch/projects/fc_moilab/tbellg/kmate
python analysis/grenenet_selection/r3_persite_gwas/_build_tagging_masked_nb.py
