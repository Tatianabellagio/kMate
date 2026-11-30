#!/bin/bash
#SBATCH -A co_moilab
#SBATCH -p savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH -c 2
#SBATCH --mem=8G
#SBATCH -t 00:20:00
#SBATCH -J ld_nb
#SBATCH -o /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/logs/ld_nb_%j.log
hostname
export PATH=/global/home/users/tbellg/miniforge3/envs/basic/bin:$PATH
cd /global/scratch/projects/fc_moilab/tbellg/kmate
python analysis/grenenet_selection/qc/_build_ld_decay_panels_nb.py
