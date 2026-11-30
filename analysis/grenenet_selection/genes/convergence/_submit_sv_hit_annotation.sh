#!/bin/bash
# build_sv_hit_annotation.py as a batch job: the per-record annotation layers (structural signatures, recurrence,
# protein, carrier landing site, TRF) for the current GEA hit list. Layers are cached under results/annot_cache/.
#SBATCH --job-name=sv_hit_annot
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=4 --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=logs/sv_hit_annot_%j.out
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes/convergence
/global/home/users/tbellg/miniforge3/envs/kmate/bin/python build_sv_hit_annotation.py
