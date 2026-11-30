#!/bin/bash
#SBATCH --job-name=cds_classes
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=4:00:00
#SBATCH --output=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/logs/cds_classes_%j.out
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
~/miniforge3/envs/basic/bin/python _cds_genes_classes.py
~/miniforge3/envs/basic/bin/python _cds_genes_classes_followup.py
