#!/bin/bash
#SBATCH --job-name=svannot
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=savio_lowprio
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=8:00:00
#SBATCH --requeue
#SBATCH --output=/global/home/users/tbellg/kmate/analysis/grenenet_selection/genes/convergence/results/_svannot_%j.out
#SBATCH --error=/global/home/users/tbellg/kmate/analysis/grenenet_selection/genes/convergence/results/_svannot_%j.out
# Six annotation layers for the 193 significant SV insertions.
# Idempotent: layers already cached under results/annot_cache are skipped.
set -uo pipefail
D=/global/home/users/tbellg/kmate/analysis/grenenet_selection/genes/convergence
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
cd $D && $PY -u build_sv_hit_annotation.py
