#!/bin/bash
#SBATCH --job-name=bi_sim
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=savio_lowprio
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=4:00:00
# Env: SCALE, OUT. Writes OUT/ref.fa(.fai) and OUT/panel.vcf.gz(.tbi).
set -euo pipefail
source ~/miniforge3/etc/profile.d/conda.sh && conda activate kmate
python -I $(dirname "$SIMPY")/simulate_panel.py --out $OUT --scale $SCALE | tail -3
