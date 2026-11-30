#!/bin/bash
#SBATCH --job-name=tfbspay
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=savio_lowprio
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --requeue
#SBATCH --output=/global/home/users/tbellg/kmate/analysis/grenenet_selection/cargo/results/_tfbs_payload_%j.out
#SBATCH --error=/global/home/users/tbellg/kmate/analysis/grenenet_selection/cargo/results/_tfbs_payload_%j.out
# TF-binding payload of the 193 significant SV insertions, each against its own
# dinucleotide-shuffled null.
set -uo pipefail
D=/global/home/users/tbellg/kmate/analysis/grenenet_selection/cargo
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
cd $D && $PY -u tfbs_insertion_payload.py --shuffles 100 --procs 16
