#!/bin/bash
#SBATCH --job-name=rm_cargo
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=16 --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=logs/rm_cargo_%A.out
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export PATH=/global/home/users/tbellg/miniforge3/envs/novelseq/bin:$PATH
export KMATE_THREADS=16
/global/home/users/tbellg/miniforge3/envs/basic/bin/python _rm_insertion_cargo.py
