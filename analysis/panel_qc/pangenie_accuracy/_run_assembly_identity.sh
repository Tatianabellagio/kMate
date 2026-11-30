#!/bin/bash
#SBATCH --job-name=asm_identity
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=2:00:00
#SBATCH --output=logs/assembly_identity.log
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/panel_qc/pangenie_accuracy
export PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1
/global/home/users/tbellg/miniforge3/envs/kmate/bin/python assembly_identity_fast.py
