#!/bin/bash
# Panel version: KMATE_PANEL=arch3v2 sbatch _submit_graffite_vcf.sh (sbatch passes the environment; default arch3v2). Outputs then go to
# results/sv_adaptive_arch3v2/; the log name carries the job id and its first line names the panel.
#SBATCH --job-name=gt_vcf
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=16G
#SBATCH --time=03:00:00
#SBATCH --output=logs/gt_vcf_%A.out
set -euo pipefail
echo "panel: ${KMATE_PANEL:-arch3v2}"
cd "$SLURM_SUBMIT_DIR"
/global/home/users/tbellg/miniforge3/envs/basic/bin/python _make_graffite_vcf.py
