#!/bin/bash
# snp_sv_ld_by_rank.py: score (array, one chromosome per task). The plot step runs as a dependent job:
#   a=$(sbatch --parsable _submit_snp_sv_ld_by_rank.sh); sbatch --dependency=afterok:$a --array=0 _submit_snp_sv_ld_by_rank.sh plot
#SBATCH --job-name=snp_sv_ld_rank
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=24G
#SBATCH --time=04:00:00
#SBATCH --array=0-4
#SBATCH --output=logs/snp_sv_ld_rank_%A_%a.out
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes/convergence
export KMATE_PANEL=arch3v2
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
if [ "${1:-score}" = "plot" ]; then $PY snp_sv_ld_by_rank.py plot; else
  CH=(Chr1 Chr2 Chr3 Chr4 Chr5); $PY snp_sv_ld_by_rank.py score ${CH[$SLURM_ARRAY_TASK_ID]}; fi
