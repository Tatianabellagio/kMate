#!/bin/bash
# Gene content of every insertion event from the annotation of a carrier assembly (`_insertion_asm_genes.py`):
# place flank+ALT+flank in one 1001G+ carrier assembly with minimap2, then read its Liftoff-TAIR10 and Helixer
# gene models inside the placed interval. One array task per chromosome.
# Panel version: KMATE_PANEL=arch3v2 sbatch _submit_asm_genes.sh (sbatch passes the environment; default arch3v2). Outputs then go to
# results/sv_adaptive_arch3v2/; the log name carries the job id and its first line names the panel.
#SBATCH --job-name=asm_genes
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=8 --mem=32G
#SBATCH --time=12:00:00
#SBATCH --array=1-5
#SBATCH --exclude=n0041.savio4
#SBATCH --output=logs/asm_genes_%A_%a.out
set -euo pipefail
echo "panel: ${KMATE_PANEL:-arch3v2}"
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
KMATE_THREADS=${SLURM_CPUS_PER_TASK:-8} /global/home/users/tbellg/miniforge3/envs/basic/bin/python \
  _insertion_asm_genes.py Chr${SLURM_ARRAY_TASK_ID:?}
