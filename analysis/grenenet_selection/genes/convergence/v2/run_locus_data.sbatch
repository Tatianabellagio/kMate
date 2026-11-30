#!/bin/bash
#SBATCH --job-name=locus_v2
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=3:00:00
#SBATCH --requeue
#SBATCH --array=0-7
#SBATCH --output=/global/scratch/projects/fc_moilab/tbellg/kmate/logs/locus_v2/locus_%A_%a.out
#SBATCH --error=/global/scratch/projects/fc_moilab/tbellg/kmate/logs/locus_v2/locus_%A_%a.out
# v2 candidate catalog: per-gene locus extracts (v2/locus_data.py) for the gene list in
# logs/locus_v2/list<VSUF>_<task>.txt (one AGI per whitespace; VSUF = '' for arch3, _arch3v2 for arch3v2).
# Panel: KMATE_PANEL of the submitting shell (sbatch exports it), default arch3v2; outputs go to lib.V2_LIST/locus/.
# Old runs: ~18 min and ~8.7 GB per task of ~50 genes (40132245, arch3).
set -euo pipefail
export KMATE_PANEL=${KMATE_PANEL:-arch3v2}
case "$KMATE_PANEL" in arch3) VS="";; arch3v2) VS="_arch3v2";; *) echo "KMATE_PANEL must be arch3 or arch3v2"; exit 1;; esac
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes/convergence
/global/home/users/tbellg/miniforge3/envs/kmate/bin/python -u v2/locus_data.py $(cat /global/scratch/projects/fc_moilab/tbellg/kmate/logs/locus_v2/list${VS}_${SLURM_ARRAY_TASK_ID}.txt)
echo TASK_DONE
