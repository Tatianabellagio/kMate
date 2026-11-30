#!/bin/bash
#SBATCH --job-name=reads_id
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=1:00:00
#SBATCH --output=logs/reads_id_%x_%a.log
# usage: sbatch --array=1-5 _run_identity.sh prepare   |   sbatch --array=1-73 _run_identity.sh score
PG=/global/scratch/projects/fc_moilab/tbellg/kmate/panel/pangenie_genotyping/data
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/panel_qc/pangenie_accuracy
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
if [ "$1" = prepare ]; then $PY reads_vs_assemblies.py prepare $SLURM_ARRAY_TASK_ID; exit; fi
ECO=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" $PG/trueloo_founders.tsv | cut -f1)
$PY reads_vs_assemblies.py score $ECO $PG/loo_genotyped/${ECO}_genotyping.vcf.gz
