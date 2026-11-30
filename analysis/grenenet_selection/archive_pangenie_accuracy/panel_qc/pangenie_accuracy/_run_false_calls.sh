#!/bin/bash
#SBATCH --job-name=false_calls
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=1:00:00
#SBATCH --output=logs/false_calls_%a.log
# usage: sbatch --array=1-73 _run_false_calls.sh   (true leave-one-out calls)
PG=/global/scratch/projects/fc_moilab/tbellg/kmate/panel/pangenie_genotyping/data
ECO=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" $PG/trueloo_founders.tsv | cut -f1)
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/panel_qc/pangenie_accuracy
export PYTHONDONTWRITEBYTECODE=1
[ -s false_calls/${ECO}.csv.gz ] && { echo "done already"; exit 0; }
/global/home/users/tbellg/miniforge3/envs/kmate/bin/python false_call_diagnostics.py $ECO $PG/trueloo_genotyped/${ECO}_genotyping.vcf.gz
