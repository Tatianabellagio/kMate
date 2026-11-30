#!/bin/bash
#SBATCH --job-name=score_freq
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=2
#SBATCH --mem=20G
#SBATCH --time=1:00:00
#SBATCH --output=logs/freq_%a.log
# usage: sbatch --array=1-73 _run_freq.sh <trueloo|ingraph>   (exact scoring split by variant frequency)
PG=/global/scratch/projects/fc_moilab/tbellg/kmate/panel/pangenie_genotyping/data
ECO=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" $PG/trueloo_founders.tsv | cut -f1)
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/panel_qc/pangenie_accuracy
export PYTHONDONTWRITEBYTECODE=1
TAG=$1; DIR=$PG/trueloo_genotyped; [ "$TAG" = ingraph ] && DIR=$PG/loo_genotyped
[ -s freq/${TAG}_${ECO}.csv ] && { echo "done already"; exit 0; }
/global/home/users/tbellg/miniforge3/envs/kmate/bin/python score_freq.py $ECO $DIR/${ECO}_genotyping.vcf.gz $TAG
