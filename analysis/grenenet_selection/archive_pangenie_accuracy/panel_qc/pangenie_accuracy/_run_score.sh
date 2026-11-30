#!/bin/bash
#SBATCH --job-name=arch3_score
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=1:00:00
#SBATCH --output=logs/score_%x_%a.log
# usage: sbatch --array=1-73 _run_score.sh <tag: ingraph|trueloo>
# ingraph = old calls, founder's own assembly in the graph (loo_genotyped/)
# trueloo = founder removed from the graph (trueloo_genotyped/)
TAG=$1
PG=/global/scratch/projects/fc_moilab/tbellg/kmate/panel/pangenie_genotyping/data
DIR=$PG/loo_genotyped; [ "$TAG" = trueloo ] && DIR=$PG/trueloo_genotyped
ECO=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" $PG/trueloo_founders.tsv | cut -f1)
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/panel_qc/pangenie_accuracy
export PYTHONDONTWRITEBYTECODE=1
[ -s scores/${TAG}_${ECO}.csv ] && { echo "done already"; exit 0; }
/global/home/users/tbellg/miniforge3/envs/kmate/bin/python score_loo_arch3.py score $ECO $DIR/${ECO}_genotyping.vcf.gz $TAG
