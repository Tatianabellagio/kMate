#!/bin/bash
#SBATCH --job-name=zeros_evid
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=2:00:00
#SBATCH --output=/global/scratch/projects/fc_moilab/tbellg/kmate/logs/zeros_evid_%A_%a.out
# One evidence sheet per array task (line N of logs/zeros_rerun_evidence_list.txt), preceded by the folder's Dubin cold
# expression test (also zeros-kept now). Submit: sbatch --array=1-N run_zeros_rerun_evidence.sbatch
G=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes
cd $G/convergence
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
F=$G/$(sed -n "${SLURM_ARRAY_TASK_ID}p" logs/zeros_rerun_evidence_list.txt)
D=$(dirname $F); [ "$(basename $D)" = scripts ] && D=$(dirname $D)
echo "=== $F"
[ -f $D/candidate.json ] && { echo "--- dubin"; $PY -u dubin_cold_expression.py $D || echo "!!! dubin FAILED"; }
$PY -u $F
