#!/bin/bash
#SBATCH --job-name=axinfl
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=savio_lowprio
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=4:00:00
#SBATCH --requeue
#SBATCH --output=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r2_gea_nonsnp/phase1_replication/results/multiaxis/_axis_inflation_%j.out
#SBATCH --error=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r2_gea_nonsnp/phase1_replication/results/multiaxis/_axis_inflation_%j.out
# Why is lambda axis-specific, and is it a low-frequency effect? See axis_inflation.py.
# The three parts in one job, cheapest first. The MAF sweep re-reads 88 per-record CSVs
# (4.6 GB) and the snp class alone is ~45 min, which is why this is a batch job and not a
# background shell -- the whole thing must survive losing the interactive session.
set -uo pipefail
D=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r2_gea_nonsnp/phase1_replication/multiaxis
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python

echo "=== gardens (leave out the founder-sweep gardens)"
$PY "$D/axis_inflation.py" --part gardens
echo "=== maf: non-SNP classes first (the candidate-relevant ones)"
$PY "$D/axis_inflation.py" --part maf --classes nonsnp,sv,smallindel
echo "=== maf: snp (slow; lambda is class-independent, so this is the cross-check)"
$PY "$D/axis_inflation.py" --part maf --classes snp
echo "ALL_DONE"
