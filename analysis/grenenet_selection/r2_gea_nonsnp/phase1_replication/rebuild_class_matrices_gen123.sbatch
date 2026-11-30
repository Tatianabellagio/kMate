#!/bin/bash
#SBATCH --job-name=classmat123
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=savio_lowprio
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=4:00:00
#SBATCH --output=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r2_gea_nonsnp/phase1_replication/logs/classmat123_%j.out
#SBATCH --error=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r2_gea_nonsnp/phase1_replication/logs/classmat123_%j.out
# Panel from KMATE_PANEL (lib default arch3v2): writes results/class_matrices_cr50_gen0123{lib.VSUF}/ (MAF>=0.05 and
# called in >= 50% of the founders, the GEA floor), the gen0-3 tables of the shared-Drive AF export (push_af_matrices_to_drive.sh).
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r2_gea_nonsnp/phase1_replication
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
V=${KMATE_PANEL:-arch3v2}; S=""; [ "$V" = arch3 ] || S="_$V"     # panel version suffix (lib.VSUF)
echo "== host $(hostname) =="
$PY -u build_class_matrices.py --classes snp sv smallindel --gens 1 2 3 --min-call-rate 0.50 --out results/class_matrices_cr50_gen0123$S
echo "== ALLDONE_CLASSMAT123 =="
