#!/bin/bash
# The GrENE-Net purging analysis on Truvari events with every variant followed by its MINOR allele among its called
# founders (COUNT=minor; SNPs, short indels and SV events alike), for `sv_purging_fixed_allele.ipynb`
# (`_build_sv_purging_fixed_allele_nb.py`). Outputs tagged _event2_minor / _event_minor; nothing else is overwritten.
# Needs nonsnp_event_units.npz with the called-founder fields (`_build_event_units.py`).
#   0: temporal residuals -> per-variant classification -> genomic context (chained, each reads the previous)
#   1: founder spectra by context and carrier origin (section 7)
#SBATCH --job-name=purging_minor
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=96G
#SBATCH --time=06:00:00
#SBATCH --array=0-1
#SBATCH --exclude=n0041.savio4
#SBATCH --output=logs/purging_minor_%A_%a.out
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
export COUNT=minor SV_UNIT=event
echo "[$(date)] host=$(hostname) task=$SLURM_ARRAY_TASK_ID"
case $SLURM_ARRAY_TASK_ID in
  0) export SV_MIN_MAC=2
     echo "[temporal]";  $PY _sv_temporal_climate_matched.py
     echo "[classify]";  $PY _sv_purging_classify.py
     echo "[annotate]";  SV_TAG=_event2_minor $PY _sv_purging_annotate.py ;;
  1) echo "[sfs origin]"; $PY _sv_sfs_context_origin.py ;;
esac
echo "[$(date)] done"
