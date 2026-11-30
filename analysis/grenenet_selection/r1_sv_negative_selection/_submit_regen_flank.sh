#!/bin/bash
# Rebuild every FIGURE INPUT that carries a genomic-context label, after the project-wide location rule change
# (2026-10-07): an SV (>= 50 bp) is located by the two bases flanking its variable segment, which both alleles share
# (`_sv_sfs_context.locate`), not by the span of its REF allele. The catalog, the reported burden tables and the strata
# are rebuilt by `_submit_regen_ctx.sh`; this array rebuilds the spectra, garden frequencies and the context
# decomposition the main figures and the context-cascade notebook read.
#SBATCH --job-name=regen_flank
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=96G
#SBATCH --time=12:00:00
#SBATCH --array=0-9
#SBATCH --exclude=n0041.savio4
#SBATCH --output=logs/regen_flank_%A_%a.out
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
case $SLURM_ARRAY_TASK_ID in
  0) echo "[garden af]";             GARDEN_STAT=af $PY _sv_garden_af.py ;;
  1) echo "[garden s]";              GARDEN_STAT=s $PY _sv_garden_af.py ;;
  2) echo "[grenenet sfs event]";    SV_UNIT=event $PY _sv_grenenet_sfs.py ;;
  3) echo "[grenenet sfs cr70]";     SV_UNIT=event SV_CALL_MIN=0.7 $PY _sv_grenenet_sfs.py ;;
  4) echo "[classic sfs]";           $PY _sv_classic_sfs.py ;;
  5) echo "[classic sfs cr70]";      SV_CALL_MIN=0.7 $PY _sv_classic_sfs.py ;;
  6) echo "[sfs context]";           $PY _sv_sfs_context.py ;;
  7) echo "[sfs origin event]";      SV_UNIT=event $PY _sv_sfs_context_origin.py ;;
  8) echo "[sfs origin event cr70]"; SV_UNIT=event SV_CALL_MIN=0.7 $PY _sv_sfs_context_origin.py ;;
  9) echo "[context decomposition]"; $PY _sv_context_decomposition.py ;;
esac
echo "[$(date)] done"
