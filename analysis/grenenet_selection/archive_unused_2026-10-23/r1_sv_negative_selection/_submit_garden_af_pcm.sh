#!/bin/bash
# Rebuild the garden allele-frequency tables with carrier ancestry (pcm, mean kinship PCs of the minor allele's carriers)
# added, then the per-generation plot pools (SV events + the SNP sample). Every array the tables held before must come
# out identical: checked on 2026-10-08 against copies of the previous tables -- all 19 arrays of garden_af_event.npz
# and garden_sgslope_event.npz, and sv_event_catalog_p_poolaf.npy, unchanged; the SNP sample of garden_afgen_event.npz
# equals garden_af_event.npz's SNP rows, same order (one-off check; the copies were then deleted).
# Panel version: KMATE_PANEL=arch3v2 sbatch _submit_garden_af_pcm.sh (sbatch passes the environment; default arch3v2). Outputs then go to
# results/sv_adaptive_arch3v2/; the log name carries the job id and its first line names the panel.
#SBATCH --job-name=garden_af_pcm
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=96G
#SBATCH --time=04:00:00
#SBATCH --exclude=n0041.savio4
#SBATCH --output=logs/garden_af_pcm_%j.out
set -euo pipefail
echo "panel: ${KMATE_PANEL:-arch3v2}"
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
for st in af gslope gen; do echo "== GARDEN_STAT=$st"; GARDEN_STAT=$st $PY _sv_garden_af.py; done
