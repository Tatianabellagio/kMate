#!/bin/bash
# Truvari event-collapse sensitivity, in order (the paper figure truvari_event_collapse_sensitivity/):
#   1. truvari_sweep.py --chrom ChrN       (array, one task per chromosome)   -> truvari_sweep_ChrN.csv
#   2. truvari_pos_range.py                                                    -> truvari_bubble_pos_range.csv
#      sv_sfs_alleles_vs_events.py                                             -> sv_sfs_alleles_vs_events.csv
#   3. _build_truvari_sweep_nb.py  (basic)                                     -> the notebook and the figure
# Outputs in lib.SV_ADAPTIVE of the panel version. Needs that version's arch3_bubble_map.npz, arch3_event_map.npz
# and sv_event_catalog.csv. Usage:  KMATE_PANEL=arch3v2 bash r1_sv_negative_selection/_submit_truvari_sweep.sh
set -euo pipefail
export KMATE_PANEL=${KMATE_PANEL:-arch3v2}
case $KMATE_PANEL in arch3|arch3v2) ;; *) echo "KMATE_PANEL must be arch3 or arch3v2" >&2; exit 1;; esac
D=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
K=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python; BA=/global/home/users/tbellg/miniforge3/envs/basic/bin
LOGS=$D/logs$([ "$KMATE_PANEL" = arch3 ] || echo "_$KMATE_PANEL"); mkdir -p "$LOGS"
SB="sbatch --parsable --export=ALL --account=co_moilab --partition=savio4_htc --qos=savio_lowprio"
j1=$($SB --array=1-5 -c 1 --mem=4G -t 2:00:00 -J tv_sweep -o "$LOGS/truvari_sweep_%a_%A.log" \
     --wrap "$K -u $D/truvari_sweep.py --chrom Chr\$SLURM_ARRAY_TASK_ID")
j2=$($SB -c 1 --mem=8G -t 1:00:00 -J tv_tables -o "$LOGS/truvari_tables_%j.log" --dependency=afterok:$j1 \
     --wrap "$K -u $D/truvari_pos_range.py && $K -u $D/sv_sfs_alleles_vs_events.py")
j3=$($SB -c 1 --mem=8G -t 0:30:00 -J tv_nb -o "$LOGS/truvari_nb_%j.log" --dependency=afterok:$j2 \
     --wrap "export PATH=$BA:\$PATH; $BA/python -u $D/_build_truvari_sweep_nb.py")
echo "KMATE_PANEL=$KMATE_PANEL  sweep $j1 -> tables $j2 -> notebook $j3  (logs $LOGS)"
