#!/bin/bash
# Re-audit dossier genes on the variant their dossier draws (event mode for multi-record SV events), 2026-10-12.
# One array task per line of logs/reaudit_2026-10-12.list ("<folder> <SYM>"). Old audit files in the folder are moved
# to <folder>/old_audit_2026-10-12/ before the new ones are copied in.
#SBATCH --job-name=reaudit
#SBATCH --account=co_moilab
#SBATCH --qos=savio_lowprio
#SBATCH --requeue
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=32G
#SBATCH --time=2:00:00
#SBATCH --output=logs/reaudit_%A_%a.out
set -uo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes/convergence
export PATH=/global/home/users/tbellg/miniforge3/envs/meme/bin:$PATH
P=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
read -r FOLDER SYM < <(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" logs/reaudit_2026-10-12.list)
echo "[$(date)] $(hostname) $SYM -> $FOLDER"
$P audit_candidate.py "$SYM" > /dev/null || { echo "AUDIT FAILED $SYM"; exit 1; }
$P neighbour_expression.py "$SYM" > /dev/null || echo "neighbour_expression failed for $SYM (audit kept)"
mkdir -p "$FOLDER/old_audit_2026-10-12"
for x in audit.txt rivals.csv neighbours.csv; do
  [ -f "$FOLDER/$x" ] && mv "$FOLDER/$x" "$FOLDER/old_audit_2026-10-12/$x"
  [ -f "results/audit/${SYM}_$x" ] && cp "results/audit/${SYM}_$x" "$FOLDER/$x"
done
rmdir "$FOLDER/old_audit_2026-10-12" 2>/dev/null
echo "[$(date)] done $SYM"
