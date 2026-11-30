#!/bin/bash
# RepeatMasker every SV insertion (172,220 sequences, 389 Mb) with the combined TAIR10 + RepBase 31.09
# library, one array task per chromosome. This replaces the dc-megablast-vs-TAIR10 cargo call used so far:
# that asked "is this sequence present elsewhere in Col-0", which is a different question from "is this
# sequence a TE", and it answered it from a single best HSP. On the 12,981 model insertions the combined
# library masks 76.8% of inserted sequence as TE, against 61.0% for the TAIR10-only library, so the
# Col-0-derived library was measurably limiting.
#SBATCH --job-name=rm_allins
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=16 --mem=48G
#SBATCH --time=24:00:00
#SBATCH --array=1-5
#SBATCH --output=logs/rm_allins_%A_%a.out
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
T=/global/scratch/projects/fc_moilab/tbellg/kmate/telib
CH=Chr$SLURM_ARRAY_TASK_ID
D=results/sv_adaptive/rm_cargo/allins/$CH
mkdir -p "$D" "$T/rmhome_all$CH"
apptainer exec -B /global/scratch:/global/scratch --home "$T/rmhome_all$CH:/home/rmuser" \
  "$T/graffite.sif" /opt/RepeatMasker/RepeatMasker \
  -pa 4 -lib "$T/combined_tair10_repbase.rm.lib" -nolow -norna -no_is -gff \
  -dir "$PWD/$D" "$PWD/results/sv_adaptive/seq/insertions_$CH.fa"
echo "[$(date)] $CH done"
