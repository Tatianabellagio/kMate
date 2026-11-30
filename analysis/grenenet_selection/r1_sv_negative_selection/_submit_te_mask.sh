#!/bin/bash
# TE masking of every SV allele: RepeatMasker with GraffiTE's settings, one chunk per array task.
#
# Exactly the RepeatMasker call of GraffiTE's bin/repmask_vcf.sh (same container, `-s`, low-complexity masking on,
# which GraffiTE recommends), on all 227,851 SV records at once (_te_mask_prep.py), with the RepBase A. thaliana
# library. GraffiTE's OneCode step is not run: the classification works from the raw .out (OneCode emits no
# Helitrons). GraffiTE itself is run separately, only for its TSD search (_submit_graffite.sh).
#
# --home on scratch: RepeatMasker writes a BLAST cache to $HOME, whose locking makes makeblastdb fail inside
# apptainer.
# Panel version: KMATE_PANEL=arch3v2 sbatch _submit_te_mask.sh (sbatch passes the environment; default arch3v2). Outputs then go to
# results/sv_adaptive_arch3v2/; the log name carries the job id and its first line names the panel.
#SBATCH --job-name=te_mask
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=32 --mem=64G
#SBATCH --time=24:00:00
#SBATCH --array=0-23
#SBATCH --exclude=n0041.savio4
#SBATCH --output=logs/te_mask_%A_%a.out
set -euo pipefail
echo "panel: ${KMATE_PANEL:-arch3v2}"
# absolute, not $SLURM_SUBMIT_DIR: from inside an salloc shell that points at wherever salloc was run
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
T=/global/scratch/projects/fc_moilab/tbellg/kmate/telib
LIB=$T/repbase_athrep.rm.lib
case "${KMATE_PANEL-arch3}" in arch3|arch3v2) ;; *) echo "KMATE_PANEL must be arch3 or arch3v2, not $KMATE_PANEL"; exit 1;; esac
V=""; [ "${KMATE_PANEL:-arch3v2}" = arch3 ] || V="_$KMATE_PANEL"     # versioned SV layer dir (lib.SV_ADAPTIVE)
D=$PWD/results/sv_adaptive$V/graffite/mask/chunk_$(printf %02d "${SLURM_ARRAY_TASK_ID:?}")
NP=${SLURM_CPUS_PER_TASK:-$(nproc)}
mkdir -p "$T/rmhome_mask$V$SLURM_ARRAY_TASK_ID"
cd "$D"
rm -rf repeatmasker_dir
apptainer exec -B /global/scratch:/global/scratch --home "$T/rmhome_mask$V$SLURM_ARRAY_TASK_ID:/home/rmuser" "$T/graffite.sif" \
  /opt/RepeatMasker/RepeatMasker -lib "$LIB" -s -dir repeatmasker_dir -pa "$NP" indels.fa
echo "[$(date)] $(basename "$D") done: $(grep -c '^>' indels.fa) sequences, $(awk 'NR>3' repeatmasker_dir/indels.fa.out | wc -l) hits"
