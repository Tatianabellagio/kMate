#!/bin/bash
# Mask the passing SV events' sequences with the 276 de novo families of the Kang et al. 2023 pan-TE library
# (`_kang_lib_prep.py`), under the classification's protocol: RepeatMasker -s, GraffiTE container, same
# --home redirect. One array task per chromosome. Compared with our classification by `_kang_lib_compare.py`.
#SBATCH --job-name=kang_lib
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=16 --mem=32G
#SBATCH --time=12:00:00
#SBATCH --array=1-5
#SBATCH --exclude=n0041.savio4
#SBATCH --output=logs/kang_lib_%A_%a.out
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
T=/global/scratch/projects/fc_moilab/tbellg/kmate/telib
CH=Chr${SLURM_ARRAY_TASK_ID:?}
D=$PWD/results/sv_adaptive/kang_lib_test/$CH
# LIB / RM_SUB: test another library on the same queries, e.g. the SPLITREADER family sequences:
#   sbatch --export=ALL,LIB=$T/baduel2021/splitreader_families.lib,RM_SUB=rm_splitreader _submit_kang_lib.sh
LIB=${LIB:-$T/kang2023/kang_denovo.lib}; RM_SUB=${RM_SUB:-rm}
mkdir -p "$T/rmhome_kang$CH$RM_SUB"; rm -rf "$D/$RM_SUB"; mkdir -p "$D/$RM_SUB"
apptainer exec -B /global/scratch:/global/scratch --home "$T/rmhome_kang$CH$RM_SUB:/home/rmuser" "$T/graffite.sif" \
  /opt/RepeatMasker/RepeatMasker -lib "$LIB" -s -pa ${SLURM_CPUS_PER_TASK:-16} -dir "$D/$RM_SUB" "$D/query.fa"
echo "[$(date)] $CH done: $(awk 'NR>3' $D/$RM_SUB/query.fa.out | wc -l) hits"
