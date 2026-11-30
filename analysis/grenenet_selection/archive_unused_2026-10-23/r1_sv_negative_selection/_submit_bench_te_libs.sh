#!/bin/bash
# Benchmark of A. thaliana TE libraries (`_bench_te_libs_prep.py` -> this -> `_bench_te_libs_eval.py`).
# RepeatMasker -s, low-complexity masking on, in the GraffiTE container (the classification's protocol), every
# library x every query chunk: 9 libraries x 6 chunks (tasks 0-53; the two RepBase-appendix libraries are 42-53) (Chr1..Chr5 passing SV events + the CDS negative control).
#SBATCH --job-name=te_bench
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=16 --mem=32G
#SBATCH --time=24:00:00
#SBATCH --array=0-41
#SBATCH --exclude=n0041.savio4
#SBATCH --output=logs/te_bench_%A_%a.out
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
T=/global/scratch/projects/fc_moilab/tbellg/kmate/telib
LIBS=(tair10_longest repbase combined kang_full kang_denovo splitreader tair10_copies repbase_app combined_app)
CHUNKS=(Chr1 Chr2 Chr3 Chr4 Chr5 cds)
i=${SLURM_ARRAY_TASK_ID:?}
L=${LIBS[$((i / 6))]}; C=${CHUNKS[$((i % 6))]}
Q=$PWD/results/sv_adaptive/te_lib_bench/queries/$C.fa
D=$PWD/results/sv_adaptive/te_lib_bench/$L/$C
H=$T/rmhome_bench_${L}_${C}
rm -rf "$D"; mkdir -p "$D" "$H"
echo "[$(date)] $(hostname) lib=$L chunk=$C"
apptainer exec -B /global/scratch:/global/scratch --home "$H:/home/rmuser" "$T/graffite.sif" \
  /opt/RepeatMasker/RepeatMasker -lib "$T/bench/$L.lib" -s -pa ${SLURM_CPUS_PER_TASK:-16} -dir "$D" "$Q"
echo "[$(date)] done: $(awk 'NR>3' $D/$C.fa.out 2>/dev/null | wc -l) hits"
