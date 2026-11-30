#!/bin/bash
#SBATCH --job-name=vg_graph_p231_sv
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --time=06:00:00
#SBATCH --output=benchmarks/accuracy_vs_competitors/logs/%x_%j.out
#SBATCH --error=benchmarks/accuracy_vs_competitors/logs/%x_%j.out
set -eo pipefail
# Track B (SV arm): build the p231 giraffe graph that CONTAINS the SV bubbles, so
# vg can genotype SV allele frequencies (the SNP-only autoidx graph has zero SVs).
# Two stages, mirroring build_giraffe_graph_p231.sbatch:
#   1. panel_sv_p231_Chr1.vcf.gz from arch3 merged_231 (build_shared_sv_panel.sh)
#   2. vg autoindex --workflow giraffe from TAIR10 Chr1 + that SV VCF -> GBZ/dist/min.
# Relocatable: run from submission dir (submit from repo root).
cd "${SLURM_SUBMIT_DIR:-.}"
T=${SLURM_CPUS_PER_TASK:-32}
W=benchmarks/accuracy_vs_competitors/work
REF_FULL=/global/scratch/users/tbellg/pang/pang_1001gplus/20260209_Exposito-Alonso/chr_only/TAIR10.chr.iupacN.fa
SITES=$W/panel_sv_p231_Chr1.vcf.gz
IDXDIR=$W/autoidx_p231_sv_Chr1
mkdir -p "$W" benchmarks/accuracy_vs_competitors/logs
echo "[$(date)] host=$(hostname) T=$T"

# --- Stage 1: SV panel VCF (bcftools; light) ---
if [ ! -s "$SITES" ]; then
  source ~/miniforge3/etc/profile.d/conda.sh && conda activate kmate
  echo "[$(date)] build shared SV panel (p231)"
  bash benchmarks/accuracy_vs_competitors/scripts/build_shared_sv_panel.sh p231 Chr1 50
  conda deactivate || true
else
  echo "[$(date)] reuse shared SV panel $SITES"
fi
echo "[$(date)] shared SV records: $(zcat "$SITES" | grep -vc '^#')"

# --- Stage 2: vg autoindex giraffe graph from ref + SV VCF ---
source ~/miniforge3/etc/profile.d/conda.sh && conda activate vg
REF=$W/TAIR10_Chr1.fa
[ -s "$REF.fai" ] || { echo "[$(date)] extract Chr1 ref"; samtools faidx "$REF_FULL" Chr1 > "$REF"; samtools faidx "$REF"; }

if [ ! -s "$IDXDIR/graph.giraffe.gbz" ]; then
  echo "[$(date)] vg autoindex --workflow giraffe (p231 SV VCF)"
  mkdir -p "$IDXDIR"
  vg autoindex --workflow giraffe -r "$REF" -v "$SITES" -p "$IDXDIR/graph" -t "$T"
else
  echo "[$(date)] reuse autoindex graph $IDXDIR"
fi
echo "[$(date)] DONE. graph files:"
ls -la "$IDXDIR"/graph* 2>/dev/null | awk '{print $NF, $5}'
