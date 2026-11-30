#!/bin/bash
#SBATCH --job-name=vg_graph_p231
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --time=06:00:00
#SBATCH --output=benchmarks/accuracy_vs_competitors/logs/%x_%j.out
#SBATCH --error=benchmarks/accuracy_vs_competitors/logs/%x_%j.out
set -eo pipefail
# Build the p231 giraffe graph for the vg-vs-kMate comparison on the PRODUCTION
# panel (apples-to-apples with the p231 kMate grid). Two stages:
#   1. shared SNP panel VCF from the arch3 merged_231 VCF (build_shared_snp_panel.sh
#      p231) -- the SAME sites kMate/truth use, biallelic SNPs, haploid->phased-homo.
#   2. vg autoindex --workflow giraffe from TAIR10 Chr1 + that SNP VCF -> GBZ/dist/min.
# The VCF-construct graph (vs the p80 cactus graph) is the tractable panel-matched
# approach; variants/coords match the scored sites exactly, mirroring the SV
# autoindex path (run_vg_sv_autoidx.sbatch).
cd /global/scratch/users/tbellg/kmate
T=${SLURM_CPUS_PER_TASK:-32}
ROOT=/global/scratch/users/tbellg/kmate
W=$ROOT/benchmarks/accuracy_vs_competitors/work
REF_FULL=/global/scratch/users/tbellg/pang/pang_1001gplus/20260209_Exposito-Alonso/chr_only/TAIR10.chr.iupacN.fa
SITES=$W/shared_snps_p231_Chr1.vcf.gz
IDXDIR=$W/autoidx_p231_snp_Chr1
mkdir -p "$W" "$ROOT/benchmarks/accuracy_vs_competitors/logs"

echo "[$(date)] host=$(hostname) T=$T"

# --- Stage 1: shared SNP panel (bcftools; light) ---
if [ ! -s "$SITES" ]; then
  source ~/miniforge3/etc/profile.d/conda.sh && conda activate kmate
  echo "[$(date)] build shared SNP panel (p231)"
  bash benchmarks/accuracy_vs_competitors/scripts/build_shared_snp_panel.sh p231 Chr1
  conda deactivate || true
else
  echo "[$(date)] reuse shared SNP panel $SITES"
fi
echo "[$(date)] shared SNP records: $(zcat "$SITES" | grep -vc '^#')"
echo "  VCF contig(s): $(zcat "$SITES" | grep -m1 -v '^#' | cut -f1)"

# --- Stage 2: vg autoindex giraffe graph from ref + SNP VCF ---
source ~/miniforge3/etc/profile.d/conda.sh && conda activate vg
REF=$W/TAIR10_Chr1.fa
[ -s "$REF.fai" ] || { echo "[$(date)] extract Chr1 ref"; samtools faidx "$REF_FULL" Chr1 > "$REF"; samtools faidx "$REF"; }

if [ ! -s "$IDXDIR/graph.giraffe.gbz" ]; then
  echo "[$(date)] vg autoindex --workflow giraffe (p231 SNP VCF)"
  mkdir -p "$IDXDIR"
  vg autoindex --workflow giraffe -r "$REF" -v "$SITES" -p "$IDXDIR/graph" -t "$T"
else
  echo "[$(date)] reuse autoindex graph $IDXDIR"
fi
echo "[$(date)] DONE. graph files:"
ls -la "$IDXDIR"/graph* 2>/dev/null | awk '{print $NF, $5}'
