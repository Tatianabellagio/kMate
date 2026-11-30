#!/bin/bash
# Score the p231 vg-vs-kMate SNP-AF comparison, seed 42, N in {2,5,20,50,150,231}
# at cov 10x + 50x, via score_snp_fair.py (allele-aware, shared-panel join, fair
# info>=0.9 basis where MAR==physical). Two tools: kMate (--unit chrom production)
# and vg giraffe (founder-naive coverage AF). Appends a tidy per-(pool,tool) TSV.
#
# Inputs (all confirmed present):
#   panel : work/shared_snps_p231_Chr1.vcf.gz          (1.46M biallelic SNP sites)
#   truth : p231/sims/<pool>/recomb_truth_raw.tsv.gz   (truth_af + info; matches raw kMate)
#   kMate : p231/results/kmate_chrom_poolsize_depth/n<N>_cov<C>_s42/p231_chrom_psd_n<N>_cov<C>_s42.tsv
#   vg    : accuracy_vs_competitors/results/vg_<pool>_snp_frequency.txt
# Relative paths only (repo relocated); run from repo root.
set -eo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/../../.."   # -> repo root
source ~/miniforge3/etc/profile.d/conda.sh && conda activate kmate

SEEDS=(${SEEDS:-42 43 44 45 46})
W=benchmarks/accuracy_vs_competitors/work
RES=benchmarks/accuracy_vs_competitors/results
KDIR=benchmarks/p231/results/kmate_chrom_poolsize_depth
PANEL=$W/shared_snps_p231_Chr1.vcf.gz
SCORER=benchmarks/accuracy_vs_competitors/scripts/score_snp_fair.py
OUT=$RES/vg_vs_kmate_p231_5seed.tsv
rm -f "$OUT"

miss=0
for SEED in "${SEEDS[@]}"; do for cov in 10 50; do for n in 2 5 20 50 150 231; do
  pool="cov${cov}_n${n}_g0_s${SEED}_hotspots_p231_chr1"
  truth="benchmarks/p231/sims/$pool/recomb_truth_raw.tsv.gz"
  kmate="$KDIR/n${n}_cov${cov}_s${SEED}/p231_chrom_psd_n${n}_cov${cov}_s${SEED}.tsv"
  vg="$RES/vg_${pool}_snp_frequency.txt"
  for f in "$PANEL" "$truth" "$kmate" "$vg"; do
    [ -s "$f" ] || { echo "SKIP $pool (missing $(basename "$f"))"; miss=$((miss+1)); continue 2; }
  done
  echo "== scoring $pool =="
  python "$SCORER" --pool "$pool" --panel "$PANEL" --truth "$truth" \
      --kmate "$kmate" --vg "$vg" --info-min 0.9 --out "$OUT"
done; done; done

echo
echo "== per-pool rows -> $OUT (missing inputs: $miss) =="
