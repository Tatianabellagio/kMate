#!/bin/bash
#SBATCH --job-name=kpa_unfilt_arch3v2
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=savio_lowprio
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --time=10:00:00
#SBATCH --requeue
#SBATCH --output=/global/scratch/projects/fc_moilab/tbellg/kmate/benchmarks/p231/logs/kpa_unfilt_arch3v2_%j.out
# =============================================================================
# The "all k-mers" panel of the founder-type figure (config key arch3v2_unfilt): the production arch3v2 K_pa
# (panel/arch3v2/build_kmer_pa_arch3v2.sh) without its private / invariant k-mer filter. Same index (in-house
# ours_Chr1), VCF (merged_231_chr1_kpa.vcf.gz), reference and --treat-missing-as-n; only --filter-production is left
# out, so k-mers carried by one founder (and by none or all) stay. The figure's "private k-mers removed" rows use the
# production panel itself (data/kmer_pa_231_arch3v2_filt2inv); the check below asserts that applying the production
# filter (2 <= carriers <= F-1) to this panel gives that panel exactly, so the two rows differ by the filter only.
# Output: data/kmer_pa_arch3v2_unfilt/kmer_pa_Chr1.{kmer_pa,meta}.npz. Env: kmate. Usage: sbatch this script.
# =============================================================================
set -euo pipefail
K=/global/scratch/projects/fc_moilab/tbellg/kmate
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
CHR=Chr1
KMERS=$K/panel/pangenie_index/pang_135_haploid/ours_${CHR}_kmers.tsv.gz
VCF=$K/panel/arch3v2/chr1/merged_231_chr1_kpa.vcf.gz
REF=/global/scratch/users/tbellg/pang/pang_1001gplus/20260209_Exposito-Alonso/chr_only/TAIR10.chr.iupacN.fa
PROD=$K/data/kmer_pa_231_arch3v2_filt2inv/kmer_pa_${CHR}
OUT_DIR=$K/benchmarks/p231/data/kmer_pa_arch3v2_unfilt
for f in $KMERS $VCF $REF $PROD.kmer_pa.npz $PROD.meta.npz; do [ -s $f ] || { echo "ERROR: missing $f"; exit 1; }; done
[ -s $OUT_DIR/kmer_pa_${CHR}.meta.npz ] && { echo "exists, skipping"; exit 0; }
mkdir -p $OUT_DIR
TMP=$OUT_DIR/.tmp_${SLURM_JOB_ID:-$$}; rm -rf $TMP; mkdir -p $TMP; trap 'rm -rf $TMP' EXIT

$PY -u $K/src/build_kmer_pa.py --kmers $KMERS --vcf $VCF --ref $REF --chrom $CHR --out $TMP/kmer_pa_${CHR} --treat-missing-as-n

# the production filter applied to this panel must give the production panel: same founders, k-mers, matrix
$PY - $TMP/kmer_pa_${CHR} $PROD <<'EOF'
import sys, numpy as np, scipy.sparse as sp
sys.path.insert(0, "/global/scratch/projects/fc_moilab/tbellg/kmate/src")
from kmate.filter_kmer_pa_production import production_keep_mask      # the production rule, not restated here
u, p = sys.argv[1:3]
U = sp.load_npz(f"{u}.kmer_pa.npz").tocsc(); P = sp.load_npz(f"{p}.kmer_pa.npz").tocsc()
mu = np.load(f"{u}.meta.npz", allow_pickle=True); mp = np.load(f"{p}.meta.npz", allow_pickle=True)
assert np.array_equal(mu["founders"], mp["founders"]), "founder order differs from the production panel"
F = U.shape[0]; ac = np.asarray(U.sum(0)).ravel()          # as build_kmer_pa.py --filter-production
keep = production_keep_mask(ac, F, 2, 1)
print(f"unfiltered: {U.shape[1]:,} k-mers (carried by 0: {(ac == 0).sum():,}, 1: {(ac == 1).sum():,}, all: {(ac == F).sum():,}); "
      f"filtered: {keep.sum():,}; production: {P.shape[1]:,}")
kk = [k for k in mu.files if mu[k].shape[:1] == (U.shape[1],)]
assert keep.sum() == P.shape[1], "filtered k-mer count differs from production"
for k in kk:
    assert k in mp.files and np.array_equal(mu[k][keep], mp[k]), f"meta '{k}' differs from production after filtering"
assert (U[:, keep] != P).nnz == 0, "matrix differs from production after filtering"
print(f"OK: filter(unfiltered) == production (meta keys checked: {kk})")
EOF
mv $TMP/kmer_pa_${CHR}.kmer_pa.npz $OUT_DIR/; mv $TMP/kmer_pa_${CHR}.meta.npz $OUT_DIR/
echo "[$(date)] DONE"; ls -lh $OUT_DIR
