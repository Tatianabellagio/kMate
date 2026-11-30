#!/bin/bash
#SBATCH --job-name=kmer_pa_arch3v2
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=savio_lowprio
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=10:00:00
#SBATCH --array=1-5
#SBATCH --requeue
#SBATCH --output=/global/scratch/projects/fc_moilab/tbellg/kmate/panel/arch3v2/logs/kmer_pa_%A_%a.out
#
# arch3v2 K_pa (founder x k-mer), one array task per chromosome. Submit only after build_arch3v2.sh finished for the
# chromosome (it refuses to start otherwise): sbatch --dependency=afterok:<build job> build_kmer_pa_arch3v2.sh
#
# Input VCF (written here, chr{N}/merged_231_chr{N}_kpa.vcf.gz): both arch3v2 sides merged and fill-tagged, gap mask
# applied, no record dropped (arch3's A4 had an AN=0 filter that dropped nothing; here the only AN=0 records are ones the
# gap mask created, and dropping them would give the gap founders REF k-mers back). NOT the final panel VCF: build_kmer_pa.py rebuilds each founder's
# haplotype from the records it is given and writes REF wherever no record is, so records the final panel drops (N
# alleles, monomorphic) must stay here: an N allele or a missing genotype then gives N (no k-mers, no evidence) instead
# of REF k-mers the founder may not carry. arch3's K_pa was likewise built before its monomorphic filter.
# build_kmer_pa.py as for arch3 (scripts/build_kmer_pa_arch3.sh): in-house index ours_Chr{N}, TAIR10.chr.iupacN.fa,
# --treat-missing-as-n, production filter filt2inv; it no longer reads the literal "nan" of k-mer-less bubbles as a
# k-mer (those columns were always dropped by the filter, so this changes no filtered output). Env: kmate.
#
# VARIANT (env; default empty = arch3v2 as built): VARIANT=adj10 builds the variant-B K_pa for evaluation, from a long-read
# side where the gap founder's carrier calls within 10 bp of its own assembly-gap atom are also missing
# (mask_gap_alleles.py --adjacent-bp 10; built here if absent). Every variant-B file carries "_adj10" in its name, and
# the output goes to data/kmer_pa_231_arch3v2_adj10_filt2inv/: A and B never share a file.
#   sbatch --export=ALL,VARIANT=adj10 panel/arch3v2/build_kmer_pa_arch3v2.sh
set -euo pipefail
VARIANT=${VARIANT:-}
[[ -z "$VARIANT" || "$VARIANT" =~ ^adj[1-9][0-9]*$ ]] || { echo "ERROR: VARIANT must be empty or adjN, N a positive integer (got '$VARIANT')"; exit 1; }
SUF=${VARIANT:+_$VARIANT}
K=/global/scratch/projects/fc_moilab/tbellg/kmate
E=/global/home/users/tbellg/miniforge3/envs/kmate/bin
BCF=$E/bcftools; TABIX=$E/tabix; PY=$E/python
N=${SLURM_ARRAY_TASK_ID:?}; CHR=Chr${N}; c=chr${N}
D=$K/panel/arch3v2/$c
KMERS=$K/panel/pangenie_index/pang_135_haploid/ours_${CHR}_kmers.tsv.gz
REF=/global/scratch/users/tbellg/pang/pang_1001gplus/20260209_Exposito-Alonso/chr_only/TAIR10.chr.iupacN.fa
LR=$D/cactus_78_${c}_haploid_gapmasked.vcf.gz; SR=$D/pg_153_${c}_haploid.vcf.gz
OUT_DIR=$K/data/kmer_pa_231_arch3v2${SUF}_filt2inv
OUT_PREFIX=$OUT_DIR/kmer_pa_${CHR}
# the panel build must have finished for this chromosome (var_pa meta is its last product; both sides indexed)
for f in $KMERS $REF $LR.tbi $SR.tbi $D/var_pa_231_arch3v2_${c}.meta.npz; do [ -s $f ] || { echo "ERROR: missing $f"; exit 1; }; done
grep -q "arch3v2 $c DONE" $K/panel/arch3v2/logs/build_*.out 2>/dev/null || { echo "ERROR: no finished build log for $c"; exit 1; }
if [ -s ${OUT_PREFIX}.kmer_pa.npz ] && [ -s ${OUT_PREFIX}.meta.npz ]; then echo "$CHR exists (both files), skipping"; exit 0; fi
mkdir -p $OUT_DIR

if [ -n "$VARIANT" ]; then                       # variant B long-read side, built atomically if absent
    LRB=$D/cactus_78_${c}_haploid_gapmasked${SUF}.vcf.gz
    if [ ! -s $LRB.tbi ]; then
        OLD=$K/panel/arch3/$c
        $PY $K/panel/arch3v2/mask_gap_alleles.py --annotated $OLD/cactus_78_${c}_annotated.vcf --haploid $OLD/cactus_78_${c}_haploid.vcf.gz \
            --out $LRB.tmp.vcf --log $D/gapmask${SUF}_per_founder.tsv --adjacent-bp ${VARIANT#adj} \
            --catalogue $OLD/${c}_135_annotated_biallelic.sorted.vcf.gz 2> $D/gapmask${SUF}.log
        cat $D/gapmask${SUF}.log
        $E/bgzip -f $LRB.tmp.vcf; mv $LRB.tmp.vcf.gz $LRB; $TABIX -f -p vcf $LRB
    fi
    LR=$LRB
fi

KPA=$D/merged_231_${c}_kpa${SUF}.vcf.gz
echo "[$(date)] $CHR K_pa input VCF"
$BCF merge --merge none $LR $SR --threads 4 -Ou \
  | $BCF annotate -x INFO/F_MISSING -Ou | $BCF +fill-tags - -Oz -o $KPA.tmp.vcf.gz -- -t AC,AN,F_MISSING
mv $KPA.tmp.vcf.gz $KPA; $TABIX -f -p vcf $KPA
echo "  $($BCF index -n $KPA) records, $($BCF view -H -i 'INFO/AN=0' $KPA | wc -l) of them all-missing after the gap mask (final panel: $($BCF index -n $D/merged_231_${c}_final.vcf.gz))"

echo "[$(date)] $CHR K_pa${SUF}  long-read side=$LR  VCF=$KPA"
TMP=$OUT_DIR/.tmp_${CHR}_${SLURM_ARRAY_JOB_ID:-$$}; rm -rf $TMP; mkdir -p $TMP; trap 'rm -rf $TMP' EXIT
$PY -u $K/src/build_kmer_pa.py --kmers $KMERS --vcf $KPA --ref $REF --chrom $CHR --out $TMP/kmer_pa_${CHR} \
    --treat-missing-as-n --filter-production --min-ac 2 --invariant-margin 1
# sanity: a VCF that could not be read makes build_kmer_pa.py skip every bubble silently -> refuse a near-empty matrix
$PY - $TMP/kmer_pa_${CHR} $K/data/kmer_pa_231_arch3_filt2inv/kmer_pa_${CHR} <<'EOF'
import sys, numpy as np, scipy.sparse as sp
new, old = (sp.load_npz(f"{p}.kmer_pa.npz") for p in sys.argv[1:3])
mn, mo = (np.load(f"{p}.meta.npz", allow_pickle=True) for p in sys.argv[1:3])
assert np.array_equal(mn["founders"], mo["founders"]), "founder order differs from arch3 K_pa"
r = new.shape[1] / old.shape[1]
print(f"  k-mers kept: arch3v2 {new.shape[1]:,} vs arch3 {old.shape[1]:,} ({r:.3f}); nnz {new.nnz:,} vs {old.nnz:,}")
assert 0.9 < r < 1.1, "k-mer count far from arch3's: refusing (unreadable VCF or wrong input?)"
EOF
mv $TMP/kmer_pa_${CHR}.meta.npz ${OUT_PREFIX}.meta.npz; mv $TMP/kmer_pa_${CHR}.kmer_pa.npz ${OUT_PREFIX}.kmer_pa.npz
echo "[$(date)] $CHR DONE"; ls -lh ${OUT_PREFIX}.kmer_pa.npz ${OUT_PREFIX}.meta.npz
