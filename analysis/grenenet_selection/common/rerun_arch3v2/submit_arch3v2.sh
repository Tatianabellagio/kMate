#!/bin/bash
# kMate on the GrENE-net cohort with the arch3v2 panel (panel/arch3v2/README.md): the 8 SEEDMIX replicates and the 2,168
# evolved pools, exactly as the arch3 cohort (common/rerun_kfw_hb/README.md: grenenet/run_site_array_perchrom.sh,
# --unit chrom via BLOCK_MODE=global, --kmer-weight uniform, --normalize per_founder; same manifests, 48 GB / 8 CPU /
# 3 h per task, savio_lowprio) except the two panels:
#   K_pa data/kmer_pa_231_arch3v2_filt2inv/kmer_pa      V_pa panel/arch3v2/<chr>/var_pa_231_arch3v2_<chr>.*
# Outputs (= lib.OUT / lib.SEEDMIX with KMATE_PANEL=arch3v2): ./seedmix/ and ./evolved/, per sample <s>_ChrN.tsv,
# <s>_ChrN.h_per_chrom.npz and <s>.tsv. The runner skips samples whose <s>.tsv exists, so rerunning this resubmits only
# what is missing. Usage (from the project root): bash analysis/grenenet_selection/common/rerun_arch3v2/submit_arch3v2.sh
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate
BASE=analysis/grenenet_selection/common/rerun_arch3v2
RUNNER=grenenet/run_site_array_perchrom.sh
mkdir -p logs/kmate_arch3v2
PANELS="KMER_PA_PREFIX=data/kmer_pa_231_arch3v2_filt2inv/kmer_pa,VAR_PA_DIR=panel/arch3v2,VAR_PA_TAG=var_pa_231_arch3v2"
RECIPE="BLOCK_MODE=global,KMER_WEIGHT=uniform,NORMALIZE=per_founder"
COMMON="--mem=48G --cpus-per-task=8 --time=3:00:00 --partition=savio4_htc --account=co_moilab --qos=savio_lowprio --job-name=kmate_arch3v2"
for c in 1 2 3 4 5; do
    [ -s data/kmer_pa_231_arch3v2_filt2inv/kmer_pa_Chr$c.kmer_pa.npz ] && [ -s panel/arch3v2/chr$c/var_pa_231_arch3v2_chr$c.meta.npz ] \
        || { echo "ERROR: arch3v2 panel files for Chr$c missing"; exit 1; }
done
submit () {   # $1 manifest, $2 out dir, $3 tag
    local n=$(( $(wc -l < $1) - 1 )) off=0 N
    while [ $off -lt $n ]; do
        N=$(( n - off )); [ $N -gt 1000 ] && N=1000
        sbatch --parsable $COMMON --array=1-${N}%120 --output=logs/kmate_arch3v2/${3}_o${off}_%A_%a.log \
            --export=ALL,MANIFEST=$1,OUT_DIR=$2,OFFSET=$off,$RECIPE,$PANELS $RUNNER
        off=$(( off + 1000 ))
    done
}
echo "seedmix:"; submit data/seedmix_manifest_arch3.tsv $BASE/seedmix sm
echo "evolved:"; submit data/sample_manifest_usesample.tsv $BASE/evolved evo
