#!/bin/bash
#SBATCH --job-name=vgsv_p231
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=benchmarks/accuracy_vs_competitors/logs/vgsv_%x_%j.out
#SBATCH --error=benchmarks/accuracy_vs_competitors/logs/vgsv_%x_%j.out
set -eo pipefail
# p231 vg-SV allele-frequency arm: graph-native SV genotyping. Uses the SV-bubble
# graph (build_giraffe_graph_p231_sv.sbatch) and genotypes the KNOWN panel SVs with
# `vg call -v panel_sv_p231.vcf` -> one record per panel SV -> exact svidx join to
# kMate-SV + truth_sv (score_sv.py). Recipe: vg pack -e (NO -Q; -Q caused ~1.7x
# underestimate in the p80 SV work), then vg call -v. Node-local index staging
# (the Lustre-contention fix). Relocatable (run from repo root).
# Usage: sbatch run_vg_sv_p231.sbatch <POOL>
cd "${SLURM_SUBMIT_DIR:-.}"
POOL=${1:?pool}; T=${SLURM_CPUS_PER_TASK:-8}
source ~/miniforge3/etc/profile.d/conda.sh && conda activate vg
W=benchmarks/accuracy_vs_competitors/work
IDXDIR=$W/autoidx_p231_sv_Chr1
SVVCF=$W/panel_sv_p231_Chr1.vcf.gz
R1=benchmarks/p231/sims/$POOL/reads/r1.fq
R2=benchmarks/p231/sims/$POOL/reads/r2.fq
OUT=benchmarks/accuracy_vs_competitors/results/vgsv_${POOL}_calls.vcf
VGT=benchmarks/accuracy_vs_competitors/results/vgsv_${POOL}_time.txt
echo "[$(date)] POOL=$POOL host=$(hostname) T=$T"
for f in "$IDXDIR/graph.giraffe.gbz" "$SVVCF" "$R1" "$R2"; do
  [ -s "$f" ] || { echo "MISSING $f"; exit 1; }
done

# 1. stage SV index node-local (Lustre mmap-contention fix)
STAGE=${TMPDIR:-/tmp}/vgsv.$$; mkdir -p "$STAGE"; trap 'rm -rf "$STAGE"' EXIT
GBZ=$IDXDIR/graph.giraffe.gbz; DIST=$IDXDIR/graph.dist
MIN=$(ls "$IDXDIR"/graph*.min 2>/dev/null | head -1)
ZIP=$(ls "$IDXDIR"/graph*.zipcodes 2>/dev/null | head -1 || true)
echo "[$(date)] staging SV index -> $STAGE"
cp "$GBZ" "$DIST" "$MIN" ${ZIP:+"$ZIP"} "$STAGE/"
LGBZ=$STAGE/$(basename "$GBZ"); LDIST=$STAGE/$(basename "$DIST"); LMIN=$STAGE/$(basename "$MIN")
LZIP=""; [ -n "$ZIP" ] && LZIP="-z $STAGE/$(basename "$ZIP")"
GAM=$STAGE/${POOL}.gam; PACK=$STAGE/${POOL}.pack

# 2. giraffe -> GAM (rescue-off, timed: mapping is the cost)
echo "[$(date)] vg giraffe -> GAM"
/usr/bin/time -v -o "$VGT" \
  vg giraffe -Z "$LGBZ" -d "$LDIST" -m "$LMIN" $LZIP --rescue-attempts 0 \
    -f "$R1" -f "$R2" -t "$T" -p > "$GAM"

# 3. pack -e (NO -Q)
echo "[$(date)] vg pack -e (no -Q)"
vg pack -x "$LGBZ" -g "$GAM" -o "$PACK" -e -t "$T"

# 4. call -v panel SVs (genotype-given-variants -> one record per panel SV)
echo "[$(date)] vg call -v panel_sv"
vg call "$LGBZ" -k "$PACK" -v "$SVVCF" -t "$T" > "$OUT"
echo "[$(date)] DONE: $(grep -vc '^#' "$OUT") call records -> $OUT"
