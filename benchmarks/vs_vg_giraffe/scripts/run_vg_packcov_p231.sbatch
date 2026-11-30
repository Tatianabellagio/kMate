#!/bin/bash
#SBATCH --job-name=vgpackcov_p231
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=10:00:00
#SBATCH --output=benchmarks/accuracy_vs_competitors/logs/vgpc_%x_%j.out
#SBATCH --error=benchmarks/accuracy_vs_competitors/logs/vgpc_%x_%j.out
set -eo pipefail
# Per-pool p231 vg-SV pack-coverage AF. Requires the one-time panel build
# (build_vg_construct_a_p231_sv.sbatch): PFX.xg + PFX.gcsa (map target, same node
# space as the pack), packcov_p231_nodes.txt + packcov_p231_rec.json (svidx bridge).
#   1. vg map -d PFX  (node-space-consistent with the pack; giraffe can't, it strips
#      alt paths + uses a different node space) -> GAM
#   2. vg pack (raw, NO -Q; vg#4443: -Q/filter corrupts AD) -> .pack
#   3. vg pack -d -N nodelist -> per-node coverage table
#   4. vg_cov_sv.py compute-af -> (svidx, est) for score_sv --vg-cov
# Node-local staging of xg+gcsa (Lustre mmap-contention fix). Relocatable.
# Usage: sbatch run_vg_packcov_p231.sbatch <POOL>
cd "${SLURM_SUBMIT_DIR:-.}"
POOL=${1:?pool}; T=${SLURM_CPUS_PER_TASK:-8}
source ~/miniforge3/etc/profile.d/conda.sh && conda activate vg
PY=~/miniforge3/envs/basic/bin/python
SC=benchmarks/accuracy_vs_competitors/scripts
W=benchmarks/accuracy_vs_competitors/work
PFX=$W/construct_p231_sv
NODES=$W/packcov_p231_paired_cap10_nodes.txt   # paired _0/_1 bridge, <=10 nodes/allele
JSON=$W/packcov_p231_paired_cap10_rec.json      # (14.5x smaller node list -> fast pack -d)
R1=benchmarks/p231/sims/$POOL/reads/r1.fq
R2=benchmarks/p231/sims/$POOL/reads/r2.fq
OUT=benchmarks/accuracy_vs_competitors/results/vgpackcov_${POOL}_sv.tsv
VGT=benchmarks/accuracy_vs_competitors/results/vgpackcov_${POOL}_time.txt
echo "[$(date)] POOL=$POOL host=$(hostname) T=$T"
for f in "$PFX.xg" "$PFX.gcsa" "$NODES" "$JSON" "$R1" "$R2"; do
  [ -s "$f" ] || { echo "MISSING $f"; exit 1; }
done

# stage indexes node-local (map reads xg+gcsa off local disk)
STAGE=${TMPDIR:-/tmp}/vgpc.$$; mkdir -p "$STAGE"; trap 'rm -rf "$STAGE"' EXIT
cp "$PFX.xg" "$PFX.gcsa" "$PFX.gcsa.lcp" "$STAGE/" 2>/dev/null || cp "$PFX.xg" "$PFX.gcsa" "$STAGE/"
LPFX=$STAGE/$(basename "$PFX")
GAM=$STAGE/${POOL}.gam; PACK=$STAGE/${POOL}.pack; TAB=$STAGE/${POOL}_packtab.tsv

echo "[$(date)] STEP1 vg map (timed)"
/usr/bin/time -v -o "$VGT" \
  vg map -d "$LPFX" -f "$R1" -f "$R2" -t "$T" > "$GAM"
echo "[$(date)] STEP2 vg pack (raw, no -Q)"
vg pack -x "$LPFX.xg" -g "$GAM" -o "$PACK" -t "$T"
echo "[$(date)] STEP3 vg pack -d -N ($(wc -l <"$NODES") nodes)"
vg pack -d -x "$LPFX.xg" -i "$PACK" -N "$NODES" -t "$T" > "$TAB"
echo "[$(date)] STEP4 compute-af"
$PY "$SC/vg_cov_sv.py" --svlen 50 compute-af --pack-table "$TAB" --in-json "$JSON" --out-tsv "$OUT"
echo "[$(date)] DONE -> $OUT ($(wc -l <"$OUT") lines)"
