#!/bin/bash
#SBATCH --job-name=vgpcgam_p231
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=benchmarks/accuracy_vs_competitors/logs/vgpcg_%x_%j.out
#SBATCH --error=benchmarks/accuracy_vs_competitors/logs/vgpcg_%x_%j.out
set -eo pipefail
# Per-pool p231 vg-SV pack-coverage AF, GAM-tally variant. Same estimator as
# run_vg_packcov_p231.sbatch but node coverage comes from tallying the GAM directly
# (O(reads)) instead of `vg pack -d -N` (which does a pathological ~2.5h O(graph)
# scan of the 5M-node construct pack regardless of the -N node count).
#   1. vg map -d PFX                          -> GAM (same node space as the bridge)
#   2. vg view -aj GAM | tally_node_cov_from_gam.py (aligned bases/node / node len)
#   3. vg_cov_sv.py compute-af                -> (svidx, est) for score_sv --vg-cov
# Node-local staging of xg+gcsa (Lustre mmap-contention fix). Relocatable.
# Usage: sbatch run_vg_packcov_p231_gam.sbatch <POOL>
cd "${SLURM_SUBMIT_DIR:-.}"
POOL=${1:?pool}; T=${SLURM_CPUS_PER_TASK:-8}
source ~/miniforge3/etc/profile.d/conda.sh && conda activate vg
PY=~/miniforge3/envs/basic/bin/python
SC=benchmarks/accuracy_vs_competitors/scripts
W=benchmarks/accuracy_vs_competitors/work
PFX=$W/construct_p231_sv
NODES=$W/packcov_p231_paired_cap10_nodes.txt
JSON=$W/packcov_p231_paired_cap10_rec.json
LENS=$W/node_lens_cap10.tsv
R1=benchmarks/p231/sims/$POOL/reads/r1.fq
R2=benchmarks/p231/sims/$POOL/reads/r2.fq
OUT=benchmarks/accuracy_vs_competitors/results/vgpackcov_${POOL}_sv.tsv
VGT=benchmarks/accuracy_vs_competitors/results/vgpackcov_${POOL}_time.txt
echo "[$(date)] POOL=$POOL host=$(hostname) T=$T"
for f in "$PFX.xg" "$PFX.gcsa" "$NODES" "$JSON" "$LENS" "$R1" "$R2"; do
  [ -s "$f" ] || { echo "MISSING $f"; exit 1; }
done

STAGE=${TMPDIR:-/tmp}/vgpcg.$$; mkdir -p "$STAGE"; trap 'rm -rf "$STAGE"' EXIT
cp "$PFX.xg" "$PFX.gcsa" "$PFX.gcsa.lcp" "$STAGE/" 2>/dev/null || cp "$PFX.xg" "$PFX.gcsa" "$STAGE/"
LPFX=$STAGE/$(basename "$PFX")
GAM=$STAGE/${POOL}.gam; TAB=$STAGE/${POOL}_nodecov.tsv

echo "[$(date)] STEP1 vg map (timed)"
/usr/bin/time -v -o "$VGT" \
  vg map -d "$LPFX" -f "$R1" -f "$R2" -t "$T" > "$GAM"
echo "[$(date)] STEP2 vg view -aj | tally node coverage ($(wc -l <"$NODES") target nodes)"
vg view -aj "$GAM" | $PY "$SC/tally_node_cov_from_gam.py" \
  --nodes "$NODES" --node-lens "$LENS" --out "$TAB"
echo "[$(date)] STEP3 compute-af"
$PY "$SC/vg_cov_sv.py" --svlen 50 compute-af --pack-table "$TAB" --in-json "$JSON" --out-tsv "$OUT"
echo "[$(date)] DONE -> $OUT ($(wc -l <"$OUT") lines)"
