#!/bin/bash
#SBATCH --job-name=vg_decon_p231_sv
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=06:00:00
#SBATCH --output=benchmarks/accuracy_vs_competitors/logs/%x_%j.out
#SBATCH --error=benchmarks/accuracy_vs_competitors/logs/%x_%j.out
set -eo pipefail
# Track B, option-1 bridge: DECONSTRUCT the p231 SV-only construct graph so the AT
# field (ref traversal = trav0, alt traversals = trav1..) gives ref+alt node sets in
# the pack's node-ID space. Fixes the ~100% "no-anchor" wall of the vg paths bridge:
# ref_nodes/alt_nodes now share the snarl boundary by construction, so the
# boundary-normalized AF (vg_cov_sv.py) has a real ref-support term.
#   1. vg deconstruct -P Chr1 -a -e  (from the .vg -- xg drops _alt_ paths)
#   2. vg_cov_sv.py emit-nodelist    (seq-bridge each SV record -> panel svidx,
#      emit node list for `vg pack -d -N` + per-svidx {ref,alt} node sets JSON)
# Relocatable: run from repo root.
cd "${SLURM_SUBMIT_DIR:-.}"
T=${SLURM_CPUS_PER_TASK:-16}
source ~/miniforge3/etc/profile.d/conda.sh && conda activate vg
PY=~/miniforge3/envs/basic/bin/python
SC=benchmarks/accuracy_vs_competitors/scripts
W=benchmarks/accuracy_vs_competitors/work
VG=$W/construct_p231_sv.vg          # has _alt_ paths; shares .xg node IDs (= pack space)
SVVCF=$W/panel_sv_p231_Chr1.vcf.gz
DECON=$W/packcov_p231_decon_Chr1.vcf.gz
NODES=$W/packcov_p231_decon_nodes.txt
JSON=$W/packcov_p231_decon_rec.json
echo "[$(date)] host=$(hostname) T=$T"
for f in "$VG" "$SVVCF"; do [ -s "$f" ] || { echo "MISSING $f"; exit 1; }; done

# 1. deconstruct -> AT traversals (ref+alt node walks) in the pack node space
if [ ! -s "$DECON" ]; then
  # lowercase -p: _alt_ paths ARE considered as sample traversals (round-trip);
  # -P (uppercase) excludes non-ref paths as samples -> 0 records.
  echo "[$(date)] STEP1 vg deconstruct -p Chr1 -a"
  vg deconstruct -p Chr1 -a -t "$T" "$VG" | bgzip > "$DECON"
  tabix -f -p vcf "$DECON" || true
else echo "[$(date)] reuse $DECON"; fi
NREC=$(zcat "$DECON" | grep -vc '^#' || true)
echo "[$(date)]   deconstruct records=$NREC"
echo "AT populated?"; zcat "$DECON" | grep -v '^#' | head -1 | awk -F'\t' '{print substr($8,1,140)}'

# 2. stage1: seq-bridge to panel svidx, emit node list + {ref,alt} node-set JSON
echo "[$(date)] STEP2 emit-nodelist (svidx bridge via AT)"
$PY "$SC/vg_cov_sv.py" --svlen 50 emit-nodelist \
  --decon-vcf "$DECON" --panel-sv-vcf "$SVVCF" \
  --out-nodelist "$NODES" --out-json "$JSON"
echo "[$(date)] DONE. nodelist=$NODES ($(wc -l <"$NODES") nodes)  json=$JSON"
