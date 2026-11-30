#!/bin/bash
#SBATCH --job-name=vg_construct_p231_sv
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=16
#SBATCH --mem=240G
#SBATCH --time=12:00:00
#SBATCH --output=benchmarks/accuracy_vs_competitors/logs/%x_%j.out
#SBATCH --error=benchmarks/accuracy_vs_competitors/logs/%x_%j.out
set -eo pipefail
# Track B one-time PANEL build for the p231 vg-SV pack-coverage arm.
# The giraffe GBZ strips _alt_ paths, so `vg call -v` sees 0 variants; the settled
# route (score_sv --vg-cov) reads raw `vg pack -d` node coverage at each panel SV's
# bubble nodes, bridged to svidx via `vg paths -a`. All of that lives in ONE node
# space -> build a `vg construct -a` graph (retains _alt_ paths) and index it for
# BOTH mapping (gcsa, via vg map) and pack/paths (xg). Difference from p80: construct
# from the SV-ONLY VCF (59,501 records) not the full panel -- the full 1.8M-record
# Chr1 panel with -a is intractable here, and the SV alt paths are what we need.
# Relocatable: run from repo root.
cd "${SLURM_SUBMIT_DIR:-.}"
T=${SLURM_CPUS_PER_TASK:-16}
source ~/miniforge3/etc/profile.d/conda.sh && conda activate vg
PY=~/miniforge3/envs/basic/bin/python
SC=benchmarks/accuracy_vs_competitors/scripts
W=benchmarks/accuracy_vs_competitors/work
REF=$W/TAIR10_Chr1.fa
SVVCF=$W/panel_sv_p231_Chr1.vcf.gz
PFX=$W/construct_p231_sv           # graph/index prefix (PFX.xg + PFX.gcsa)
NODES=$W/packcov_p231_nodes.txt
JSON=$W/packcov_p231_rec.json
ALTGAF=$W/packcov_p231_altpaths.gaf; ALTFA=$W/packcov_p231_altpaths.fa; CHR1GAF=$W/packcov_p231_chr1ref.gaf
echo "[$(date)] host=$(hostname) T=$T"
for f in "$REF" "$SVVCF"; do [ -s "$f" ] || { echo "MISSING $f"; exit 1; }; done

# 1. construct -a (embed _alt_ paths), restrict to Chr1
if [ ! -s "$PFX.vg" ]; then
  echo "[$(date)] STEP1 vg construct -a ($(zcat "$SVVCF"|grep -vc '^#') SVs)"
  vg construct -a -f -r "$REF" -v "$SVVCF" -R Chr1 -t "$T" > "$PFX.vg"
else echo "[$(date)] reuse $PFX.vg"; fi

# 2. xg index (pack + paths)
[ -s "$PFX.xg" ] || { echo "[$(date)] STEP2 vg index -x"; vg index -x "$PFX.xg" "$PFX.vg" -t "$T"; }

# 3. prune + gcsa (for vg map)
if [ ! -s "$PFX.gcsa" ]; then
  echo "[$(date)] STEP3 vg prune + index -g"
  vg prune -t "$T" "$PFX.vg" > "$PFX.pruned.vg"
  vg index -g "$PFX.gcsa" -k 16 -t "$T" "$PFX.pruned.vg"
  rm -f "$PFX.pruned.vg"
fi

# 4. paths: _alt_ node walks + sequences + Chr1 reference walk.
# READ FROM THE .vg, NOT THE .xg: `vg index -x` drops the _alt_ paths (xg keeps only
# Chr1), but the .vg retains all ~80k _alt_ paths and shares the .xg's node IDs, so
# the walks are valid in the pack node space.
echo "[$(date)] STEP4 vg paths -a (from .vg: xg drops alt paths) + Chr1 ref walk"
[ -s "$ALTGAF" ] || vg paths -x "$PFX.vg" -a -A -t "$T" > "$ALTGAF"
[ -s "$ALTFA" ]  || vg paths -x "$PFX.vg" -a -F > "$ALTFA"
echo Chr1 > "$W/chr1name.txt"
[ -s "$CHR1GAF" ] || vg paths -x "$PFX.vg" -p "$W/chr1name.txt" -A > "$CHR1GAF"
echo "[$(date)]   alt node-walks=$(wc -l <"$ALTGAF")  alt seqs=$(grep -c '^>' "$ALTFA")"

# 5. stage1: map _alt_ -> panel svidx, emit node list + per-svidx node sets
echo "[$(date)] STEP5 stage1 (svidx bridge + node sets)"
$PY "$SC/vg_packcov_stage1_gaf.py" --svlen 50 \
  --alt-gaf "$ALTGAF" --alt-fa "$ALTFA" --chr1-gaf "$CHR1GAF" \
  --panel-sv-vcf "$SVVCF" --out-nodelist "$NODES" --out-json "$JSON"
echo "[$(date)] DONE. nodelist=$NODES ($(wc -l <"$NODES") nodes)  json=$JSON"
