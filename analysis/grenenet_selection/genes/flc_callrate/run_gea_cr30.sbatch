#!/bin/bash
#SBATCH --job-name=gea_cr30
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=savio_lowprio
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --time=2:00:00
#SBATCH --array=0-65%16
#SBATCH --requeue
#SBATCH --output=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/genes/flc_callrate/results/logs/gea_cr30_%A_%a.out
# The production GEA with one change: founder call-rate floor 0.30 (>= 70/231) instead of 0.50 (>= 116/231), which lets in
# the FLC bubble (every record called in 76-77 founders). Same pools, delta p, MAF >= 0.05, LFMM ridge K = 16, raw p.
# Array index i: axis = AXES[i/3], class = CLS[i%3]; 3 classes x 22 axes.
# snp, smallindel: as multiaxis/ma_lfmm_cr50.sbatch. sv: Truvari events, as genes/convergence/event_gea/run_event_lfmm_cr50.sbatch.
# Inputs: build_class_matrices.py --min-call-rate 0.30 and build_event_matrix.py --min-call-rate 0.30 (see submit_cr30.sh).
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
R=/global/home/users/tbellg/miniforge3/envs/lfmm_env/bin/Rscript
PR=analysis/grenenet_selection/r2_gea_nonsnp/phase1_replication
D=analysis/grenenet_selection/genes/flc_callrate/results
CMDIR=$D/class_matrices_cr30_arch3v2
EV=$D/event_gea_cr30_arch3v2
LDIR=$D/lfmm_cr30_arch3v2
mkdir -p "$LDIR"

AXES=(bio1 bio2 bio3 bio4 bio5 bio6 bio7 bio8 bio9 bio10 bio11 bio12 bio13 bio14 bio15 bio16 bio17 bio18 bio19 pc1 pc2 pc3)
CLS=(snp smallindel sv)
i=${SLURM_ARRAY_TASK_ID}
AXIS=${AXES[$(( i / 3 ))]}
C=${CLS[$(( i % 3 ))]}
WORK=$LDIR/work_${C}_${AXIS}; mkdir -p "$WORK"
echo "== host $(hostname) | gea_cr30 $C $AXIS =="

if [ "$C" = sv ]; then
  $PY - "$AXIS" "$WORK" "$EV" "$CMDIR" <<'PYEOF'
import sys, numpy as np, pandas as pd
ax, work, EV, CM = sys.argv[1:]
dp = np.load(f"{EV}/sv_gen9_dp.npy")
pools = pd.read_csv(f"{CM}/gen9.pools.csv")
assert dp.shape[0] == len(pools) and not pools.site.astype(int).isin({33}).any()   # lib.EXCLUDED_SITES
stem = f"{work}/lfmm_sv_gen9"
dp.astype(np.float64).tofile(f"{stem}_Y.f64")
open(f"{stem}_dims.txt", "w").write(f"{dp.shape[0]} {dp.shape[1]}\n")
x = pools[ax].to_numpy(float); z = (x - x.mean()) / x.std(ddof=0)
pd.DataFrame({ax: z}).to_csv(f"{stem}_env.csv", index=False)
print(f"  Y [{dp.shape[0]} x {dp.shape[1]:,}], env z-scored {ax}", flush=True)
PYEOF
else
  $PY -u $PR/build_lfmm_input.py --class "$C" --gen 9 --climate "$AXIS" --cmdir "$CMDIR" --out "$WORK"
fi

$R $PR/multiaxis/run_lfmm_nogif.R "$WORK/lfmm_${C}_gen9" 16 "$LDIR/lfmm_${C}_gen9_${AXIS}_raw.csv" "$LDIR/lfmm_${C}_gen9_${AXIS}_gif.txt"

# join by row position, never on chrom/pos (multiallelic trap)
$PY - "$C" "$AXIS" "$CMDIR" "$EV" "$LDIR" <<'PYEOF'
import sys, pandas as pd
cls, ax, CM, EV, L = sys.argv[1:]
rec = pd.read_csv(f"{EV}/sv_gen9_units.csv" if cls == "sv" else f"{CM}/{cls}_gen9.records.csv")
r = pd.read_csv(f"{L}/lfmm_{cls}_gen9_{ax}_raw.csv")
assert len(r) == len(rec), (len(r), len(rec))
rec[["pval", "B", "z"]] = r[["pval", "B", "z"]].to_numpy()
rec.to_csv(f"{L}/lfmm_{cls}_gen9_{ax}.csv.gz", index=False)
thr = 0.05 / len(rec)
print(f"  {cls} {ax}: {len(rec):,} rows, Bonferroni {thr:.2e}: {int((rec.pval < thr).sum())} hits", flush=True)
PYEOF
rm -rf "$WORK" "$LDIR/lfmm_${C}_gen9_${AXIS}_raw.csv"
echo "== ALLDONE_GEA_CR30 $C $AXIS =="
