#!/bin/bash
# Submit GPX6-style candidate dossiers (see candidate_dossier.py for what is made and how the
# lead variant is chosen). Light: only writes a run folder and calls sbatch, so it is safe on a
# login node; all Python runs inside the jobs.
#
# Usage:
#   submit_candidate_dossier.sh [options] GENE [GENE ...]      GENE = symbol or AGI
#   submit_candidate_dossier.sh [options] -f genes.txt         one symbol/AGI per line (# = comment)
# Options:
#   --pos P | --store-row R | --axis A | --label L   override the automatic pick (one gene only)
#   --tag T          append T to every raw render name (validation runs)
#   --figdir DIR     figure tree root (default lib.DOSSIER_TOP: genes/top_candidates, one tree for every panel)
#   --auditdir DIR   audit output dir (default convergence/results{VSUF}/audit)
# Panel: KMATE_PANEL of the submitting shell (default arch3v2), written into both job scripts; VSUF = '' for arch3,
# '_arch3v2' for arch3v2 (lib.py). Run folder logs/dossier<VSUF>_<date>/.
#   --partitions P   per-gene array partitions (default savio4_htc,savio3_htc)
#   --qos Q          per-gene array qos (default savio_lowprio, with --requeue)
#   --after JOBS     start only after these jobs succeed (afterok:JOBS, colon-separated ids), e.g. the inputs' builds
#   --dry-run        write the run folder and print the sbatch commands only
#
# Jobs: one sbatch ARRAY (one task per gene, parallel, per-gene outputs only), then ONE serial (Slurm singleton: one at a time
# across runs too)
# job chained with afterany for every step that rewrites a shared table and for the linking.
# Logs: convergence/logs/dossier_<run>/  (gene_<i>.out per task, shared.out, summary.tsv).
set -euo pipefail
C="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
PARTS=savio4_htc,savio3_htc; QOS=savio_lowprio
TAG=""; FIGDIR=""; AUDITDIR=""; OVR=(); GENES_IN=(); DRY=0; AFTER=""
while [ $# -gt 0 ]; do
  case "$1" in
    -f) mapfile -t L < <(sed 's/#.*//' "$2" | tr -s ' \t,' '\n' | sed '/^$/d')
        GENES_IN+=("${L[@]}"); shift 2;;
    --pos|--store-row|--axis|--label) OVR+=("$1" "$2"); shift 2;;
    --tag) TAG=$2; shift 2;;
    --figdir) FIGDIR=$2; shift 2;;
    --auditdir) AUDITDIR=$2; shift 2;;
    --partitions) PARTS=$2; shift 2;;
    --qos) QOS=$2; shift 2;;
    --after) AFTER=$2; shift 2;;
    --dry-run) DRY=1; shift;;
    -h|--help) sed -n 2,28p "$0"; exit 0;;
    *) GENES_IN+=("$1"); shift;;
  esac
done
N=${#GENES_IN[@]}
[ "$N" -gt 0 ] || { echo "no genes given"; exit 1; }
if [ ${#OVR[@]} -gt 0 ] && [ "$N" -ne 1 ]; then echo "--pos/--store-row/--axis/--label need exactly one gene"; exit 1; fi
PANEL=${KMATE_PANEL:-arch3v2}
case "$PANEL" in arch3) VS="";; arch3v2) VS="_arch3v2";; *) echo "KMATE_PANEL must be arch3 or arch3v2"; exit 1;; esac
export KMATE_PANEL=$PANEL
RUN=$C/logs/dossier${VS}_$(date +%Y%m%d_%H%M%S)
mkdir -p "$RUN"
printf '%s\n' "${GENES_IN[@]}" > "$RUN/genes.txt"
Q() { printf '%q ' "$@"; }
GEXTRA="$( { [ ${#OVR[@]} -gt 0 ] && Q "${OVR[@]}"; } || true )--tag $(Q "$TAG")"
[ -n "$AUDITDIR" ] && GEXTRA="$GEXTRA --auditdir $(Q "$AUDITDIR")"
SEXTRA="--tag $(Q "$TAG")"; [ -n "$FIGDIR" ] && SEXTRA="$SEXTRA --figdir $(Q "$FIGDIR")"
cat > "$RUN/gene.sbatch" <<EOF
#!/bin/bash
#SBATCH --job-name=dossier_gene
#SBATCH --account=co_moilab
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=2:00:00
#SBATCH --requeue
export KMATE_PANEL=$PANEL
TOKEN=\$(sed -n "\$((SLURM_ARRAY_TASK_ID + 1))p" $RUN/genes.txt)
echo "task \$SLURM_ARRAY_TASK_ID: \$TOKEN on \$(hostname)"
cd $C && $PY -u candidate_dossier.py gene "\$TOKEN" --run $RUN $GEXTRA
EOF
cat > "$RUN/shared.sbatch" <<EOF
#!/bin/bash
#SBATCH --job-name=dossier_shared
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=8:00:00
#SBATCH --requeue
export KMATE_PANEL=$PANEL
${DOSSIER_OLD_DIR:+export DOSSIER_OLD_DIR=$DOSSIER_OLD_DIR}
export PATH=/global/home/users/tbellg/miniforge3/envs/meme/bin:\$PATH
cd $C && $PY -u candidate_dossier.py shared --run $RUN $SEXTRA
EOF
# Slurm refuses a multi-partition request on this account, so the genes are dealt round-robin
# into one array per partition (task index = line in genes.txt, so the logs stay comparable).
IFS=',' read -ra PL <<< "$PARTS"; K=${#PL[@]}
CMDS=(); IDX=()
for ((j = 0; j < K; j++)); do
  ids=$(seq $j $K $((N - 1)) | paste -sd,)
  [ -n "$ids" ] || continue
  IDX+=("$ids"); CMDS+=("sbatch --parsable ${AFTER:+--dependency=afterok:$AFTER} --array=$ids -p ${PL[$j]} --qos=$QOS -o $RUN/gene_%a.out $RUN/gene.sbatch")
done
if [ $DRY -eq 1 ]; then printf '%s\n' "${CMDS[@]}"; echo "sbatch --dependency=afterany:<arrays> -o $RUN/shared.out $RUN/shared.sbatch"; echo "run folder $RUN"; exit 0; fi
# a full run-down promotes the genes at SUBMIT time (not at the end, where a failed job would leave them behind):
# their catalog folders move candidates/ -> top_candidates/ right now (skipped for a scratch --figdir)
if [ -z "$FIGDIR" ]; then $PY -u candidate_dossier.py promote "${GENES_IN[@]}"; fi
AJ=()
for ((j = 0; j < ${#CMDS[@]}; j++)); do
  id=$(${CMDS[$j]}); AJ+=("$id")
  echo "array  $id  tasks ${IDX[$j]}  ($(echo ${CMDS[$j]} | grep -o -- '-p [^ ]*'), qos $QOS)"
done
DEP=$(IFS=:; echo "${AJ[*]}")
# singleton: shared steps of different runs rewrite the same tables (cis_eqtl_all.csv, expression_test_variants.csv, the
# carrier-test and TFBS tables) read-modify-write, so only one dossier_shared job may run at a time, whatever its run
SJ=$(sbatch --parsable --dependency=afterany:$DEP,singleton -o "$RUN/shared.out" "$RUN/shared.sbatch")
echo "genes ($N): ${GENES_IN[*]}"
echo "shared $SJ  (savio4_htc, moilab_htc4_normal, afterany:$DEP)  log $RUN/shared.out"
echo "per-gene logs $RUN/gene_<i>.out; summary will be $RUN/summary.tsv"
