#!/bin/bash
# Mask the burden model's 12,981 passing insertion sequences with three TE libraries and compare what
# each leaves UNMASKED. That fraction is the number that decides whether a pan-TE library is worth
# building: a Col-0-derived library cannot see families absent from Col-0, which is exactly where the
# cold-origin insertion excess could be hiding.
#   tair10fam   320 families from the TAIR10 transposable_element records (what we have been using)
#   repbase     1,136 curated A. thaliana consensus sequences, RepBase 31.09 (release 2026-09-28)
#   combined    both, so RepeatMasker takes the better hit per sequence
#
# Runs RepeatMasker INSIDE the GraffiTE container: the local novelseq install has a 68-byte Dfam.h5 stub
# and cannot build its general-library cache. Three further gotchas, all encoded below:
#   -no_is          the bacterial insertion-sequence screen fails in this container
#   --home on scratch   RepeatMasker writes a blast cache to $HOME, and the home filesystem's locking
#                       makes makeblastdb fail inside apptainer
#   -nolow -norna   keeps simple repeats and RNA out of the coverage number, which is about TE content
#SBATCH --job-name=rm_libs
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=16 --mem=32G
#SBATCH --time=20:00:00
#SBATCH --array=0-2
#SBATCH --output=logs/rm_libs_%A_%a.out
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
T=/global/scratch/projects/fc_moilab/tbellg/kmate/telib
case $SLURM_ARRAY_TASK_ID in
  0) LIB=/global/scratch/projects/fc_moilab/tbellg/kmate/tmp_annot/rmlib/tair10_te_fam.lib; TAG=tair10fam ;;
  1) LIB=$T/repbase_athrep.rm.lib;             TAG=repbase ;;
  2) LIB=$T/combined_tair10_repbase.rm.lib;    TAG=combined ;;
esac
D=results/sv_adaptive/rm_cargo/$TAG
mkdir -p "$D" "$T/rmhome_$TAG"
# the query FASTA is identical across arms; build once, reuse
if [ ! -s results/sv_adaptive/rm_cargo/query.fa ]; then
  TE_LIB=$LIB RM_TAG=_build_only /global/home/users/tbellg/miniforge3/envs/basic/bin/python - <<'PY'
import pandas as pd, os
OUT="results/sv_adaptive"
cat=pd.read_csv(f"{OUT}/sv_event_catalog.csv")
keys=set(cat[(cat.passes==True)&(cat.kind=="ins")].key)
os.makedirs(f"{OUT}/rm_cargo",exist_ok=True)
n=0; keep=False
with open(f"{OUT}/rm_cargo/query.fa","w") as o:
    for ch in [f"Chr{i}" for i in range(1,6)]:
        for line in open(f"{OUT}/seq/insertions_{ch}.fa"):
            if line[0]==">":
                keep=line[1:].strip() in keys; n+=keep
            if keep: o.write(line)
print(f"query.fa: {n:,} sequences")
PY
fi
cp -n results/sv_adaptive/rm_cargo/query.fa "$D/query.fa"
apptainer exec -B /global/scratch:/global/scratch --home "$T/rmhome_$TAG:/home/rmuser" \
  "$T/graffite.sif" /opt/RepeatMasker/RepeatMasker \
  -pa 4 -lib "$LIB" -nolow -norna -no_is -gff -dir "$PWD/$D" "$PWD/$D/query.fa"
echo "[$(date)] $TAG done"
