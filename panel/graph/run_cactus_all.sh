#!/bin/bash
# ---------------------------------------------------------------------------------------------------------------------
# PROVENANCE (added 2026-10-23; everything below this block is the script byte-for-byte as it was run)
#   This is the script that built the production graph pang_135 (outName pang_1001gplus_all).
#   Original: /global/scratch/users/tbellg/pang/pang_1001gplus/pang_all/run_cactus_all.sh (mtime 2026-04-27 16:08)
#   Ran on the Carnegie BSE cluster (host bse-2021-001.bsehpc.carnegiescience.edu, partition bse) as SLURM job 56180,
#   2026-04-27 16:08 -> 2026-05-01 00:46 (-0700), 290,250 s, "Success: True". Paths /home/tbellagio/scratch/pang =
#   Carnegie copy of /global/scratch/users/tbellg/pang. Env: conda env `pang` = Cactus v3.1.0 binary release
#   (Cactus commit 16fae1c8631f806f5b705ad00ac8cfeb6c6e2e34, Toil 9.1.2-355b72ba); see versions.tsv.
#   Evidence: logs/pang_1001gplus_all.log line 4 ("Cactus Command: ... cactus-pangenome jobstore seqfile.txt --outDir
#   output --outName pang_1001gplus_all --reference TAIR10 --haplo --vcf --gfa --gbz --giraffe --mgCores 16 --mapCores 16
#   --consCores 32 --indexCores 32 --workDir .../toil_work/pang_1001gplus_all --maxDisk 500G"), identical to the call
#   below; seqfile.txt here is md5-identical to the one in pang_all/ (f47970568166b786b53126eb7cb48f2d).
#   The comment "Same parameters as run_cactus_1001gplus_nocap.sh" refers to the pang_nocap 82-assembly test run (archived).
# ---------------------------------------------------------------------------------------------------------------------
#SBATCH --job-name=cactus_all
#SBATCH --partition=bse
#SBATCH --nodes=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=256G
#SBATCH --time=7-00:00:00
#SBATCH --output=/home/tbellagio/scratch/pang/pang_1001gplus/pang_all/logs/cactus_%j.out
#SBATCH --error=/home/tbellagio/scratch/pang/pang_1001gplus/pang_all/logs/cactus_%j.err

# Rebuild of the cactus pangenome WITHOUT --maxLen cap, using ALL available
# long-read assemblies: the existing 82 from the 1001G+ collab plus 53 net-new
# from pang_69 (excluding 19 duplicates already in the 82).
# Total: TAIR10 + 82 + 53 = 136 samples in seqfile.

set -euo pipefail
export PYTHONPATH=${PYTHONPATH:-}
export LD_LIBRARY_PATH=${LD_LIBRARY_PATH:-}
export LIBRARY_PATH=${LIBRARY_PATH:-}
export CPATH=${CPATH:-}

source "$(mamba info --base)/etc/profile.d/conda.sh" && conda activate pang

PANG_DIR=/home/tbellagio/scratch/pang/pang_1001gplus/pang_all
mkdir -p "${PANG_DIR}/logs"
OUTNAME=pang_1001gplus_all

cd "${PANG_DIR}"

export TMPDIR=/home/tbellagio/scratch/pang/tmp/${OUTNAME}
WORKDIR=/home/tbellagio/scratch/pang/toil_work/${OUTNAME}
mkdir -p "${TMPDIR}" "${WORKDIR}"

rm -rf jobstore  # fresh run

# Same parameters as run_cactus_1001gplus_nocap.sh; NO --maxLen flag
cactus-pangenome \
    jobstore \
    seqfile.txt \
    --outDir output \
    --outName "${OUTNAME}" \
    --reference TAIR10 \
    --haplo --vcf --gfa --gbz --giraffe \
    --mgCores 16 --mapCores 16 --consCores 32 --indexCores 32 \
    --workDir "${WORKDIR}" \
    --maxDisk 500G \
    2>&1 | tee "${PANG_DIR}/logs/${OUTNAME}.log"
