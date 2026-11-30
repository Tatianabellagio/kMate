#!/bin/bash
# ---------------------------------------------------------------------------------------------------------------------
# PROVENANCE (added 2026-10-23; the rest is the script as it was run, on the Carnegie cluster, 2026-03-17)
#   Original: /global/scratch/users/tbellg/pang/pang_1001gplus/setup_pang_1001gplus.sh
#   Used for pang_135 ONLY for step 1: it made 20260209_Exposito-Alonso/chr_only/TAIR10.chr.fa (TAIR10 Chr1-Chr5 from
#   ref_gen/TAIR10.nuclear.Chr.fa), the reference genome in seqfile.txt. Steps 3-4 wrote the seqfile and sbatch of the
#   off-path 82-assembly graph pang_82 (pang_1001gplus/pang, --maxLen 10000), which is NOT the production graph.
#   It does not extract the 82 assemblies' chromosomes: see chr_only_82.sh.
# ---------------------------------------------------------------------------------------------------------------------
# =============================================================================
# setup_pang_1001gplus.sh
# Purpose: Prepare and launch cactus-pangenome for 82 A. thaliana accessions
#          from the 1001 Genomes+ / panNLR-HiFi project.
#          Inputs: primary-chromosome FASTAs (Chr1-Chr5) in chr_only/
#          Reference: TAIR10 (Col-0), Chr1-Chr5 only
# =============================================================================
set -euo pipefail

BASE=/home/tbellagio/scratch/pang/pang_1001gplus
CHR_ONLY=${BASE}/20260209_Exposito-Alonso/chr_only
PANG_DIR=${BASE}/pang
REF_SRC=/home/tbellagio/scratch/pang/ref_gen/TAIR10.nuclear.Chr.fa

mkdir -p "${PANG_DIR}/logs"

# =============================================================================
# 1. Prepare TAIR10 reference (extract Chr1-Chr5 to match assembly naming)
# =============================================================================
TAIR10_CHR=${CHR_ONLY}/TAIR10.chr.fa

if [[ ! -s "${TAIR10_CHR}" ]]; then
    echo "[1] Extracting TAIR10 Chr1-Chr5..."
    samtools faidx "${REF_SRC}" Chr1 Chr2 Chr3 Chr4 Chr5 > "${TAIR10_CHR}"
    samtools faidx "${TAIR10_CHR}"
    echo "[1] Done: ${TAIR10_CHR}"
else
    echo "[1] TAIR10 already extracted: ${TAIR10_CHR}"
fi

# =============================================================================
# 2. Verify chromosome naming consistency across all assemblies
#    Cactus chromosome-by-chromosome mode requires Chr1-Chr5 in every sample
# =============================================================================
echo ""
echo "[2] Checking chromosome naming in all assemblies..."
MISSING=0
for fai in "${CHR_ONLY}"/*.chr.fa.fai; do
    acc=$(basename "${fai}" .chr.fa.fai)
    for chr in Chr1 Chr2 Chr3 Chr4 Chr5; do
        if ! grep -qP "^${chr}\t" "${fai}"; then
            echo "  WARNING: ${acc} missing ${chr}"
            MISSING=$((MISSING + 1))
        fi
    done
done

if [[ ${MISSING} -eq 0 ]]; then
    echo "[2] All assemblies have Chr1-Chr5. OK."
else
    echo "[2] WARNING: ${MISSING} missing chromosomes found — check above before proceeding."
fi

# =============================================================================
# 3. Build seqfile: TAIR10 first (reference), then all 82 accessions
#    Format: sample_name <tab> /absolute/path/to/fasta
# =============================================================================
SEQFILE=${PANG_DIR}/seqfile.txt
echo ""
echo "[3] Building seqfile: ${SEQFILE}"

# TAIR10 first — cactus uses first entry OR --reference flag as backbone
echo -e "TAIR10\t${TAIR10_CHR}" > "${SEQFILE}"

# All other assemblies (sorted for reproducibility, excluding TAIR10)
for fa in $(ls "${CHR_ONLY}"/*.chr.fa | grep -v "TAIR10" | sort); do
    acc=$(basename "${fa}" .chr.fa)
    echo -e "${acc}\t${fa}"
done >> "${SEQFILE}"

N_SAMPLES=$(wc -l < "${SEQFILE}")
echo "[3] Seqfile written: ${N_SAMPLES} samples"
echo "    First 3 lines:"
head -3 "${SEQFILE}" | column -t
echo "    ..."

# =============================================================================
# 4. Create the SBATCH script for cactus-pangenome
# =============================================================================
SBATCH=${PANG_DIR}/run_cactus_1001gplus.sh

cat > "${SBATCH}" << 'SBATCH_EOF'
#!/bin/bash
#SBATCH --job-name=cactus_1001gplus
#SBATCH --nodes=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=256G
#SBATCH --time=7-00:00:00
#SBATCH --output=/home/tbellagio/scratch/pang/pang_1001gplus/pang/logs/cactus_%j.out
#SBATCH --error=/home/tbellagio/scratch/pang/pang_1001gplus/pang/logs/cactus_%j.err

set -euo pipefail
export PYTHONPATH=${PYTHONPATH:-}
export LD_LIBRARY_PATH=${LD_LIBRARY_PATH:-}
export LIBRARY_PATH=${LIBRARY_PATH:-}
export CPATH=${CPATH:-}

source "$(mamba info --base)/etc/profile.d/conda.sh" && conda activate pang

PANG_DIR=/home/tbellagio/scratch/pang/pang_1001gplus/pang
OUTNAME=pang_1001gplus_82acc

cd "${PANG_DIR}"

# Use scratch for Toil temp and work dirs (avoid /tmp limits)
export TMPDIR=/home/tbellagio/scratch/pang/tmp/${OUTNAME}
WORKDIR=/home/tbellagio/scratch/pang/toil_work/${OUTNAME}
mkdir -p "${TMPDIR}" "${WORKDIR}"

# Clean jobstore for a fresh run (comment out to resume)
rm -rf jobstore

cactus-pangenome \
    jobstore \
    seqfile.txt \
    --outDir output \
    --outName "${OUTNAME}" \
    --reference TAIR10 \
    --haplo --vcf --gfa --gbz --giraffe \
    --maxLen 10000 \
    --mgCores 16 --mapCores 16 --consCores 32 --indexCores 32 \
    --workDir "${WORKDIR}" \
    --maxDisk 500G \
    2>&1 | tee "${PANG_DIR}/logs/${OUTNAME}.log"

SBATCH_EOF

chmod +x "${SBATCH}"
echo ""
echo "[4] SBATCH script written: ${SBATCH}"

# =============================================================================
# Summary
# =============================================================================
echo ""
echo "============================================================"
echo " Setup complete. Next steps:"
echo ""
echo "  1. Review seqfile:       ${SEQFILE}"
echo "  2. Submit job:           sbatch ${SBATCH}"
echo "  3. Monitor:              tail -f ${PANG_DIR}/logs/cactus_<jobid>.out"
echo "============================================================"
