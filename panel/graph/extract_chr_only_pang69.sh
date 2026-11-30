#!/bin/bash
# ---------------------------------------------------------------------------------------------------------------------
# PROVENANCE (added 2026-10-23; the rest is the script as it was run, on the Carnegie cluster, env `pang`, 2026-04-27)
#   Original: /global/scratch/users/tbellg/pang/pang_69/chr_only/extract_chr_only.sh
#   Made pang_69/chr_only/<acc>.chr.fa for the 53 pang_69 (Lian et al. 2024) assemblies that are in pang_135.
#   Its input list /tmp/netnew_pang69.txt is lost; netnew_pang69.txt (this folder) is the same 53 names, taken from the
#   last 53 lines of seqfile.txt: the 72 FASTAs in pang_69/upload_genome minus 19 (Col-0, which is TAIR10, and 18
#   accessions already among the 82: Altai-5 Anz-0 Can-0 Ct-1 Cvi-0 Dog-4 Kar-1 Mh-0 Ms-0 No-0 Oy-0 Qar-8a
#   Rubezhnoe-1 St-0 Stw-0 Sus-1 Toufl-1 Zal-1).
#   check_chr_only.sh re-extracts every input and compares md5s.
# ---------------------------------------------------------------------------------------------------------------------
# Extract Chr1-Chr5 from pang_69 net-new fastas to produce chr-only inputs
# matching the existing 82-accession chr_only/ format.
set -euo pipefail
source "$(mamba info --base)/etc/profile.d/conda.sh"
conda activate pang

SRC=/home/tbellagio/scratch/pang/pang_69/upload_genome
DST=/home/tbellagio/scratch/pang/pang_69/chr_only
LIST=/tmp/netnew_pang69.txt

mkdir -p "${DST}"
N=0
FAIL=0
while read acc; do
  [[ -z "${acc}" ]] && continue
  IN="${SRC}/${acc}.fasta"
  OUT="${DST}/${acc}.chr.fa"
  if [[ ! -s "${IN}" ]]; then
    echo "MISSING input: ${IN}"
    FAIL=$((FAIL+1))
    continue
  fi
  if [[ -s "${OUT}" && -s "${OUT}.fai" ]]; then
    echo "skip (already done): ${acc}"
    N=$((N+1))
    continue
  fi
  samtools faidx "${IN}" Chr1 Chr2 Chr3 Chr4 Chr5 > "${OUT}"
  samtools faidx "${OUT}"
  cnt=$(wc -l < "${OUT}.fai")
  if [[ "${cnt}" -ne 5 ]]; then
    echo "BAD output (${cnt} contigs): ${acc}"
    FAIL=$((FAIL+1))
    continue
  fi
  echo "ok: ${acc}"
  N=$((N+1))
done < "${LIST}"

echo "DONE: ${N} successful, ${FAIL} failed"
