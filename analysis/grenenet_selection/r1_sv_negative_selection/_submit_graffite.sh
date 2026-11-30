#!/bin/bash
# GraffiTE, for its TSD search only. The TE classification itself comes from _submit_te_mask.sh (RepeatMasker with
# GraffiTE's settings on every SV allele); GraffiTE is run here because its TSD module needs its own masking and
# OneCode-filtered candidate set. --genotype false: we already have the graph and genotypes; --vcf enters the
# workflow at the RepeatMasker step.
#
# The local checkout (telib/graffite_src, upstream f37674b) carries graffite_prepTSD_flank_names.patch: upstream
# commit 3f062c1 named the reference flanks by region while TSD_Match_v2.sh looks them up by SV ID, so every TSD was
# searched without its flanking sequence (395 PASS of 42,837 before the patch, 17,124 after). The script refuses to
# run unpatched.
#
# Scope is GraffiTE's own: indel-typed records (`bcftools view --types indels`; replacement records are skipped)
# whose OneCode span is > 0.80, with a single TE copy. Helitrons are dropped by OneCode and make no TSD anyway.
#SBATCH --job-name=graffite
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=32 --mem=128G
#SBATCH --time=72:00:00
#SBATCH --exclude=n0041.savio4
#SBATCH --output=logs/graffite_%A.out
set -euo pipefail
# absolute, not $SLURM_SUBMIT_DIR: from inside an salloc shell that points at wherever salloc was run
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
module load nextflow/24.10.4
T=/global/scratch/projects/fc_moilab/tbellg/kmate/telib
grep -q -- '-nameOnly' "$T/graffite_src/bin/prepTSD.sh" || {
  echo "prepTSD.sh is not patched: git -C $T/graffite_src apply $PWD/graffite_prepTSD_flank_names.patch"; exit 1; }
export NXF_SINGULARITY_CACHEDIR=$T/nxf_cache
export APPTAINER_CACHEDIR=$T/.apptainer_cache
export NXF_OPTS="-Xms2g -Xmx8g"
case "${KMATE_PANEL-arch3}" in arch3|arch3v2) ;; *) echo "KMATE_PANEL must be arch3 or arch3v2, not $KMATE_PANEL"; exit 1;; esac
V=$([ "${KMATE_PANEL:-arch3v2}" = arch3 ] && echo "" || echo "_${KMATE_PANEL}")   # panel version suffix (lib.VSUF)
R=$PWD; OUT=$R/results/sv_adaptive$V/graffite/run
WORK=$T/nxf_work_repbase$V      # one Nextflow work dir and launch dir (.nextflow/ session cache) per panel: two panels'
mkdir -p "$OUT" "$WORK"         # -resume runs must not share them (arch3 keeps its original ones)
[ -z "$V" ] || cd "$R/results/sv_adaptive$V/graffite"
nextflow run $T/graffite_src/main.nf \
  --vcf  "$R/results/sv_adaptive$V/graffite/sv_sites.vcf" \
  --reference /global/scratch/users/tbellg/pang/pang_1001gplus/20260209_Exposito-Alonso/chr_only/TAIR10.chr.iupacN.fa \
  --TE_library "$T/repbase_athrep.rm.lib" \
  --genotype false \
  --out "$OUT" \
  --repeatmasker_memory 100G --repeatmasker_time '48h' \
  -profile standard -work-dir "$WORK" -resume
echo "[$(date)] graffite done: $(awk '$NF=="PASS"' "$OUT/3_TSD_search/TSD_summary.txt" | wc -l) TSD PASS of $(wc -l < "$OUT/3_TSD_search/TSD_summary.txt") tested"
