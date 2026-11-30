#!/bin/bash
#SBATCH --job-name=subset_lr
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=6:00:00
#SBATCH --output=/global/scratch/projects/fc_moilab/tbellg/kmate/panel/graph/logs/subset_lr_%j.out
#
# pang_135 graph VCF (135 haploid assemblies) -> 80 assemblies of GrENE-net founders -> 78 long-read founders.
#
#   1  graph names -> accession IDs: data/sv_panel_to_accession_id.tsv (Assembly_ID -> Accession_ID; the 82 1001G+
#      assemblies; the 53 pang_69 assemblies and TAIR10 keep their names and are not GrENE-net founders)
#   2  keep the accessions that are GrENE-net founders (data/vcf_samples_231.txt): 80 of the 82 (6910 Ct-1 and 7275 No-0
#      are not founders), sample order = C-locale sort of the IDs
#      -> panel/pangenie_genotyping/data/merged/cactus_pang69_1001g.vcf.gz      (historic name: it is the 135-assembly
#         pang_1001gplus_all graph, not the 69-assembly pang_69 graph; kept because arch3 and the docs cite it)
#   3  drop the two assemblies in data/exclude_list.txt (101003 = 5772 Set-1, 100852 = 9947 Ped-0; README.md says why)
#      -> panel/pangenie_genotyping/data/v3qc_tmp/cactus_78.vcf.gz             (input of panel/arch3 jobA3)
#   Both outputs get INFO recomputed for their own samples: INFO/CONFLICT renamed to accession IDs and restricted to the
#   output's samples (remap_conflict.py), then bcftools +fill-tags -t AC,AN,AF,NS. Without this AF and NS kept the
#   135-sample values of the graph VCF and CONFLICT named assemblies not in the file (bcftools view -s recomputes only
#   AC and AN). Records are not filtered: records with AC=0 in the subset are kept, as in the files arch3 was built from.
#
# Genotypes are bcftools view -S of the graph VCF and are byte-identical to the files built on 2026-05-02/05-16 by
# merge_vcfs.sh step A and build_v3qc_merged.sh step 1 (checked by genotype digest, README.md "Tag fix").
#
# env: kmate (bcftools 1.23.1). Usage:
#   sbatch panel/graph/subset_longread_founders.sh                    # writes the two production paths above
#   OUT80=/x/c80.vcf.gz OUT78=/x/c78.vcf.gz sbatch panel/graph/subset_longread_founders.sh   # elsewhere
set -euo pipefail
K=/global/scratch/projects/fc_moilab/tbellg/kmate
E=/global/home/users/tbellg/miniforge3/envs/kmate/bin
BCF=$E/bcftools; TABIX=$E/tabix; PY=$E/python
GRAPH_VCF=/global/scratch/users/tbellg/pang/pang_1001gplus/pang_all/output/pang_1001gplus_all.vcf.gz
MAP_TSV=$K/data/sv_panel_to_accession_id.tsv
FOUNDERS=$K/data/vcf_samples_231.txt
EXCLUDE=$K/data/exclude_list.txt
OUT80=${OUT80:-$K/panel/pangenie_genotyping/data/merged/cactus_pang69_1001g.vcf.gz}
OUT78=${OUT78:-$K/panel/pangenie_genotyping/data/v3qc_tmp/cactus_78.vcf.gz}
W=$(dirname "$OUT78")/subset_longread_work.$$
mkdir -p "$W"
export LC_ALL=C

# 1. rename map (graph name -> accession ID) and the founder lists
awk -F'\t' 'NR>1{print $1"\t"$3}' "$MAP_TSV" > "$W/graph_to_accession.tsv"
[ "$(wc -l < "$W/graph_to_accession.tsv")" = 82 ] || { echo "ERROR: expected 82 rows in $MAP_TSV"; exit 1; }
cut -f2 "$W/graph_to_accession.tsv" | grep -Fxf "$FOUNDERS" | sort -u > "$W/keep_80.txt"
[ "$(wc -l < "$W/keep_80.txt")" = 80 ] || { echo "ERROR: expected 80 founders"; exit 1; }
awk -F'\t' 'NR==FNR{x[$1]=1; next} ($1 in x){print $2}' "$EXCLUDE" "$W/graph_to_accession.tsv" | sort -u > "$W/drop.txt"
[ "$(wc -l < "$W/drop.txt")" = 2 ] || { echo "ERROR: expected 2 excluded assemblies in $EXCLUDE"; exit 1; }
grep -vFxf "$W/drop.txt" "$W/keep_80.txt" > "$W/keep_78.txt"
echo "[$(date)] keep 80: $(tr '\n' ' ' < "$W/keep_80.txt")"
echo "[$(date)] drop: $(tr '\n' ' ' < "$W/drop.txt")"

retag() {   # stdin VCF -> $1 (bgzipped, indexed) with CONFLICT remapped and AC,AN,AF,NS recomputed
    $PY $K/panel/graph/remap_conflict.py --map "$W/graph_to_accession.tsv" \
      | $BCF +fill-tags - -Oz -o "$1.tmp.vcf.gz" -- -t AC,AN,AF,NS
    mv "$1.tmp.vcf.gz" "$1"; $TABIX -f -p vcf "$1"
}

# 2. 135 -> 80
echo "[$(date)] 135 -> 80: $OUT80"
$BCF reheader -s "$W/graph_to_accession.tsv" "$GRAPH_VCF" \
  | $BCF view -S "$W/keep_80.txt" -Ov --threads 4 | retag "$OUT80"
[ "$($BCF query -l "$OUT80" | wc -l)" = 80 ] || { echo "ERROR: $OUT80 does not have 80 samples"; exit 1; }

# 3. 80 -> 78
echo "[$(date)] 80 -> 78: $OUT78"
$BCF view -S "$W/keep_78.txt" -Ov --threads 4 "$OUT80" | retag "$OUT78"
[ "$($BCF query -l "$OUT78" | wc -l)" = 78 ] || { echo "ERROR: $OUT78 does not have 78 samples"; exit 1; }

echo "[$(date)] records: 135=$($BCF index -n "$GRAPH_VCF") 80=$($BCF index -n "$OUT80") 78=$($BCF index -n "$OUT78")"
rm -rf "$W"
echo "[$(date)] DONE"
