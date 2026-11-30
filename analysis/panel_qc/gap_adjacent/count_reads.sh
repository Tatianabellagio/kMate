#!/bin/bash
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=savio_lowprio
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=3:00:00
#SBATCH --output=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/panel_qc/gap_adjacent/logs/count_%A_%a.out
# One task per founder listed in kmers/: the founder's short reads that contain any of its site k-mers -> hits/<founder>.txt
# Usage: n=$(ls kmers | wc -l); sbatch --array=1-$n count_reads.sh
set -euo pipefail
D=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/panel_qc/gap_adjacent
R=/global/scratch/projects/fc_moilab/tbellg/kmate/panel/pangenie_genotyping/data/loo_preprocessed
F=$(ls $D/kmers | sed -n "${SLURM_ARRAY_TASK_ID}p" | sed 's/\.txt$//')
FQ=(); for f in $R/${F}_1P_dedup.fq.gz $R/${F}_2P_dedup.fq.gz $R/${F}_dedup.fq.gz; do if [ -e "$f" ]; then FQ+=("$f"); fi; done
[ ${#FQ[@]} -gt 0 ] || { echo "no reads for $F"; exit 1; }
mkdir -p $D/hits
set +e
zcat "${FQ[@]}" | awk 'NR%4==2' | grep -F -f $D/kmers/$F.txt > $D/hits/$F.tmp
st=("${PIPESTATUS[@]}"); set -e
[ "${st[0]}" = 0 ] && [ "${st[1]}" = 0 ] && { [ "${st[2]}" = 0 ] || [ "${st[2]}" = 1 ]; } || { echo "ERROR: scan failed for $F (zcat/awk/grep: ${st[*]})"; exit 1; }
mv $D/hits/$F.tmp $D/hits/$F.txt
echo "$F: $(wc -l < $D/hits/$F.txt) reads with a site k-mer"
