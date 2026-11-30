#!/bin/bash
# After every kmate_arch3v2 array has drained: resubmit only the samples without a final <s>.tsv (submit_arch3v2.sh skips
# finished ones), then run the census (census_arch3v2.py) once those resubmissions have drained. Submitted as
#   sbatch --dependency=afterany:<arrays> finish_arch3v2.sh
#SBATCH --job-name=kmate_arch3v2_finish
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=savio_lowprio
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=0:30:00
#SBATCH --output=/global/scratch/projects/fc_moilab/tbellg/kmate/logs/kmate_arch3v2/finish_%j.out
set -euo pipefail
K=/global/scratch/projects/fc_moilab/tbellg/kmate; D=$K/analysis/grenenet_selection/common/rerun_arch3v2
cd $K
[ -z "$(squeue -u $USER -h -n kmate_arch3v2 -o %i)" ] || { echo "kmate_arch3v2 tasks still queued/running: not resubmitting"; exit 1; }
missing=0
for kind in seedmix evolved; do
    man=$([ $kind = seedmix ] && echo data/seedmix_manifest_arch3.tsv || echo data/sample_manifest_usesample.tsv)
    n=$(tail -n +2 $man | cut -f1 | while read s; do [ -s $D/$kind/$s.tsv ] || echo $s; done | wc -l)
    echo "$kind missing: $n"; missing=$((missing + n))
done
CENSUS="sbatch --parsable --account=co_moilab --partition=savio4_htc --qos=savio_lowprio --cpus-per-task=2 --mem=16G --time=3:00:00 \
  --job-name=kmate_arch3v2_census --output=$K/logs/kmate_arch3v2/census_%j.out --wrap=\"/global/home/users/tbellg/miniforge3/envs/kmate/bin/python -u $D/census_arch3v2.py\""
if [ $missing -gt 0 ]; then
    ids=$(bash $D/submit_arch3v2.sh | grep -E '^[0-9]+$' | paste -sd:)
    echo "resubmitted arrays: $ids"
    eval "$CENSUS --dependency=afterany:$ids"
else
    eval "$CENSUS"
fi
