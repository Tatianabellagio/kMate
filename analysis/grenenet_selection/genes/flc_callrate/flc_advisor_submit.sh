#!/bin/bash
# The advisor's FLC tests on arch3v2: the statistical tests, then the LFMM with the rare alleles added, one task per axis. Only submits.
set -euo pipefail
cd "$(dirname "$0")"
D=$PWD/results/logs; mkdir -p "$D"
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
R="--account=co_moilab --partition=savio4_htc --qos=savio_lowprio --chdir=$PWD --requeue --export=ALL,KMATE_PANEL=arch3v2"
a=$(sbatch --parsable $R --cpus-per-task=4 --mem=96G --time=3:00:00 --job-name=flc_adv --output="$D/advisor_tests_%j.out" --wrap="$PY -u flc_advisor_tests.py tests")
AX="bio1 bio2 bio3 bio4 bio5 bio6 bio7 bio8 bio9 bio10 bio11 bio12 bio13 bio14 bio15 bio16 bio17 bio18 bio19 pc1 pc2 pc3"
b=$(sbatch --parsable $R --array=1-22 --cpus-per-task=8 --mem=48G --time=2:00:00 --job-name=flc_rare --output="$D/advisor_lfmm_%a.out" --wrap="ax=\$(echo $AX | cut -d' ' -f\$SLURM_ARRAY_TASK_ID); $PY -u flc_advisor_tests.py lfmm_axis \$ax")
c=$(sbatch --parsable $R --dependency=afterok:$a:$b --cpus-per-task=2 --mem=16G --time=0:30:00 --job-name=flc_rrep --output="$D/advisor_lfmm_report_%j.out" --wrap="$PY -u flc_advisor_tests.py lfmm_report")
echo "tests $a; lfmm $b; report $c"
