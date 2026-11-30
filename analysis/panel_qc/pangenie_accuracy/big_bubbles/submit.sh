#!/bin/bash
# Bubble-size study: bubble table, per-chromosome atom scoring, events, reports, the GEA and burden impact, and N vs kept. Only submits.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p results/logs
GEA=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection
PY=/global/home/users/tbellg/miniforge3/envs/kmate/bin/python
R="--account=co_moilab --partition=savio4_htc --qos=savio_lowprio --chdir=$PWD --requeue --export=ALL,KMATE_PANEL=arch3v2"
a=$(sbatch --parsable $R --cpus-per-task=2 --mem=32G --time=1:00:00 --job-name=bb_int --output=results/logs/intervals_%j.out --wrap="$PY -u size_rule.py intervals")
b=$(sbatch --parsable $R --dependency=afterok:$a --array=1-5 --cpus-per-task=8 --mem=96G --time=4:00:00 --job-name=bb_atoms --output=results/logs/atoms_%a.out --wrap="$PY -u size_rule.py atoms \$SLURM_ARRAY_TASK_ID")
c=$(sbatch --parsable $R --dependency=afterok:$a --cpus-per-task=2 --mem=48G --time=2:00:00 --job-name=bb_ev --output=results/logs/events_%j.out --wrap="$PY -u size_rule.py events")
d=$(sbatch --parsable $R --dependency=afterok:$b:$c --cpus-per-task=4 --mem=96G --time=2:00:00 --job-name=bb_rep --output=results/logs/report_%j.out --wrap="$PY -u size_rule.py report")
e=$(sbatch --parsable $R --dependency=afterok:$a --cpus-per-task=2 --mem=48G --time=2:00:00 --job-name=bb_imp --output=results/logs/impact_%j.out --wrap="$PY -u $GEA/qc/big_bubble_impact.py")
P=/global/scratch/users/tbellg/claude_scratch/flc_sizematch/popped/gt
L=/global/scratch/users/tbellg/claude_scratch/loo_nmask_chr5/gt
f=$(sbatch --parsable $R --dependency=afterok:$a --array=1-12 --cpus-per-task=2 --mem=48G --time=2:00:00 --job-name=bb_nvk --output=results/logs/nvk_%a.out --wrap="e=\$(tail -n +2 $P/../founders.tsv | sed -n \${SLURM_ARRAY_TASK_ID}p | cut -f1); v=$P/\${e}_masked.vcf.gz; [ -f \$v ] || v=$L/\${e}_masked.vcf.gz; $PY -u n_vs_kept.py score \$e \$v")
g=$(sbatch --parsable $R --dependency=afterok:$f --cpus-per-task=2 --mem=32G --time=1:00:00 --job-name=bb_nvkr --output=results/logs/nvk_report_%j.out --wrap="$PY -u n_vs_kept.py report")
echo "intervals $a atoms $b events $c report $d impact $e nvk $f nvk_report $g"
