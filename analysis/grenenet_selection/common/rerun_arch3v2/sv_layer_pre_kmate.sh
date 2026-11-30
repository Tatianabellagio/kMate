#!/bin/bash
# arch3v2 SV event layer and SNP inputs that need the panel only (no kMate allele frequencies), in the order the arch3
# layer was built. Everything runs with KMATE_PANEL=arch3v2, so lib sends every output to the *_arch3v2 folders.
#   job 1  _build_bubble_map -> _build_event_map -> _sv_origin_partition --founders-only -> burden/founder_snps
#   job 2  _make_graffite_vcf -> _te_mask_prep   (GraffiTE input: every SV allele of the arch3v2 panel)
#   then   _submit_te_mask.sh (RepeatMasker array) and _submit_graffite.sh (TSD search), both after job 2
# _te_classify needs both of those and is run afterwards; the catalogue and later steps need the arch3v2 af_store.
# Usage (any node; it only submits): bash analysis/grenenet_selection/common/rerun_arch3v2/sv_layer_pre_kmate.sh
set -euo pipefail
export KMATE_PANEL=arch3v2
G=/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection; R=$G/r1_sv_negative_selection
E=/global/home/users/tbellg/miniforge3/envs; K=$E/kmate/bin/python; BA=$E/basic/bin/python
S="sbatch --parsable --account=co_moilab --partition=savio4_htc --qos=moilab_htc4_normal --export=ALL"
cd $R; mkdir -p logs
j1=$($S --job-name=v2_sv_maps --cpus-per-task=4 --mem=64G --time=6:00:00 --output=logs/v2_sv_maps_%j.out --wrap="set -euo pipefail
cd $R; echo panel \$KMATE_PANEL
for s in _build_bubble_map.py _build_event_map.py '_sv_origin_partition.py --founders-only'; do echo == \$s; $K -u \$s; done
cd $G/burden; echo == founder_snps.py; $K -u founder_snps.py")
j2=$($S --job-name=v2_gt_vcf --cpus-per-task=2 --mem=16G --time=3:00:00 --output=logs/v2_gt_vcf_%j.out --wrap="set -euo pipefail
cd $R; echo panel \$KMATE_PANEL; echo == _make_graffite_vcf.py; $BA -u _make_graffite_vcf.py; echo == _te_mask_prep.py; $K -u _te_mask_prep.py")
j3=$(sbatch --parsable --export=ALL --dependency=afterok:$j2 _submit_te_mask.sh)
j4=$(sbatch --parsable --export=ALL --dependency=afterok:$j2 _submit_graffite.sh)
echo "maps+founder_snps $j1 | graffite vcf+mask prep $j2 | RepeatMasker array $j3 | GraffiTE $j4"
