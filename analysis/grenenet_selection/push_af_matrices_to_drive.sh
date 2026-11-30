#!/usr/bin/env bash
# Push seedmix (gen0) + gen1/2/3 allele-frequency matrices (snp/smallindel/sv) to
# the MOI-LAB shared Drive so the advisor can run analysis on them directly.
#
# Panel: KMATE_PANEL (default arch3v2, the production panel since 2026-10-22). Every source
# directory below is the panel's versioned one (suffix VSUF="_arch3v2"); site 33 is not in any
# of them (lib.EXCLUDED_SITES). Build the sources first: _submit_drive_af_export.sh.
#
# Drive layout (2026-11-14): years 1-3 under data/years1-3/ and data-raw/years1-3/, next to years4-5/
# (built and pushed from grenenet_phase2_kmate/drive_export_years4-5); seedmix/ stays at data-raw/.
#
# data/years1-3/class_matrices/ <- r2_gea_nonsnp/phase1_replication/results/class_matrices_cr50_gen0123{VSUF}
#               (gen0/1/2/3 only): the GEA filter, MAF >= 0.05 and founder call rate >= 50%,
#               LD-block tagged, snp/sv/smallindel split. Built by build_class_matrices.py
#               (gen1-3) and build_class_matrices_seedmix.py (gen0).
# data/years1-3/pool_matrices/  <- common/results/pool_matrices{VSUF} (gen1/2/3 pools, unfiltered, snp/nonsnp)
#               + snp/nonsnp column indexes of gen_matrices{VSUF}. Built by common/build_pool_matrix.py.
# data-raw/years1-3/gen_matrices/ <- common/results/gen_matrices{VSUF} (gen1/2/3, unfiltered, per-sample;
#               snp/nonsnp/smallindel/sv, nonsnp = indel+SV combined, sv carved out of it at
#               50 bp). Built by common/build_gen_matrices.py and common/build_gen_matrix_sv.py.
# data-raw/seedmix/         <- the 8 raw SEEDMIX rep TSVs of the kMate run (founding, genome-wide,
#               unsplit): common/rerun_arch3v2/seedmix (lib.SEEDMIX).
# README_allele_frequencies.md <- DRIVE_AF_README.md, dropped into data/years1-3 and
#               data-raw/years1-3 so the tables are self-describing (schemas, shapes,
#               filters, the chrom:pos multiallelic join trap).
#
# rclone copy overwrites same-name files on the Drive and never deletes: the arch3 files there have
# the same names and are replaced; any other arch3-era file on the Drive stays. Check with rclone ls first.
#
# Run (survives logout):
#   nohup bash analysis/grenenet_selection/push_af_matrices_to_drive.sh > /tmp/af_push.log 2>&1 &
#   tail -f /tmp/af_push.log
# PREREQ: valid rclone token. Verify: rclone lsd gdrive:PROJECTS/grenenet/GrENE-net_PHASE1SV/
set -euo pipefail

PROJ=/global/scratch/projects/fc_moilab/tbellg/kmate
GEA="$PROJ/analysis/grenenet_selection"
PANEL="${KMATE_PANEL:-arch3v2}"
case "$PANEL" in arch3v2) VSUF="_arch3v2"; RUN=rerun_arch3v2 ;;
  *) echo "KMATE_PANEL=$PANEL: only arch3v2 is exported (DRIVE_AF_README.md describes arch3v2)" >&2; exit 1 ;; esac
CM="$GEA/r2_gea_nonsnp/phase1_replication/results/class_matrices_cr50_gen0123$VSUF"   # MAF >= 0.05, call rate >= 50%
GM="$GEA/common/results/gen_matrices$VSUF"
SM="$GEA/common/$RUN/seedmix"
PM="$GEA/common/results/pool_matrices$VSUF"
for d in "$CM" "$GM" "$SM" "$PM"; do [ -d "$d" ] || { echo "missing source $d" >&2; exit 1; }; done
DEST_BASE="gdrive:PROJECTS/grenenet/GrENE-net_PHASE1SV"
RCLONE="rclone"
FLAGS=(--stats 30s --stats-one-line -v --transfers 8 --checkers 16
       --timeout 120s --contimeout 30s --low-level-retries 20 --retries 10 --retries-sleep 10s)

echo "### started: $(date)  panel=$PANEL"

echo "### [1/4] processed class_matrices (gen0/1/2/3, snp/sv/smallindel) -> data/years1-3/class_matrices/"
for CLS in snp sv smallindel; do
  for G in 0 1 2 3; do
    $RCLONE copy "$CM" \
      "$DEST_BASE/data/years1-3/class_matrices" \
      --include "${CLS}_gen${G}_af.npy" --include "${CLS}_gen${G}.records.csv" "${FLAGS[@]}"
  done
done
$RCLONE copy "$CM" \
  "$DEST_BASE/data/years1-3/class_matrices" \
  --include "gen{0,1,2,3}.pools.csv" "${FLAGS[@]}"

echo "### [2/4] raw gen_matrices (gen1/2/3, snp/nonsnp/smallindel/sv) -> data-raw/years1-3/gen_matrices/"
$RCLONE copy "$GM" "$DEST_BASE/data-raw/years1-3/gen_matrices" \
  --include "gen{1,2,3}_{snp,nonsnp,smallindel,sv}_af.npy" \
  --include "gen{1,2,3}.rowmeta.csv" \
  --include "{snp,nonsnp,smallindel,sv}_column_index.csv" "${FLAGS[@]}"

echo "### [2b] unfiltered pools (gen1/2/3, snp/nonsnp) -> data/years1-3/pool_matrices/"
$RCLONE copy "$PM" "$DEST_BASE/data/years1-3/pool_matrices" \
  --include "pool_gen{1,2,3}_{snp,nonsnp}_af.npy" --include "pool_gen{1,2,3}_{snp,nonsnp}.meta.csv" "${FLAGS[@]}"
$RCLONE copy "$GM" "$DEST_BASE/data/years1-3/pool_matrices" \
  --include "{snp,nonsnp,smallindel,sv}_column_index.csv" "${FLAGS[@]}"

echo "### [3/4] raw SEEDMIX founding reps (genome-wide, unsplit) -> data-raw/seedmix/"
$RCLONE copy "$SM" "$DEST_BASE/data-raw/seedmix" \
  --include "SEEDMIX_S[1-8].tsv" "${FLAGS[@]}"

echo "### [4/4] README -> data/years1-3/ and data-raw/years1-3/"
for DEST in "data/years1-3" "data-raw/years1-3"; do
  $RCLONE copyto "$GEA/DRIVE_AF_README.md" \
    "$DEST_BASE/$DEST/README_allele_frequencies.md" "${FLAGS[@]}"
done

echo "### finished: $(date)"
echo "### verify:  rclone ls \"$DEST_BASE/data\" ; rclone ls \"$DEST_BASE/data-raw\""
