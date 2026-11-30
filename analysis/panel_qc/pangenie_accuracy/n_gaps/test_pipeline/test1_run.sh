#!/bin/bash
set -euo pipefail
export ARCH3_CHR1_DIR=/global/scratch/users/tbellg/claude_scratch/panel_fix_chr5/base
bash /global/scratch/users/tbellg/claude_scratch/panel_fix_chr5/base/jobA2.sh && bash /global/scratch/users/tbellg/claude_scratch/panel_fix_chr5/base/jobA4.sh && bash /global/scratch/users/tbellg/claude_scratch/panel_fix_chr5/base/jobA5.sh
