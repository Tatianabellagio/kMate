#!/bin/bash
# Push Chapter 3 defense slide figures to the defense Drive folder, chapter 3/defense_figures/<topic>/.
# rclone's gdrive: root is the lab shared drive, so the defense folder is addressed by its id. `copy`, never `sync`
# (sync deletes on the Drive side). Usage: bash defense_slides/push_to_drive.sh [topic ...]   (default: every topic)
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=1yk0fImugvUHwNXyMOIaoK2KWI0uczsQ5                    # Drive: defense/ (Part I-III decks, chapter folders)
topics=("$@"); [ ${#topics[@]} -gt 0 ] || topics=($(cd "$HERE" && ls -d */ | tr -d / | grep -v __pycache__))
for t in "${topics[@]}"; do
  echo "== $t"
  rclone copy "$HERE/$t" "gdrive:chapter 3/defense_figures/$t" --drive-root-folder-id "$ROOT" --include "*.{png,svg}" -v 2>&1 | grep -E "Copied|ERROR" || true
done
