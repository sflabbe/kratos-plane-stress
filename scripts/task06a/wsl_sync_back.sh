#!/usr/bin/env bash
# Task 06a — sync results/ from the WSL build copy back to the Windows repo.
# Run inside Debian WSL2:  wsl -d Debian -- bash /mnt/c/Users/sflab/kratos-plane-stress/scripts/task06a/wsl_sync_back.sh
set -euo pipefail
SRC=/home/sebastian/task03a-kratos-v10.4.3/kratos-plane-stress/results
DST=/mnt/c/Users/sflab/kratos-plane-stress/results
rsync -a "$SRC/" "$DST/"
echo "synced results back to $DST"
