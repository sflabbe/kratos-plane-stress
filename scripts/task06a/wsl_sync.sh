#!/usr/bin/env bash
# Task 06a — sync the Windows working repo into the WSL Debian build copy.
# Run inside Debian WSL2:  wsl -d Debian -- bash /mnt/c/Users/sflab/kratos-plane-stress/scripts/task06a/wsl_sync.sh
set -euo pipefail
SRC=/mnt/c/Users/sflab/kratos-plane-stress
DST=/home/sebastian/task03a-kratos-v10.4.3/kratos-plane-stress
rsync -a --delete \
  --exclude=.git --exclude=.build --exclude=__pycache__ --exclude='.venv*' \
  "$SRC/" "$DST/"
echo "synced $SRC -> $DST"
