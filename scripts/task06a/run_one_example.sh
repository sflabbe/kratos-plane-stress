#!/usr/bin/env bash
# Run one canonical example in an isolated run dir. Run inside Debian WSL2.
# usage: run_one_example.sh <example-source-dir> <run-dir>
set -uo pipefail
SRC="$1"
RUN="$2"
rm -rf "$RUN"
mkdir -p "$RUN"
cp "$SRC"/* "$RUN"/
cd "$RUN"
python3 -u MainKratos.py > run.log 2>&1
ec=$?
echo "exit=$ec vtk=$(find . -name '*.vtk' | wc -l)"
