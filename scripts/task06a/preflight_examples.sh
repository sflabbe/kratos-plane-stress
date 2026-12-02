#!/usr/bin/env bash
# Task 06a preflight — Task 05b canonical projected shell example rerun.
# Each example runs from an isolated complete copy of its own source directory
# (cwd contains MainKratos.py, ProjectParameters.json, StructuralMaterials.json, Mesh.mdpa).
# Run inside Debian WSL2:
#   wsl -d Debian -- bash /mnt/c/Users/sflab/kratos-plane-stress/scripts/task06a/preflight_examples.sh
set -uo pipefail
W=/mnt/c/Users/sflab/kratos-plane-stress
REPO=/home/sebastian/task03a-kratos-v10.4.3/kratos-plane-stress
RES="$W/results/constitutive_optimization/preflight_rerun"
mkdir -p "$RES"
LOG="$RES/examples_rerun.log"
: > "$LOG"
echo "=== Task 06a preflight: canonical projected shell example rerun ===" >> "$LOG"
echo "date_utc: $(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$LOG"
echo "host: $(uname -a)" >> "$LOG"

for impl in baseline optimized; do
  case $impl in
    baseline) INST="$REPO/.build/install-task05b-baseline";;
    optimized) INST="$REPO/.build/install";;
  esac
  export PYTHONPATH="$INST:$INST/libs:$REPO"
  export LD_LIBRARY_PATH="$INST/libs"
  export OMP_NUM_THREADS=1 PYTHONNOUSERSITE=1
  unset LD_PRELOAD
  echo "--- $impl (install=$INST) ---" >> "$LOG"
  echo "core_sha256: $(sha256sum "$INST/libs/libKratosCore.so" | cut -d' ' -f1)" >> "$LOG"
  echo "shellclaws_sha256: $(sha256sum "$INST/libs/libKratosShellConstitutiveLawsCore.so" | cut -d' ' -f1)" >> "$LOG"
  for ex in j2_projected_shell_patch j2_projected_mitc4_patch; do
    d="$RES/examples_${impl}/$ex"
    rm -rf "$d"; mkdir -p "$d"
    cp "$REPO/examples/structural_mechanics/validation/$ex/source/"* "$d/"
    # explicit preflight: cwd must contain all required files
    for f in MainKratos.py ProjectParameters.json StructuralMaterials.json Mesh.mdpa; do
      [ -f "$d/$f" ] || { echo "$impl $ex MISSING $f in cwd" >> "$LOG"; }
    done
    ( cd "$d" && python3 -u MainKratos.py > run.log 2>&1 )
    ec=$?
    nv=$(find "$d" -name '*.vtk' | wc -l)
    echo "$impl $ex exit=$ec vtk_files=$nv cwd=$d" >> "$LOG"
    echo "$impl $ex exit=$ec vtk_files=$nv"
    ( cd "$d" && find . -name '*.vtk' -exec sha256sum {} \; | sort -k2 > vtk_hashes.txt )
    ( cd "$d" && ls -la --time-style=full-iso | grep -v '^total' > file_listing.txt )
    sha256sum "$d/run.log" >> "$LOG"
  done
done
echo "wrote $LOG"
