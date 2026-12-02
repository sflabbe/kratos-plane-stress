#!/usr/bin/env bash
# Task 05b — build the native initial-state probe against a given install.
# Run inside Debian WSL2:
#   wsl bash scripts/build_task05b_probe.sh <out-name> <install-dir>
set -euo pipefail
REPO=/home/sebastian/task03a-kratos-v10.4.3/kratos-plane-stress
KRATOS=/home/sebastian/task03a-kratos-v10.4.3/Kratos
OUTNAME="${1:-task05b_initial_state_probe}"
INST="${2:-$REPO/.build/install}"
OUT="$REPO/.build/$OUTNAME"
g++-13 -std=c++20 -O3 -DNDEBUG -fPIC -fopenmp -funroll-loops \
  -DKRATOS_SMP_OPENMP -DKRATOS_API_NO_DLL -DBOOST_UBLAS_MOVE_SEMANTICS \
  -I"$REPO/applications/ShellConstitutiveLawsApplication" \
  -I"$KRATOS/kratos" \
  -I"$KRATOS/applications/StructuralMechanicsApplication" \
  -I"$KRATOS/applications/ConstitutiveLawsApplication" \
  -isystem "$KRATOS/external_libraries" \
  "$REPO/bench/task05b_initial_state_probe.cpp" \
  -o "$OUT" \
  -L"$INST/libs" \
  -lKratosShellConstitutiveLawsCore -lKratosStructuralMechanicsCore -lKratosCore \
  -Wl,-rpath,"$INST/libs" -fopenmp
echo "built $OUT (rpath $INST/libs)"
sha256sum "$OUT"
