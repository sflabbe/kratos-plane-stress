#!/usr/bin/env bash
# Task 05 — build the native constitutive benchmark against the pinned
# Kratos v10.4.3 Release install. Run inside Debian WSL2:
#   wsl bash scripts/build_constitutive_benchmark.sh
# Uses g++-13 (the compiler of the pinned build; a gcc-14 build of Kratos is
# known to fail in this environment) with the same flags as the pinned build.
set -euo pipefail
REPO=/home/sebastian/task03a-kratos-v10.4.3/kratos-plane-stress
KRATOS=/home/sebastian/task03a-kratos-v10.4.3/Kratos
BUILD="$REPO/.build/build"
INST="$REPO/.build/install"
OUT="$REPO/.build/constitutive_benchmark"
mkdir -p "$(dirname "$OUT")"
g++-13 -std=c++20 -O3 -DNDEBUG -fPIC -fopenmp -funroll-loops \
  -DKRATOS_SMP_OPENMP -DKRATOS_API_NO_DLL -DBOOST_UBLAS_MOVE_SEMANTICS \
  -I"$REPO/applications/ShellConstitutiveLawsApplication" \
  -I"$KRATOS/kratos" \
  -I"$KRATOS/applications/StructuralMechanicsApplication" \
  -I"$KRATOS/applications/ConstitutiveLawsApplication" \
  -isystem "$KRATOS/external_libraries" \
  "$REPO/bench/constitutive_benchmark.cpp" \
  -o "$OUT" \
  -L"$INST/libs" \
  -lKratosShellConstitutiveLawsCore -lKratosConstitutiveLawsCore \
  -lKratosStructuralMechanicsCore -lKratosCore \
  -Wl,-rpath,"$INST/libs" -fopenmp
echo "built $OUT"
"$OUT" --workload-dir /nonexistent 2>/dev/null || true
