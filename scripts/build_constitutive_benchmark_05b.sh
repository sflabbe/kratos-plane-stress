#!/usr/bin/env bash
# Task 05b — build the corrected native constitutive benchmark against the
# pinned Kratos v10.4.3 Release install. Run inside Debian WSL2:
#   wsl bash scripts/build_constitutive_benchmark_05b.sh <out-name> <install-dir>
# <install-dir> is baked into the rpath so each binary is tied to its own
# implementation (baseline preserved install vs optimized install).
# Uses g++-13 (the compiler of the pinned build) with the same flags as the
# pinned Release build.
set -euo pipefail
REPO=/home/sebastian/task03a-kratos-v10.4.3/kratos-plane-stress
KRATOS=/home/sebastian/task03a-kratos-v10.4.3/Kratos
OUTNAME="${1:-constitutive_benchmark_task05b}"
INST="${2:-$REPO/.build/install}"
OUT="$REPO/.build/$OUTNAME"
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
echo "built $OUT (rpath $INST/libs)"
sha256sum "$OUT"
