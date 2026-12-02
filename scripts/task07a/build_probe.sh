#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/environment.sh"
set -x
g++-13 -std=c++20 -O3 -DNDEBUG -fPIC -fopenmp -funroll-loops \
    -DKRATOS_SMP_OPENMP -DKRATOS_API_NO_DLL -DBOOST_UBLAS_MOVE_SEMANTICS \
    -Iapplications/ShellConstitutiveLawsApplication \
    -I"$KRATOS_SOURCE/kratos" \
    -I"$KRATOS_SOURCE/applications/StructuralMechanicsApplication" \
    -I"$KRATOS_SOURCE/applications/ConstitutiveLawsApplication" \
    -isystem "$KRATOS_SOURCE/external_libraries" \
    bench/task07a_native_probe.cpp -o "$TASK07A_STAGE/task07a_native_probe" \
    -L"$TASK07A_STAGE" -L"$KRATOS_INSTALL/libs" \
    -lKratosShellConstitutiveLawsCore -lKratosConstitutiveLawsCore -lKratosStructuralMechanicsCore -lKratosCore \
    -Wl,-rpath,"$TASK07A_STAGE:$KRATOS_INSTALL/libs"
ldd "$TASK07A_STAGE/task07a_native_probe"
sha256sum "$TASK07A_STAGE/task07a_native_probe"
