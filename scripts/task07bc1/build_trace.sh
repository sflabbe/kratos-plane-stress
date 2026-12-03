#!/usr/bin/env bash
set -euo pipefail
source scripts/task07bb/environment.sh
work="$(realpath -m "${1:?supply work directory}")"
mkdir -p "$work"
set -x
g++-13 -std=c++20 -O2 -DNDEBUG -shared -fPIC -fopenmp \
    $(python3-config --includes) \
    -I"$KRATOS_SOURCE/kratos" -I"$KRATOS_SOURCE/external_libraries" \
    -I"$KRATOS_SOURCE/external_libraries/pybind11/include" \
    -I"$KRATOS_SOURCE/applications/StructuralMechanicsApplication" \
    scripts/task07bc1/native_trace.cpp -L"$KRATOS_INSTALL/libs" -lKratosStructuralMechanicsCore -lKratosCore \
    -o "$work/task07bc1_trace$(python3-config --extension-suffix)"
