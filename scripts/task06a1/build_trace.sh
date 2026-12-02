#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/environment.sh"
output="${1:?supply a build directory}"
mkdir -p "$output"
suffix="$(python3-config --extension-suffix)"
set -x
g++-13 -std=c++20 -O2 -DNDEBUG -shared -fPIC -fopenmp \
    $(python3-config --includes) \
    -I"$KRATOS_SOURCE/kratos" -I"$KRATOS_SOURCE/external_libraries" \
    -I"$KRATOS_SOURCE/external_libraries/pybind11/include" \
    -I"$KRATOS_SOURCE/applications/StructuralMechanicsApplication" \
    scripts/task06a1/trace.cpp -L"$KRATOS_INSTALL/libs" -lKratosStructuralMechanicsCore -lKratosCore \
    -o "$output/task06a1_trace$suffix"
