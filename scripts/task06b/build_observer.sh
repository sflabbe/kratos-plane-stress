#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/../task06a1/environment.sh"
output="$(realpath -m "${1:?supply a build directory}")"
bash scripts/task06a1/build_trace.sh "$output"
suffix="$(python3-config --extension-suffix)"
set -x
g++-13 -std=c++20 -O2 -DNDEBUG -shared -fPIC -fopenmp \
    $(python3-config --includes) \
    -I"$KRATOS_SOURCE/kratos" -I"$KRATOS_SOURCE/external_libraries" \
    -I"$KRATOS_SOURCE/external_libraries/pybind11/include" \
    scripts/task06b/newton.cpp -L"$KRATOS_INSTALL/libs" -lKratosCore \
    -o "$output/task06b_newton$suffix"
