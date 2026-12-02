#!/usr/bin/env bash
set -euo pipefail
source scripts/task07ba/native_env.sh
if [[ $# -eq 1 ]]; then
    exec > "$1" 2>&1
    trap 'printf "Exit status: %d\n" "$?"' EXIT
fi
mkdir -p .build/task07ba
suffix="$(python3-config --extension-suffix)"
set -x
g++-13 -std=c++20 -O2 -DNDEBUG -shared -fPIC -fopenmp \
    $(python3-config --includes) -I"$KRATOS_SOURCE/kratos" \
    -I"$KRATOS_SOURCE/external_libraries" -I"$KRATOS_SOURCE/external_libraries/pybind11/include" \
    scripts/task07ba/element_probe.cpp -L"$KRATOS_INSTALL/libs" -lKratosCore \
    -o ".build/task07ba/task07ba_element_probe$suffix"
