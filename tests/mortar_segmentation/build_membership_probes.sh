#!/usr/bin/env bash
# Compile each inline membership path with the same Release settings.
set -euo pipefail

root=$(realpath "${1:?Pass the pinned build root}")
work=$(realpath "${2:?Pass the qualification work directory}")
ws=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
libs="$root/kratos-plane-stress/.build/install/libs"
flags=(-std=c++20 -O3 -DNDEBUG -fopenmp -DBOOST_UBLAS_MOVE_SEMANTICS -DKRATOS_SMP_OPENMP)
link=(-L"$libs" -Wl,-rpath,"$libs" -lKratosCore)

build() {
    local mode=$1 src=$2
    local includes=(-I"$src/kratos" -I"$src/external_libraries"
        -I"$src/external_libraries/delaunator-cpp/include" -I"$src/external_libraries/tinyexpr")
    "${CXX:-g++-13}" "${flags[@]}" "${includes[@]}" \
        "$ws/tests/mortar_segmentation/projected_quad_membership.cpp" "${link[@]}" -o "$work/membership-$mode"
    if [[ "$mode" == stock ]]; then
        "${CXX:-g++-13}" "${flags[@]}" "${includes[@]}" \
            "$ws/tests/mortar_segmentation/reproduce_quad_inverse.cpp" "${link[@]}" -o "$work/reproduce-quad-inverse"
    fi
}
pids=()
for entry in "stock:$work/reference" "B2:$work/B2" "AB:$root/g01c/review" "AB2:$work/AB2"; do
    build "${entry%%:*}" "${entry#*:}" &
    pids+=("$!")
done
status=0
for pid in "${pids[@]}"; do wait "$pid" || status=$?; done
exit "$status"
