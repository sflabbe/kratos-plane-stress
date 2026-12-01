#!/usr/bin/env bash
# Compile instrumented copies alongside an existing pinned Release installation.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source_dir="$(realpath "${1:?Pass the pinned Kratos source directory}")"
install="$(realpath "${2:?Pass the Task 03a installation directory}")"
work_root="${3:?Pass a directory for experiment executables and traces}"
mkdir -p "$work_root"
work_root="$(realpath "$work_root")"
test "$(git -C "$source_dir" rev-parse HEAD)" = 96bad120e292818e24589cb5edc5a1237c89c550
test -z "$(git -C "$source_dir" status --porcelain)"

for mode in stock duplicates parallel jacobian duplicates_parallel; do
    work="$work_root/$mode"
    python3 "$here/trace_experiment.py" "$source_dir" "$work" "$here/mortar_segmentation.cpp" "$mode"
    flags=(-std=c++20 -O3 -DNDEBUG -fopenmp -DBOOST_UBLAS_MOVE_SEMANTICS -DKRATOS_SMP_OPENMP
           -I"$work" -I"$source_dir/kratos" -I"$source_dir/external_libraries"
           -I"$source_dir/external_libraries/delaunator-cpp/include" -I"$source_dir/external_libraries/tinyexpr")
    "${CXX:-g++-13}" "${flags[@]}" "$work/exact_mortar_segmentation_utility.cpp" "$work/trace.cpp" -L"$install/libs" -Wl,-rpath,"$install/libs" -lKratosCore -o "$work/trace"
    status=0
    OMP_NUM_THREADS=1 "$work/trace" "$work_root/trace-$mode.csv" > "$work_root/trace-$mode.log" 2>&1 || status=$?
    printf 'Diagnostic exit code (%s): %s\n' "$mode" "$status"
    test "$status" -le 1
done
