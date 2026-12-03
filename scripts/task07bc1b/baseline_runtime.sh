#!/usr/bin/env bash
set -euo pipefail
source scripts/task07bb/environment.sh
out="$(realpath "${1:?supply the evidence directory}")"
work="$(realpath -m "${2:?supply the scratch directory}")"
export PYTHONPATH="$work/observer:$TASK07BB_REPO/.build/task06b/observer:$PYTHONPATH"
export TASK07BC1B_OVERLAY="$KRATOS_INSTALL/libs" TASK07BC1B_BASELINE_MAP="$out/baseline_mapped_before.json"
mkdir -p "$out/runtime"
printf 'execution,exit_status,log\n' > "$out/baseline_runtime_executions.csv"

run() {
    local name="$1" module="$2" comparison="$3"
    shift 3
    local case_out="$work/baseline_mapped_replay/$name" log="logs/pinned_$name.log"
    {
        printf '$'
        printf ' %q' python3 -m scripts.task07bc1b.runtime "$module" "$case_out" "$@"
        printf '\n'
        python3 -m scripts.task07bc1b.runtime "$module" "$case_out" "$@"
        cmp "$case_out/$comparison" "$out/baseline_native/$name/$comparison"
        printf '\nexit_status=0\n'
    } > "$out/$log" 2>&1
    cp "$case_out/mapped_libraries.json" "$out/runtime/pinned_$name.json"
    printf '%s,0,%s\n' "$name" "$log" | tee -a "$out/baseline_runtime_executions.csv"
}

for case in S01_elastic S01_plain S01_legacy S03_coupled_bending_shear S03_subdivided S05_fail_fast; do
    run "$case" scripts.task07bc1.solver_controls free_dof_solver_controls.csv --case "$case"
done
run D04 scripts.task07bc1.drilling drilling_native_fd.csv --case D04
run rank scripts.task07bc1.diagnostics enhanced_near_singular_native.csv
run P05 scripts.task07bc1.campaign condensed_tangent_comparison.csv --case P05
