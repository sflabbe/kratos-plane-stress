#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
out="$(realpath -m "${1:?supply evidence directory}")"
work="$(realpath -m "${2:?supply scratch directory}")"
mkdir -p "$out/logs" "$work" "$work/environment_before" "$work/environment_after"
source scripts/task07bb/environment.sh
probe="$work/probe"
observer="$TASK07BB_REPO/.build/task06b/observer"
suffix="$(python3-config --extension-suffix)"
export PYTHONPATH="$probe:$observer:$PYTHONPATH"

run() {
    local name="$1" status=0
    shift
    {
        printf '$'
        printf ' %q' "$@"
        printf '\n'
        "$@" || status=$?
        printf '\nexit_status=%s\n' "$status"
    } > "$out/logs/$name.log" 2>&1
    printf '%s,%s,logs/%s.log\n' "$name" "$status" "$name" | tee -a "$out/native_executions.csv"
    return "$status"
}

material() (
    source scripts/task07a/environment.sh
    python3 -m scripts.task07a.qualify "$work/material" --quick
)

printf 'execution,exit_status,log\n' > "$out/native_executions.csv"
run environment_before python3 -m scripts.task07bc1.environment "$work/environment_before"
if [[ ! -f "$observer/task06b_newton$suffix" || ! -f "$observer/task06a1_trace$suffix" ]]; then
    observer="$work/observer"
    export PYTHONPATH="$probe:$observer:$PYTHONPATH"
    run build_observer bash scripts/task06b/build_observer.sh "$observer"
fi
run build_trace bash scripts/task07bc1/build_trace.sh "$probe"
run observer_fingerprints sha256sum "$probe/task07bc1_trace$suffix" "$observer/task06b_newton$suffix" \
    "$observer/task06a1_trace$suffix" scripts/task07bc1/native_trace.cpp scripts/task06b/newton.cpp scripts/task06a1/trace.cpp
run observer_resolution ldd "$probe/task07bc1_trace$suffix"
run loaded_libraries_before python3 -m scripts.task07bc1a.runtime_inventory "$work/mapped_before.json"
for case in S01_elastic S01_plain S01_legacy S03_coupled_bending_shear S03_subdivided S05_fail_fast; do
    mkdir -p "$work/$case"
    run "$case" python3 -m scripts.task07bc1.solver_controls "$work/$case" --case "$case" || true
done
mkdir -p "$work/D04" "$work/rank" "$work/P05" "$work/material" "$work/section"
cp results/five_component_section_native/acceptance_metrics.json "$work/section/"
run D04 python3 -m scripts.task07bc1.drilling "$work/D04" --case D04 || true
run rank python3 -c 'from pathlib import Path; import sys; from scripts.task07bc1.diagnostics import Evidence, near_singular; e=Evidence(); near_singular(e); e.flush(Path(sys.argv[1]))' "$work/rank" || true
run material_tangent material || true
run section_tangent python3 -m scripts.task07bb.campaign tangent "$work/section" || true
run section_atomic python3 -m scripts.task07bb.probe "$work/section" --work "$work/atomic" || true
run P05 python3 -m scripts.task07bc1.campaign "$work/P05" --case P05 || true
run loaded_libraries_after python3 -m scripts.task07bc1a.runtime_inventory "$work/mapped_after.json"
run mapped_library_integrity cmp "$work/mapped_before.json" "$work/mapped_after.json"
run environment_after python3 -m scripts.task07bc1.environment "$work/environment_after"
run production_integrity python3 -m scripts.task07bc1.environment --compare "$work/environment_before" "$work/environment_after"
