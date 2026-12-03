#!/usr/bin/env bash
set -euo pipefail
source scripts/task07bb/environment.sh
out="$(realpath -m "${1:?supply output directory}")"
work="$(realpath -m "${2:?supply work directory}")"
mkdir -p "$out/logs" "$work/probe" "$work/final_environment"
export PYTHONPATH="$work/probe:$TASK07BB_REPO/.build/task06b/observer:$PYTHONPATH"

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
    printf '%s,%s,logs/%s.log\n' "$name" "$status" "$name" >> "$out/native_executions.csv"
    return "$status"
}

printf 'execution,exit_status,log\n' > "$out/native_executions.csv"
run environment python3 -m scripts.task07bc1.environment "$out"
run build_final_trace bash scripts/task07bc1/build_trace.sh "$work/probe"
run probe_library_resolution ldd "$work/probe/task07bc1_trace$(python3-config --extension-suffix)"
run element_campaign python3 -m scripts.task07bc1.campaign "$out"
run diagnostics python3 -m scripts.task07bc1.diagnostics "$out"
run drilling_campaign python3 -m scripts.task07bc1.drilling "$out"
run solver_controls python3 -m scripts.task07bc1.solver_controls "$out"
run environment_final python3 -m scripts.task07bc1.environment "$work/final_environment"
run production_integrity python3 -m scripts.task07bc1.environment --compare "$out" "$work/final_environment"
cat "$out/native_executions.csv"
