#!/usr/bin/env bash
set -euo pipefail
source scripts/task07bb/environment.sh
out="$(realpath -m "${1:?supply an evidence directory}")"
work="$(realpath -m "${2:?supply a scratch directory with the built overlays}")"
mkdir -p "$out/logs" "$work/data" "$out/runtime"
observer="$work/observer"
baseline_map="$out/baseline_mapped_before.json"

run() {
    local name="$1" overlay="$2" module="$3" status=0
    shift 3
    local execution="$work/data/$name"
    mkdir -p "$execution"
    (
        export TASK07BC1B_OVERLAY="$overlay" TASK07BC1B_BASELINE_MAP="$baseline_map"
        export PYTHONPATH="$overlay:$observer:$TASK07BB_REPO/.build/task06b/observer:$PYTHONPATH"
        export LD_LIBRARY_PATH="$overlay:$LD_LIBRARY_PATH"
        printf '$'
        printf ' %q' python3 -m scripts.task07bc1b.runtime "$module" "$execution" "$@"
        printf '\n'
        python3 -m scripts.task07bc1b.runtime "$module" "$execution" "$@"
    ) > "$out/logs/$name.log" 2>&1 || status=$?
    printf '\nexit_status=%s\n' "$status" >> "$out/logs/$name.log"
    printf '%s,%s,logs/%s.log\n' "$name" "$status" "$name" | tee -a "$out/experimental_executions.csv"
    if [[ -f "$execution/mapped_libraries.json" ]]; then
        mv "$execution/mapped_libraries.json" "$out/runtime/$name.json"
    fi
}

printf 'execution,exit_status,log\n' > "$out/experimental_executions.csv"
overlay="$work/experimental"
run campaign "$overlay" scripts.task07bc1b.campaign
run campaign-rank "$overlay" scripts.task07bc1b.campaign --group rank
run campaign-replicas "$overlay" scripts.task07bc1b.campaign --group replicas
run campaign-cost "$overlay" scripts.task07bc1b.campaign --group cost
run solver "$overlay" scripts.task07bc1b.solver
run lifecycle "$overlay" scripts.task07bc1b.lifecycle
run faults "$work/fault_overlay" scripts.task07bc1b.faults
awk -F, 'NR > 1 && $2 != 0 {fail=1} END {exit fail}' "$out/experimental_executions.csv"
