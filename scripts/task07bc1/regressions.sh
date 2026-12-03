#!/usr/bin/env bash
set -euo pipefail
source scripts/task07bb/environment.sh
out="$(realpath "${1:?supply output directory}")"
work="$(realpath -m "${2:?supply work directory}")"
section="$out/regression/section"
mkdir -p "$work" "$section/logs" "$out/logs" "$out/regression/material"
cp results/five_component_section_native/acceptance_metrics.json "$section/"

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
    printf '%s,%s,logs/%s.log\n' "$name" "$status" "$name"
}

material() (
    source scripts/task07a/environment.sh
    python3 -m scripts.task07a.qualify "$out/regression/material" --quick
)

if [[ "${3:-}" == material ]]; then
    run material_07a_qualified_env material | tee "$out/regression_material_retry.csv"
    awk -F, '$2 != 0 {fail=1} END {exit fail}' "$out/regression_material_retry.csv"
    exit
fi

{
    printf 'execution,exit_status,log\n'
    run native_install python3 scripts/task07bb/install_check.py
    run material_07a material
    run section_tangent python3 -m scripts.task07bb.campaign tangent "$section"
    run section_clone python3 -m scripts.task07bb.campaign clone "$section"
    run section_atomic python3 -m scripts.task07bb.probe "$section" --work "$work/atomic"
    run section_serialization python3 -m scripts.task07bb.serialization "$section"
    run canonical_examples python3 -m scripts.task07bb.examples "$section" --deck-root "$work/examples"
    run established_regression python3 -m scripts.task07bb.regression "$out/regression/established" \
        --work "$work/established" --groups stock,structural,contact
} > "$out/regression_executions.csv"
cat "$out/regression_executions.csv"
awk -F, 'NR > 1 && $2 != 0 {fail=1} END {exit fail}' "$out/regression_executions.csv"
