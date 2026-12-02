#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/../task06a1/environment.sh"
out="$(realpath -m "${2:-results/structural_benchmarks}")"
build="$(realpath -m "${3:-.build/task06b}")"
mkdir -p "$out" "$build"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

run() {
    local name="$1" rc=0
    shift
    { printf 'cwd=%s\nargv=' "$PWD"; printf '%q ' "$@"; printf '\n'; "$@"; } \
        > "$out/$name.log" 2>&1 || rc=$?
    printf 'exit=%s\n' "$rc" >> "$out/$name.log"
    printf '%s exit=%s\n' "$name" "$rc"
    return "$rc"
}

case "${1:?select baseline, prepare, a campaign, canonical, package or export}" in
    baseline)
        if [[ ! -f "$out/regression/processes.tsv" ]]; then
            run baseline_06a bash scripts/task06a1/regression.sh "$out/regression"
        fi
        mkdir -p "$out/baseline_06a1/regression"
        cp "$out/regression/processes.tsv" "$out/regression/section_plastic_comparison.csv" \
            "$out/baseline_06a1/regression/"
        run baseline_06a1 bash scripts/task06a1/supplement.sh "$out/baseline_06a1" "$build/baseline_observer"
        ;;
    prepare)
        run definitions python3 -u scripts/task06b/run.py definitions "$out"
        run provenance python3 -u scripts/task06b/run.py provenance "$out"
        run generate python3 -u scripts/task06b/generate.py
        run observer_build bash scripts/task06b/build_observer.sh "$build/observer"
        ;;
    provenance)
        run provenance python3 -u scripts/task06b/run.py provenance "$out"
        ;;
    linear|refinement|spatial_fine|corotational|timing)
        prefix=()
        if [[ "$1" == timing ]]; then
            cpu="$(python3 -c 'import os; print(min(os.sched_getaffinity(0)))')"
            prefix=(taskset -c "$cpu")
        fi
        run "$1" "${prefix[@]}" python3 -u scripts/task06b/run.py "$1" "$out" \
            --observer "$build/observer" --work-json "$build/campaign"
        ;;
    canonical)
        run canonical python3 -u scripts/task06b/run.py canonical "$out"
        ;;
    package)
        run test python3 -u scripts/task06b/package.py assemble "$out" "$build/campaign"
        python3 -u scripts/task06b/package.py manifest "$out" "$build/campaign"
        ;;
    export)
        archive="$build/task06b-portable-evidence.zip"
        python3 -u scripts/task06b/package.py archive "$out" "$archive"
        run export_reproduction bash scripts/task06b/verify_export.sh "$archive" "$build"
        python3 -u scripts/task06b/package.py manifest "$out" "$build/campaign"
        python3 -u scripts/task06b/package.py archive "$out" "$archive"
        ;;
esac
