#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/environment.sh"
out="$(realpath "${1:?supply the coverage output after regression.sh}")"
build="$(realpath -m "${2:?supply a build directory}")"
[[ -f "$out/regression/processes.tsv" ]]
records="$out/processes.tsv"
set -o noclobber
printf 'case\texit\tcwd\targv\n' > "$records"

run() {
    local name="$1" log="$2" rc=0
    shift 2
    (printf 'cwd=%s\nargv=' "$PWD"; printf '%q ' "$@"; printf '\n'; "$@") > "$log" 2>&1 || rc=$?
    printf 'exit=%s\n' "$rc" >> "$log"
    printf '%s\t%s\t%s\t' "$name" "$rc" "$PWD" >> "$records"
    printf '%q ' "$@" >> "$records"
    printf '\n' >> "$records"
    printf '%s exit=%s\n' "$name" "$rc"
    return "$rc"
}

run provenance "$out/provenance.log" python3 -u scripts/task06a1/metadata.py "$out"
run native_observer_build "$out/native_observer_build.log" bash scripts/task06a1/build_trace.sh "$build"
run section_tangent "$out/section_tangent.log" python3 -u scripts/task06a1/section.py "$out"
run elastic "$out/elastic.log" python3 -u scripts/task06a1/elastic.py "$out"
run dimensional_resultants "$out/dimensional_resultants.log" python3 -u scripts/task06a1/resultants.py "$out"
run history "$out/history.log" python3 -u scripts/task06a1/history.py "$out" "$build"
deck=examples/structural_mechanics/modern_shell_coverage/rigid_motion.json
mkdir -p "$out/examples"
work="$(mktemp -d)"
rotation_status=0
for family in CSDSG3 MITC4; do
    mkdir "$work/$family"
    run "${family}_rigid_motion" "$out/examples/${family}_rigid_motion.log" \
        python3 -u scripts/task06a1/rotation.py "$work/$family" "$build" "$deck" "$family" || rotation_status=$?
done
for csv in rigid_motion_checks rotation_refinement rotation_covariance; do
    { cat "$work/CSDSG3/$csv.csv"; tail -n +2 "$work/MITC4/$csv.csv"; } >| "$out/$csv.csv"
done
exit "$rotation_status"
