#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/environment.sh"
out="$(realpath -m "${1:?supply a new evidence directory}")"
mkdir "$out"
records="$out/processes.tsv"
printf 'case\texit\tcwd\targv\n' > "$records"

run() {
    local name="$1" rc=0
    shift
    (printf 'cwd=%s\nargv=' "$PWD"; printf '%q ' "$@"; printf '\n'; "$@") > "$out/$name.log" 2>&1 || rc=$?
    printf 'exit=%s\n' "$rc" >> "$out/$name.log"
    printf '%s\t%s\t%s\t' "$name" "$rc" "$PWD" >> "$records"
    printf '%q ' "$@" >> "$records"
    printf '\n' >> "$records"
}

run native_install python3 -u scripts/check_native_install.py "$KRATOS_INSTALL"
run task06a_section python3 -u scripts/task06a/section_verify.py "$out"
run task06a_element python3 -u scripts/task06a/element_verify.py "$out"
run task06a_examples python3 -u scripts/task06a/run_examples.py "$out"
run native_constitutive python3 -u -m unittest -v tests.test_native tests.test_reference tests.test_canonical_native tests.test_canonical_inputs
run qualification python3 -u -m unittest -v tests.test_projected_qualification tests.test_projected_coverage_closure tests.test_scientific_qualification
run fused_contracts python3 -u -m unittest -v tests.test_projected_combined_response tests.test_projected_task05b_contracts
cat "$records"
