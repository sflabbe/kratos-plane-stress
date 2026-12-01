#!/usr/bin/env bash
# Task 04 runner inside Debian WSL2. Run from the WSL copy of this repo:
#   wsl bash scripts/run_scientific_qualification.sh
# Re-runs the Task 03b qualification and the 03b.1 coverage closure (regression
# check, with the corrected flow-angle diagnostic) and then the Task 04
# scientific qualification suite; everything is tee'd to
# results/scientific_qualification/test.log. Original 03b evidence at
# results/projected_qualification/ (top level) is left untouched; the 03b.1
# coverage-closure outputs are regenerated (explicitly authorized diagnostic
# correction of the flow-angle metric only).
set -uo pipefail
source "$(dirname "$0")/wsl_env.sh"
mkdir -p results/scientific_qualification results/projected_qualification/coverage_closure
{
    echo '$ python3 -u -m unittest -v tests.test_projected_qualification   # 03b regression'
    rc=0
    python3 -u -m unittest -v tests.test_projected_qualification || rc=$?
    echo "task03b_regression_exit=$rc"
    echo
    echo '$ python3 -u -m tests.test_projected_coverage_closure   # 03b.1 with corrected flow angles'
    qrc=0
    python3 -u -m tests.test_projected_coverage_closure || qrc=$?
    echo "coverage_closure_exit=$qrc"
    echo
    echo '$ python3 -u -m tests.test_scientific_qualification   # Task 04'
    src=0
    python3 -u -m tests.test_scientific_qualification || src=$?
    echo "scientific_qualification_exit=$src"
    if [ "$rc" -ne 0 ] || [ "$qrc" -ne 0 ] || [ "$src" -ne 0 ]; then
        exit 1
    fi
} 2>&1 | tee results/scientific_qualification/test.log
