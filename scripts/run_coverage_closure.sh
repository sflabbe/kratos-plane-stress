#!/usr/bin/env bash
# Task 03b.1 runner inside Debian WSL2. Run from the WSL copy of this repo:
#   wsl bash scripts/run_coverage_closure.sh
# Re-runs the original Task 03b qualification suite (regression check) and the
# supplemental coverage-closure suite; everything is tee'd to
# results/projected_qualification/coverage_closure/test.log. The original
# results/projected_qualification/test.log from Task 03b is left untouched.
set -uo pipefail
source "$(dirname "$0")/wsl_env.sh"
mkdir -p results/projected_qualification/coverage_closure
{
    echo '$ python3 -u -m unittest -v tests.test_projected_qualification   # original 03b regression'
    rc=0
    python3 -u -m unittest -v tests.test_projected_qualification || rc=$?
    echo "task03b_regression_exit=$rc"
    echo
    echo '$ python3 -u -m tests.test_projected_coverage_closure'
    qrc=0
    python3 -u -m tests.test_projected_coverage_closure || qrc=$?
    echo "coverage_closure_exit=$qrc"
    if [ "$rc" -ne 0 ] || [ "$qrc" -ne 0 ]; then
        exit 1
    fi
} 2>&1 | tee results/projected_qualification/coverage_closure/test.log
