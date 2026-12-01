#!/usr/bin/env bash
# Task 03b runner inside Debian WSL2. Run from the WSL copy of this repo:
#   wsl bash -lc 'bash ~/task03a-kratos-v10.4.3/kratos-plane-stress/scripts/run_projected_qualification.sh'
set -uo pipefail
cd "$(dirname "$0")/.."
root="$HOME/task03a-kratos-v10.4.3"
inst="$root/kratos-plane-stress/.build/install"
export PYTHONPATH="$inst:$inst/libs:$PWD"
export LD_LIBRARY_PATH="$inst/libs"
export OMP_NUM_THREADS=1 PYTHONNOUSERSITE=1
unset LD_PRELOAD
mkdir -p results/projected_qualification
{
    echo '$ python3 -u scripts/check_native_install.py .build/install'
    python3 -u scripts/check_native_install.py .build/install || exit 1
    echo
    echo '$ python3 -u -m unittest -v tests.test_native tests.test_canonical_native tests.test_reference'
    rc=0
    python3 -u -m unittest -v tests.test_native tests.test_canonical_native tests.test_reference || rc=$?
    echo "native_and_reference_exit=$rc"
    echo
    echo '$ python3 -u -m tests.test_projected_qualification'
    qrc=0
    python3 -u -m tests.test_projected_qualification || qrc=$?
    echo "projected_qualification_exit=$qrc"
    if [ "$rc" -ne 0 ] || [ "$qrc" -ne 0 ]; then
        exit 1
    fi
} 2>&1 | tee results/projected_qualification/test.log
