#!/usr/bin/env bash
# Sourceable WSL environment for the pinned Task 03a install. No caller-side variables.
REPO=/home/sebastian/task03a-kratos-v10.4.3/kratos-plane-stress
INST="$REPO/.build/install"
export PYTHONPATH="$INST:$INST/libs:$REPO"
export LD_LIBRARY_PATH="$INST/libs"
export OMP_NUM_THREADS=1 PYTHONNOUSERSITE=1
unset LD_PRELOAD
cd "$REPO"
