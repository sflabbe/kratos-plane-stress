#!/usr/bin/env bash
# Sourceable WSL environment for the pinned Kratos v10.4.3 optimized install.
# usage (inside Debian WSL2): source /mnt/c/Users/sflab/kratos-plane-stress/scripts/task06a/wsl_env.sh [baseline]
REPO=/home/sebastian/task03a-kratos-v10.4.3/kratos-plane-stress
if [ "${1:-optimized}" = "baseline" ]; then
  INST="$REPO/.build/install-task05b-baseline"
else
  INST="$REPO/.build/install"
fi
export PYTHONPATH="$INST:$INST/libs:$REPO"
export LD_LIBRARY_PATH="$INST/libs"
export OMP_NUM_THREADS=1 PYTHONNOUSERSITE=1
unset LD_PRELOAD
export KRATOS_INSTALL="$INST"
export REPO=/home/sebastian/task03a-kratos-v10.4.3/kratos-plane-stress
cd "$REPO"
