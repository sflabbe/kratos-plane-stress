# Source in Debian WSL before building or running Task 07b-B.
# The git working tree is shared with Windows; the pinned Kratos source, build
# tree and stock install live on the Linux filesystem.
TASK07BB_REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
KRATOS_SOURCE="${KRATOS_SOURCE:-/home/sebastian/task03a-kratos-v10.4.3/Kratos}"
KRATOS_ROOT="${KRATOS_ROOT:-/home/sebastian/task03a-kratos-v10.4.3/kratos-plane-stress}"
KRATOS_INSTALL="${KRATOS_INSTALL:-$KRATOS_ROOT/.build/install}"
KRATOS_BUILD="${KRATOS_BUILD:-$KRATOS_ROOT/.build/build}"
TASK07BB_STAGE="${TASK07BB_STAGE:-/tmp/kratos-task07bb-stage}"
export TASK07BB_REPO KRATOS_SOURCE KRATOS_ROOT KRATOS_INSTALL KRATOS_BUILD TASK07BB_STAGE
export PYTHONPATH="$TASK07BB_STAGE:$KRATOS_INSTALL:$KRATOS_INSTALL/libs:$TASK07BB_REPO:$TASK07BB_REPO/scripts/task06a"
export LD_LIBRARY_PATH="$TASK07BB_STAGE:$KRATOS_INSTALL/libs"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
unset LD_PRELOAD
cd "$TASK07BB_REPO"
