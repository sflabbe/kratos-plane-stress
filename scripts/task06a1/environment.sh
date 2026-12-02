# Source in Debian WSL. The checkout and installed libraries are read-only inputs.
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
KRATOS_SOURCE="${KRATOS_SOURCE:-/home/sebastian/task03a-kratos-v10.4.3/Kratos}"
KRATOS_INSTALL="${KRATOS_INSTALL:-/home/sebastian/task03a-kratos-v10.4.3/kratos-plane-stress/.build/install}"
export REPO KRATOS_SOURCE KRATOS_INSTALL
export PYTHONPATH="$KRATOS_INSTALL:$KRATOS_INSTALL/libs:$REPO:$REPO/scripts/task06a"
export LD_LIBRARY_PATH="$KRATOS_INSTALL/libs"
export OMP_NUM_THREADS=1 PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
unset LD_PRELOAD
cd "$REPO"
