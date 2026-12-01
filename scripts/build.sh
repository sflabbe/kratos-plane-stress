#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source_dir="${1:?Usage: scripts/build.sh /path/to/Kratos}"
source_dir="$(cd "$source_dir" && pwd)"
expected=96bad120e292818e24589cb5edc5a1237c89c550
[[ "$(git -C "$source_dir" rev-parse HEAD)" == "$expected" ]] || { echo "Expected Kratos v10.4.3 ($expected)" >&2; exit 1; }
[[ -z "$(git -C "$source_dir" status --porcelain)" ]] || { echo 'Use a clean upstream checkout' >&2; exit 1; }
# Kratos queries Git in CMake's process directory when stamping its version.
export GIT_DIR="$(git -C "$source_dir" rev-parse --absolute-git-dir)"
export GIT_WORK_TREE="$source_dir"
export KRATOS_APPLICATIONS="$source_dir/applications/LinearSolversApplication;$source_dir/applications/StructuralMechanicsApplication;$source_dir/applications/ConstitutiveLawsApplication;$root/applications/ShellConstitutiveLawsApplication;"
if [[ "${BUILD_SHELL_CONTACT:-0}" == "1" ]]; then
  export KRATOS_APPLICATIONS="${KRATOS_APPLICATIONS}$source_dir/applications/ContactStructuralMechanicsApplication;$root/applications/ShellContactApplication;"
fi
export KRATOS_SOURCE="$source_dir"
export KRATOS_BUILD="$root/.build/build"
export KRATOS_BUILD_TYPE=Release
export PYTHON_EXECUTABLE="$(command -v "${PYTHON:-python3}")"
export KRATOS_SHARED_MEMORY_PARALLELIZATION=OpenMP
export KRATOS_INSTALL_PYTHON_USING_LINKS=OFF
cmake -S "$source_dir" -B "$KRATOS_BUILD" \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$root/.build/install" \
  -DPYTHON_EXECUTABLE="$PYTHON_EXECUTABLE" -DKRATOS_BUILD_TESTING=OFF \
  -DINSTALL_RUNKRATOS=OFF -DINSTALL_PYTHON_USING_LINKS=OFF \
  -DKRATOS_SHARED_MEMORY_PARALLELIZATION=OpenMP -DUSE_MPI=OFF -DUSE_EIGEN_MKL=OFF
cmake --build "$KRATOS_BUILD" --target install --parallel "${JOBS:-4}"
