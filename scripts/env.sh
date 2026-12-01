#!/usr/bin/env bash
# Source this file in the same Python environment used for compilation.
_shell_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export PYTHONPATH="$_shell_root/.build/install:$_shell_root/.build/install/libs:$_shell_root${PYTHONPATH:+:$PYTHONPATH}"
export LD_LIBRARY_PATH="$_shell_root/.build/install/libs${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
unset _shell_root
