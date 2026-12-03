#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
repo="$PWD"
out="$(realpath -m "${1:?supply evidence directory}")"
work="$(realpath -m "${2:?supply scratch directory}")"
mkdir -p "$out/logs" "$out/native/C02_C" "$work"
source scripts/task07bb/environment.sh
export PYTHONPATH="$PYTHONPATH:$repo/scripts/task06b:$repo/.build/task06b/observer:$repo/.build/taskc01b/observer"
{
    echo '$ python3 -m scripts.taskc02.lifecycle status_control'
    python3 -m scripts.taskc02.lifecycle status_control "$out/native/C02_C/status_control.json"
    python3 - <<'PY'
from importlib.util import find_spec
from shutil import which
print("OpenSees executable:", which("OpenSees") or "UNAVAILABLE")
print("OpenSeesPy:", "available" if find_spec("openseespy") else "UNAVAILABLE")
PY
} > "$out/logs/C02_status_and_peer_install.log" 2>&1

cp -a examples/contact_structural_mechanics/contact_qualification/c_material_projected/. "$work/"
cd "$work"
{
    echo '$ bash scripts/taskc01b/environment.sh G python3 -X faulthandler -u -m scripts.taskc02.lifecycle guarded'
    status=0
    bash "$repo/scripts/taskc01b/environment.sh" G bash -c '
        cd "$1"
        export PYTHONPATH="$PYTHONPATH:$REPO/scripts/task06b:$REPO/.build/task06b/observer:$REPO/.build/taskc01b/observer"
        sha256sum "$C01B_AB2" "$KRATOS_INSTALL/libs/libKratosCore.so"
        exec python3 -X faulthandler -u -m scripts.taskc02.lifecycle guarded "$2"
    ' bash "$work" "$out/native/C02_C/material_projected_guarded.json" || status=$?
    printf '\nexit_status=%s\n' "$status"
    test "$status" -eq 2
} > "$out/logs/C02_material_projected_guarded.log" 2>&1
