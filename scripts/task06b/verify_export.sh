#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/../task06a1/environment.sh"
archive="$(realpath "${1:?supply the portable ZIP}")"
build="$(realpath "${2:?supply the Task 06b build directory}")"
scratch="$(mktemp -d "$build/export-check.XXXXXX")"
python3 -m zipfile -e "$archive" "$scratch"
cd "$scratch"
export REPO="$scratch"
export PYTHONPATH="$KRATOS_INSTALL:$KRATOS_INSTALL/libs:$scratch:$scratch/scripts/task06a"
mkdir "$scratch/reproduced"
bash scripts/task06b/run_campaign.sh canonical "$scratch/reproduced" "$scratch/reproduced"
python3 -u scripts/task06b/run.py linear "$scratch/reproduced" \
    --observer "$build/observer" --work-json "$scratch/reproduced/runs" > "$scratch/reproduced/linear.log" 2>&1
python3 - "$build/campaign" "$scratch/reproduced/runs" <<'PY'
import json
import sys
from pathlib import Path

original, reproduced = map(Path, sys.argv[1:])
files = sorted(reproduced.glob("primary_*.json"))
assert len(files) == 48
for f in files:
    actual = json.loads(f.read_text())
    expected = json.loads((original / f.name).read_text())
    assert actual["runs"][0]["status"] == expected["runs"][0]["status"] == "accepted", f
    for key in actual.keys() - {"runs"}:
        assert actual[key] == expected[key], (f, key)
print("Export-only rerun verified numerical identity in all 48 primary histories.")
PY
