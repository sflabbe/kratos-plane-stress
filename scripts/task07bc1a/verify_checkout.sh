#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
out="$(realpath -m "${1:?supply evidence directory}")"
source scripts/task07bb/environment.sh
python3 - "$out" <<'PY'
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

from scripts.task07bb.portable import TEXT_SUFFIXES, digests, write

TEXT_SUFFIXES.update({".cpp", ".h", ".hpp"})
out = Path(sys.argv[1])
checkout = Path(os.environ["KRATOS_SOURCE"])
reference = json.loads((out/"kratos_revision_inventory.json").read_text())[0]


def git(*args):
    return subprocess.check_output(["git", "--no-optional-locks", "-C", str(checkout), *args])


head = git("rev-parse", "HEAD").decode().strip()
assert head == reference["revision"]
findings = {}
for entry in reference["files"]:
    filename = entry["path"]
    git_bytes = git("show", f"HEAD:{filename}")
    expected = entry["sha256"]
    assert hashlib.sha256(git_bytes).hexdigest() == expected, filename
    actual = digests(checkout/filename)
    findings[filename] = {"expected_raw_sha256": expected, "working_tree": actual,
                          "raw_match": actual["raw_sha256"] == expected}
write(out/"pinned_checkout_fingerprints.json", {
    "head": head, "git_status": git("status", "--short", "--branch").decode().splitlines(),
    "files": findings,
})
assert all(row["raw_match"] for row in findings.values())
print(f"Verified {len(findings)} pinned working-tree source files against remote Git blobs")
PY
