#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
out="$(realpath -m "${1:?supply evidence directory}")"
mkdir -p "$out/logs"
source scripts/task07bb/environment.sh
export PYTHONPATH="$TASK07BB_REPO/.build/task07bc1a/native/probe:$TASK07BB_REPO/.build/task06b/observer:$PYTHONPATH"
{
    echo '$ python3 -m scripts.task07bc1a.replicas <out> --native .build/task07bc1a/native'
    status=0
    python3 -m scripts.task07bc1a.replicas "$out" --native .build/task07bc1a/native || status=$?
    printf '\nexit_status=%s\n' "$status"
    exit "$status"
} > "$out/logs/replicas.log" 2>&1
