#!/usr/bin/env bash
set -euo pipefail
source scripts/task07ba/native_env.sh
mode=$1
out=$(realpath "$2")
log="$out/$mode.log"
{
    printf 'Command: python3 -u -m scripts.task07ba.run %q %q\n' "$mode" "$out"
    printf 'Working directory: %s\n' "$PWD"
    rc=0
    python3 -u -m scripts.task07ba.run "$mode" "$out" || rc=$?
    printf 'Exit status: %d\n' "$rc"
    exit "$rc"
} >"$log" 2>&1
