#!/usr/bin/env bash
set -euo pipefail
source scripts/task07ba/native_env.sh
out=$(realpath -m "$1")
test ! -e "$out"
mkdir -p "$out"
evidence=results/five_component_section_design
cp "$evidence"/{acceptance_metrics.json,shell_interface_audit.json,reference_sources.md,work_conjugacy_derivation.md,candidate_model_definitions.json,model_selection_matrix.json,proposed_native_interface.md,REPRODUCE.md} "$out/"
git --no-optional-locks status --short --branch > "$out/git_status_initial.txt"
bash scripts/task07ba/snapshot_sources.sh .build/task07ba/sources > "$out/upstream_sources.log"
bash scripts/task07ba/run_campaign.sh material "$out"
bash scripts/task07ba/run_elements.sh "$out"
{
    printf 'Command: python3 -m scripts.task07ba.plot %q\n' "$out"
    printf 'Working directory: %s\n' "$PWD"
    rc=0
    python3 -m scripts.task07ba.plot "$out" || rc=$?
    printf 'Exit status: %d\n' "$rc"
    exit "$rc"
} >"$out/figures.log" 2>&1
git --no-optional-locks status --short --branch > "$out/git_status_final.txt"
