#!/usr/bin/env bash
set -euo pipefail
source scripts/task07bb/environment.sh
phase="${1:?supply preflight, baseline, build, candidate, structure, cost, regressions or final}"
out="$(realpath -m "${2:-results/mitc4_drilling_stabilization}")"
work="$(realpath -m "${3:-.build/task07bc1c}")"
b="$(realpath "${TASK07BC1C_B_WORK:-.build/task07bc1b}")"
c="$work/overlay"
archive="$TASK07BB_REPO/results/mitc4_eas_local_equilibrium"
observer="$b/observer"
mkdir -p "$out/logs" "$out/runtime" "$work/data"
export PYTHONPATH="$observer:$TASK07BB_REPO/.build/task06b/observer:$PYTHONPATH"
export PYTHONFAULTHANDLER=1
export PYTHONFAULTHANDLER=1

run() {
    local name="$1" status=0
    shift
    if [[ -f "$out/logs/$name.log" && ! -f "$out/logs/${name}_initial_attempt.log" ]] &&
       ! grep -Fxq 'exit_status=0' "$out/logs/$name.log"; then
        cp "$out/logs/$name.log" "$out/logs/${name}_initial_attempt.log"
    fi
    {
        printf '$'
        printf ' %q' "$@"
        printf '\n'
        "$@" || status=$?
        printf '\nexit_status=%s\n' "$status"
    } > "$out/logs/$name.log" 2>&1
    printf '%s,%s,logs/%s.log\n' "$name" "$status" "$name" | tee -a "$out/${phase}_executions.csv"
    return "$status"
}

overlay() (
    local library="$1" module="$2" data="$3"
    shift 3
    export TASK07BC1B_OVERLAY="$library" TASK07BC1B_BASELINE_MAP="$out/runtime/A.json"
    export PYTHONPATH="$library:$PYTHONPATH" LD_LIBRARY_PATH="$library:$LD_LIBRARY_PATH"
    python3 -m scripts.task07bc1b.runtime "$module" "$data" "$@"
)

native() {
    local name="$1" library="$2" module="$3" status=0
    shift 3
    run "$name" overlay "$library" "$module" "$work/data/$name" "$@" || status=$?
    if [[ -f "$work/data/$name/mapped_libraries.json" ]]; then
        cp "$work/data/$name/mapped_libraries.json" "$out/runtime/$name.json"
    fi
    return "$status"
}

material() (
    source scripts/task07a/environment.sh
    python3 -m scripts.task07a.qualify "$out/regression/material" --quick
)

mkdir -p "$work/baseline"
if [[ "$phase" != package ]]; then
    printf 'execution,exit_status,log\n' > "$out/${phase}_executions.csv"
fi
case "$phase" in
    preflight)
        run source_preflight python3 -m scripts.task07bc1c.provenance before "$out" "$work" "$b/candidate"
        run stock_libraries python3 -m scripts.task07bc1a.runtime_inventory "$out/runtime/A.json"
        python3 -c 'import json,sys; from pathlib import Path; a,b=({k:v for k,v in json.loads(Path(p).read_text()).items() if not k.startswith("task")} for p in sys.argv[1:]); assert a == b' \
            "$out/runtime/A.json" "$archive/baseline_mapped_before.json"
        native b_libraries "$b/experimental" scripts.task07bc1b.campaign --group rank
        ;;
    baseline)
        mkdir -p "$work/baseline/D04"
        run a_d04 python3 -m scripts.task07bc1.drilling "$work/baseline/D04" --case D04
        for case in S03_coupled_bending_shear S03_subdivided; do
            mkdir -p "$work/baseline/$case"
            run "a_$case" python3 -m scripts.task07bc1.solver_controls "$work/baseline/$case" --case "$case"
        done
        native b_solver "$b/experimental" scripts.task07bc1b.solver
        native b_p05 "$b/experimental" scripts.task07bc1b.campaign --case P05
        native b_p06 "$b/experimental" scripts.task07bc1b.campaign --case P06
        run original_drilling_replica python3 -m scripts.task07bc1c.baseline "$out" "$work"
        ;;
    build)
        if [[ ! -f "$out/mitc4_reference_drilling_cumulative.patch" ]]; then
            run patch_creation python3 "$work/prepare.py"
        fi
        run patch_equivalence python3 -m scripts.task07bc1c.provenance patches "$out" "$work" "$b/candidate"
        # Stop Git discovery from treating the isolated overlay as a subdirectory
        # of the surrounding project when applying the private patch.
        run candidate_build env GIT_CEILING_DIRECTORIES="$(dirname "$work")" \
            python3 -m scripts.task07bc1b.build "$work/candidate" "$c" \
            --patch "$out/mitc4_reference_drilling_cumulative.patch"
        cp "$c/link_fingerprints.json" "$out/runtime/C_link.json"
        ;;
    candidate)
        native c_element "$c" scripts.task07bc1c.campaign "${@:4}"
        ;;
    structure)
        native c_structure "$c" scripts.task07bc1c.structure
        ;;
    cost)
        native b_cost "$b/experimental" scripts.task07bc1c.cost --archived-b
        native c_cost "$c" scripts.task07bc1c.cost
        ;;
    regressions)
        native c_zero_solver "$c" scripts.task07bc1b.solver || true
        native c_zero_p05 "$c" scripts.task07bc1b.campaign --case P05 || true
        native c_zero_p06 "$c" scripts.task07bc1b.campaign --case P06 || true
        native c_zero_rank "$c" scripts.task07bc1b.campaign --group rank || true
        native c_rejection "$c" scripts.task07bc1c.regressions || true
        native c_option_off "$c" scripts.task07bc1.solver_controls --case S01_elastic || true
        section="$out/regression/section"
        mkdir -p "$section/logs" "$out/regression/material" "$out/regression/corotational"
        cp results/five_component_section_native/acceptance_metrics.json "$section/"
        run material_tangent material || true
        run section_tangent python3 -m scripts.task07bb.campaign tangent "$section" || true
        run section_atomic python3 -m scripts.task07bb.probe "$section" --work "$work/atomic" || true
        run section_serialization python3 -m scripts.task07bb.serialization "$section" || true
        run historical_C02_C bash scripts/task07bc1a/run_lifecycle.sh "$out" "$work/contact_guard" || true
        (
            export PYTHONPATH="$c:$PYTHONPATH" LD_LIBRARY_PATH="$c:$LD_LIBRARY_PATH"
            run corotational_control python3 -u scripts/task06a1/rotation.py "$out/regression/corotational" \
                "$TASK07BB_REPO/.build/task06a1" examples/structural_mechanics/modern_shell_coverage/rigid_motion.json MITC4
        ) || true
        awk -F, 'NR > 1 && $2 != 0 {fail=1} END {exit fail}' "$out/regressions_executions.csv"
        ;;
    stock_drilling)
        native c_stock_d04 "$c" scripts.task07bc1.drilling --case D04
        tables=(drilling_full_derivative_checks.csv drilling_residual_comparison.csv)
        for table in "${tables[@]}"; do
            cmp "$work/baseline/D04/$table" "$work/data/c_stock_d04/$table"
        done
        ;;
    final)
        run source_verification python3 -m scripts.task07bc1c.provenance after "$out" "$work" "$b/candidate"
        ;;
    evidence)
        # A retry unconditionally rewrites these logs, so verify all completed
        # numerical phases independently of this packaging step.
        run evidence_assembly python3 -m scripts.task07bc1c.evidence "$out" "$work"
        run figures env MPLCONFIGDIR="$work/mpl" "${TASK07BC1C_PLOT_PYTHON:-/home/sebastian/miniconda3/bin/python}" \
            -m scripts.task07bc1c.evidence "$out" "$work" --figures-only
        ;;
    package)
        {
            python3 -m scripts.task07bb.portable seal "$out"
            python3 -m scripts.task07bb.portable export "$out" --repository "$TASK07BB_REPO" \
                --archive "$work/mitc4_drilling_stabilization.zip"
            python3 -m scripts.task07bb.portable verify "$out"
        } > "$work/package.log" 2>&1
        cat "$work/package.log"
        ;;
    *) printf 'Unknown phase %s\n' "$phase" >&2; exit 1 ;;
esac
