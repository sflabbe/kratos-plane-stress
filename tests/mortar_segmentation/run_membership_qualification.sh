#!/usr/bin/env bash
# Qualify the isolated segmentation libraries against the pinned Release build.
set -euo pipefail

root=$(realpath "${1:?Pass the pinned build root}")
work=$(realpath "${2:?Pass the qualification work directory}")
out=$(realpath -m "${3:?Pass the output directory}")
shift 3
modes=("$@")
if (( ! ${#modes[@]} )); then modes=(stock A B2 AB AB2); fi
ws=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
staging="$root/kratos-plane-stress"
review="$root/g01c/review"
baseline="$root/g01b"
src="$work/AB2"
mkdir -p "$out" "$work/raw"
source "$staging/scripts/env.sh"
libs="$staging/.build/install/libs"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONNOUSERSITE=1
export PYTHONPATH="$src/kratos/tests:$ws:$PYTHONPATH"

run_logged() {
    local log=$1 code=0
    shift
    {
        printf '$'
        printf ' %q' "$@"
        printf '\n'
        "$@" || code=$?
        printf 'Exit status: %s\n' "$code"
    } > "$log" 2>&1
    printf '%s,%s,%s\n' "$mode" "${log##*/}" "$code" >> "$work/status-$mode.csv"
}

jobs=()
for mode in "${modes[@]}"; do
    : > "$work/status-$mode.csv"
    contact="$work/contact-$mode"
    mkdir -p "$contact"
    cp -a "$review/applications/ContactStructuralMechanicsApplication/tests/." "$contact/"
    (
        export LD_LIBRARY_PATH="$libs" LD_PRELOAD=
        case "$mode" in
            stock) LD_LIBRARY_PATH="$baseline/stock:$libs" ;;
            A) LD_LIBRARY_PATH="$baseline/stock:$libs"; LD_PRELOAD="$root/g01c/A.so" ;;
            B2) LD_LIBRARY_PATH="$baseline/stock:$libs"; LD_PRELOAD="$work/B2.so" ;;
            AB) ;;
            AB2) LD_PRELOAD="$work/AB2.so" ;;
            *) exit 2 ;;
        esac
        cd "$ws"
        run_logged "$out/$mode-archived.log" "$root/g01c/geometry" "$work/raw/$mode-archived.csv"
        run_logged "$out/$mode-extended.log" "$root/g01c/geometry" "$work/raw/$mode-extended.csv" --extended
        run_logged "$out/$mode-rotated.log" "$root/g01c/geometry" "$work/raw/$mode-rotated.csv" --rotated-translated
        run_logged "$out/$mode-curved.log" python3 -m tests.mortar_segmentation.curved_quad_probe \
            "$ws/results/mortar_segmentation_fixed/curved_quad_pair.json"
        run_logged "$out/$mode-mortar-native.log" "$baseline/native-tests/mortar-native-tests" --gtest_brief=1
        run_logged "$out/$mode-exact-integration.log" python3 "$src/kratos/tests/test_exact_integration.py" -v
        cd "$contact"
        run_logged "$out/$mode-quad-focused.log" python3 -m unittest -v \
            test_double_curvature_integration.TestDoubleCurvatureIntegration.test_double_curvature_integration_quad \
            test_dynamic_search.TestDynamicSearch.test_dynamic_search_quad \
            test_mortar_mapper.TestMortarMapperCore.test_mortar_mapping_quad \
            test_mortar_mapper.TestMortarMapperCore.test_mortar_mapping_quad_tri
        if [[ "$mode" == AB || "$mode" == AB2 ]]; then
            cd "$work/reference/kratos/tests"
            run_logged "$out/$mode-mapper-reference.log" python3 -m unittest -v test_mortar_mapper
            cd "$ws"
            run_logged "$out/$mode-mapper.log" env LD_PRELOAD="${LD_PRELOAD:+$LD_PRELOAD:}$root/g01c/mapper.so" \
                python3 -u "$ws/tests/mortar_segmentation/mapper_run.py"
        fi

        if [[ "$mode" == stock || "$mode" == AB2 ]]; then
            cd "$ws"
            for verification in stock patched; do
                run_logged "$out/$mode-staging-$verification.log" env KRATOS_MORTAR_VERIFICATION="$verification" \
                    python3 -m unittest -v tests.test_stock_shell_contact
            done
        fi
        if [[ "$mode" == AB2 ]]; then
            run_logged "$out/$mode-canonical.log" python3 -X faulthandler -u \
                scripts/run_native_baseline.py "$out/$mode-canonical.json"
            cd "$contact"
            run_logged "$out/$mode-contact-nightly.log" python3 -X faulthandler -u \
                test_ContactStructuralMechanicsApplication.py -l nightly -v 2
            run_logged "$out/$mode-contact-validation.log" python3 -X faulthandler -u \
                test_ContactStructuralMechanicsApplication.py -l validation -v 2
        fi
    ) > "$out/$mode-runner.log" 2>&1 &
    jobs+=("$!")
done
status=0
for job in "${jobs[@]}"; do wait "$job" || status=$?; done
{
    printf 'mode,log,exit_status\n'
    for mode in stock A B2 AB AB2; do
        if [[ -f "$work/status-$mode.csv" ]]; then cat "$work/status-$mode.csv"; fi
    done
} > "$out/process_status.csv"
exit "$status"
