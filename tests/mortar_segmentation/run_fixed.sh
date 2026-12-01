#!/usr/bin/env bash
# Run against the installed Debian Release targets. Keep each run's raw CSV in work.
set -euo pipefail

mode="${1:?Pass stock, two or patched}"
src="$(realpath "${2:?Pass the pinned Kratos source}")"
staging="$(realpath "${3:?Pass the existing Release staging workspace}")"
work="$(realpath -m "${4:?Pass a working directory}")"
out="$(realpath -m "${5:?Pass a results directory}")"
ws="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
app="$src/applications/ContactStructuralMechanicsApplication"
pin=96bad120e292818e24589cb5edc5a1237c89c550
mkdir -p "$work" "$out"

cd "$staging"
source scripts/env.sh
libs="$staging/.build/install/libs"
export OMP_NUM_THREADS=1 PYTHONNOUSERSITE=1
export PYTHONPATH="$src/kratos/tests:$ws:$PYTHONPATH"

run_logged() {
    local log="$1" code=0
    shift
    {
        printf '$'
        printf ' %q' "$@"
        printf '\n'
        "$@" || code=$?
        printf 'Exit status: %s\n' "$code"
    } > "$log" 2>&1
    return "$code"
}

cd "$work"
flags=(-std=c++20 -O3 -DNDEBUG -fopenmp -DBOOST_UBLAS_MOVE_SEMANTICS -DKRATOS_SMP_OPENMP
       -I"$src/kratos" -I"$src/external_libraries"
       -I"$src/external_libraries/delaunator-cpp/include" -I"$src/external_libraries/tinyexpr")
link=(-fopenmp -L"$libs" -Wl,-rpath,"$libs" -lKratosCore)
stock_hash=d59b91b38157407f2e69f7a5b7cdbe0dbaa4938b3f94eda28b1d60fa2c1327cb
objects=()
case "$mode" in
stock)
    test "$(sha256sum "$libs/libKratosCore.so" | cut -d' ' -f1)" = "$stock_hash"
    mkdir -p "$work/stock"
    cp -p "$libs/"{libKratosCore.so,libKratosContactStructuralMechanicsCore.so} "$work/stock/"
    export LD_LIBRARY_PATH="$work/stock:$LD_LIBRARY_PATH"
    phase=before
    ;;
two)
    copy="$work/tolerance-source"
    mkdir -p "$copy/kratos/utilities"
    for extension in cpp h; do
        file=kratos/utilities/exact_mortar_segmentation_utility.$extension
        git -C "$src" show "$pin:$file" > "$copy/$file"
    done
    patch --directory="$copy" -p1 < "$ws/results/mortar_segmentation_fixed/tolerances-only.diff"
    "${CXX:-g++-13}" -I"$copy/kratos" "${flags[@]}" -c "${copy}/kratos/utilities/exact_mortar_segmentation_utility.cpp" -o tolerance-only.o
    objects+=(tolerance-only.o)
    export LD_LIBRARY_PATH="$work/stock:$LD_LIBRARY_PATH"
    ;;
patched)
    test "$(sha256sum "$libs/libKratosCore.so" | cut -d' ' -f1)" != "$stock_hash"
    phase=after
    ;;
*) echo "Unknown mode: $mode" >&2; exit 2 ;;
esac
"${CXX:-g++-13}" "${flags[@]}" -c "$ws/tests/mortar_segmentation/mortar_segmentation.cpp" -o diagnostic.o
"${CXX:-g++-13}" diagnostic.o "${objects[@]}" "${link[@]}" -o "diagnostic-$mode"
code=0
run_logged "$out/segmentation-$mode.log" "./diagnostic-$mode" "$work/$mode-archived.csv" || code=$?
if [[ "$mode" == stock ]]; then test "$code" -eq 1; else test "$code" -eq 0; fi
"./diagnostic-$mode" "$work/$mode-extended.csv" --extended
if [[ "$mode" == two ]]; then exit 0; fi

code=0
run_logged "$out/upstream-$phase.log" python3 "$src/kratos/tests/test_exact_integration.py" -v || code=$?
if [[ "$phase" == before ]]; then test "$code" -eq 1; else test "$code" -eq 0; fi

cd "$ws"
code=0
run_logged "$out/canonical-$phase.log" python3 -X faulthandler -u scripts/run_native_baseline.py "$out/canonical-$phase.json" || code=$?
if [[ "$phase" == before ]]; then test "$code" -eq 1; else test "$code" -eq 0; fi

jobs=()
for level in nightly validation; do
    contact_work="$work/contact-$phase-$level"
    mkdir -p "$contact_work"
    cp -a "$app/tests/." "$contact_work/"
    cd "$contact_work"
    run_logged "$out/contact-$phase-$level.log" python3 -X faulthandler -u test_ContactStructuralMechanicsApplication.py -l "$level" -v 2 &
    jobs+=("$!")
done
code=0
for job in "${jobs[@]}"; do wait "$job" || code=$?; done
exit "$code"
