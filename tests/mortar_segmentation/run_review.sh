#!/usr/bin/env bash
# Qualify the two review commits against existing Release binaries.
set -euo pipefail

src="$(realpath "${1:?Pass the review worktree at commit B}")"
staging="$(realpath "${2:?Pass the pinned Release staging workspace}")"
stock="$(realpath "${3:?Pass the preserved stock library directory}")"
work="$(realpath -m "${4:?Pass a diagnostic working directory}")"
out="$(realpath -m "${5:?Pass an output directory}")"
ws="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
mkdir -p "$work" "$out"

cd "$staging"
source scripts/env.sh
libs="$staging/.build/install/libs"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONNOUSERSITE=1

cd "$work"
stem=exact_mortar_segmentation_utility
mkdir -p a-source/utilities contact-tests
git -C "$src" show "HEAD^:kratos/utilities/$stem.h" > "a-source/utilities/$stem.h"
cp -a "$src/applications/ContactStructuralMechanicsApplication/tests/." contact-tests
python3 "$ws/tests/mortar_segmentation/mapper_capture_header.py" \
    "$src/kratos/processes/simple_mortar_mapper_process.h" "$work/trace/processes/simple_mortar_mapper_process.h"
flags=(-std=c++20 -DNDEBUG -fPIC -fopenmp -DBOOST_UBLAS_MOVE_SEMANTICS -DKRATOS_SMP_OPENMP
       -I"$src/kratos" -I"$src/external_libraries"
       -I"$src/external_libraries/delaunator-cpp/include" -I"$src/external_libraries/tinyexpr")
link=(-fopenmp -L"$libs" -Wl,-rpath,"$libs" -lKratosCore)
"${CXX:-g++-13}" -O3 -I"$work/a-source" "${flags[@]}" -c "$src/kratos/utilities/$stem.cpp" -o a.o
"${CXX:-g++-13}" -shared a.o "${link[@]}" -o A.so
"${CXX:-g++-13}" -O3 "${flags[@]}" "$ws/tests/mortar_segmentation/mortar_segmentation.cpp" "${link[@]}" -o geometry
"${CXX:-g++-13}" -O2 -I"$work/trace" "${flags[@]}" -c "$src/kratos/processes/simple_mortar_mapper_process.cpp" -o mapper.o
"${CXX:-g++-13}" -shared mapper.o "${link[@]}" -o mapper.so

export PYTHONPATH="$work/contact-tests:$src/kratos/tests:$ws:$PYTHONPATH"
for mode in stock A AB; do
    preload=""
    version_libs="$libs"
    case "$mode" in
        stock) version_libs="$stock:$libs" ;;
        A) version_libs="$stock:$libs"; preload="$work/A.so" ;;
    esac
    export LD_LIBRARY_PATH="$version_libs" LD_PRELOAD="$preload"
    ./geometry "$out/$mode-rotated.csv" --rotated-translated
    rc=0
    ./geometry "$work/$mode-archived.csv" || rc=$?
    if [[ "$mode" == stock ]]; then test "$rc" -eq 1; else test "$rc" -eq 0; fi
    ./geometry "$work/$mode-extended.csv" --extended
    (
        code=0
        python3 "$src/kratos/tests/test_exact_integration.py" -v || code=$?
        printf 'Exact area suite exit: %s\n' "$code"
        if [[ "$mode" == AB ]]; then test "$code" -eq 0; else test "$code" -eq 1; fi
        cd "$work/contact-tests"
        code=0
        python3 -m unittest -v \
            test_double_curvature_integration.TestDoubleCurvatureIntegration.test_double_curvature_integration_quad \
            test_dynamic_search.TestDynamicSearch.test_dynamic_search_quad \
            test_mortar_mapper.TestMortarMapperCore.test_mortar_mapping_quad \
            test_mortar_mapper.TestMortarMapperCore.test_mortar_mapping_quad_tri || code=$?
        printf 'Focused stock contact and mapper exit: %s\n' "$code"
        if [[ "$mode" == stock ]]; then test "$code" -eq 0; else test "$code" -eq 1; fi
    ) > "$out/$mode-regressions.log" 2>&1
    LD_PRELOAD="${preload:+$preload:}$work/mapper.so" python3 -u "$ws/tests/mortar_segmentation/mapper_run.py" \
        > "$out/$mode-mapper.log" 2>&1
done

cd "$ws"
unset LD_PRELOAD
python3 -m tests.mortar_segmentation.compare_fixed "$work" "$work/baseline_comparison.csv" \
    "$out/pinned_geometry_summary.json" stock A AB > "$out/pinned-geometry.log"
python3 -m tests.mortar_segmentation.compare_rotated "$out" > "$out/rotation-translation.log"
python3 -m tests.mortar_segmentation.qualify_mapper "$out" > "$out/mapper-qualification.log"
LD_LIBRARY_PATH="$stock:$libs" KRATOS_MORTAR_VERIFICATION=stock \
    python3 -m unittest -v tests.test_stock_shell_contact > "$out/stock-c01a.log" 2>&1
LD_LIBRARY_PATH="$libs" KRATOS_MORTAR_VERIFICATION=patched \
    python3 -m unittest -v tests.test_stock_shell_contact > "$out/AB-c01a.log" 2>&1
