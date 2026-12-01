#!/usr/bin/env bash
# Build the pinned native test sources separately from the Release configuration.
set -euo pipefail

src="$(realpath "${1:?Pass the pinned Kratos source}")"
libs="$(realpath "${2:?Pass the installed Release libs directory}")"
gtest="$(realpath "${3:?Pass the existing GoogleTest source directory}")"
work="$(realpath -m "${4:?Pass a working directory}")"
app="$src/applications/ContactStructuralMechanicsApplication"
test_utils="$src/kratos/tests/test_utilities"
mkdir -p "$work"
cd "$work"
flags=(-std=c++20 -O2 -DNDEBUG -fopenmp -DBOOST_UBLAS_MOVE_SEMANTICS -DKRATOS_SMP_OPENMP
       -I"$src/kratos" -I"$src/external_libraries" -I"$app"
       -I"$gtest/googletest/include" -I"$gtest/googlemock/include" -I"$gtest/googletest" -I"$gtest/googlemock")
sources=("$src/kratos/testing/testing.cpp" "$src/kratos/tests/cpp_tests/core_test_suites.cpp"
         "$test_utils/test_suite.cpp" "$test_utils/cpp_tests_utilities.cpp"
         "$test_utils/test_environment.cpp" "$test_utils/runtime_dependency_handler.cpp"
         "$gtest/googletest/src/gtest-all.cc" "$gtest/googlemock/src/gmock-all.cc"
         "$src/kratos/tests/cpp_tests/processes/test_mortar_mapper_process.cpp"
         "$app/tests/cpp_tests/contact_structural_mechanics_fast_suite.cpp"
         "$app/tests/cpp_tests/utilities/test_integration_utilities.cpp"
         "$app/tests/cpp_tests/utilities/test_derivatives_utilities.cpp")
jobs=()
objects=()
for file in "${sources[@]}"; do
    object="$(basename "$file" .cpp).o"
    objects+=("$object")
    "${CXX:-g++-13}" "${flags[@]}" -c "$file" -o "$object" &
    jobs+=("$!")
done
code=0
for job in "${jobs[@]}"; do wait "$job" || code=$?; done
test "$code" -eq 0
"${CXX:-g++-13}" -fopenmp "${objects[@]}" -L"$libs" -Wl,-rpath,"$libs" \
    -lKratosContactStructuralMechanicsCore -lKratosCore -o mortar-native-tests
