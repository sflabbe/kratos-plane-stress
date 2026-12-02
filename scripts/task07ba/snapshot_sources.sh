#!/usr/bin/env bash
set -euo pipefail
source scripts/task07a/environment.sh
output=$(realpath -m "$1")
mkdir -p "$output"
cd "$KRATOS_SOURCE"
test "$(git rev-parse HEAD)" = 96bad120e292818e24589cb5edc5a1237c89c550
git ls-tree -r --name-only HEAD | grep -E '^applications/(StructuralMechanicsApplication|ConstitutiveLawsApplication)/.*(cs_dsg3|mitc_thick|thickness_integrated_isotropic|base_shell_element|shell_utilities|advanced_constitutive_law_utilities|shell(t3|q4)_.*(transformation|coordinate_system)|structural_mechanics_application.cpp)|^kratos/python/add_constitutive_law_to_python.cpp' |
while read -r file; do
    git show "HEAD:$file" > "$output/${file##*/}"
    test "$(git hash-object "$file")" = "$(git rev-parse "HEAD:$file")"
    printf '%s  %s\n' "$(sha256sum "$output/${file##*/}" | cut -d ' ' -f 1)" "$file"
done
