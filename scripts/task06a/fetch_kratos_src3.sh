#!/usr/bin/env bash
set -uo pipefail
K=/home/sebastian/task03a-kratos-v10.4.3/Kratos
D=/mnt/c/Users/sflab/.vibe-scratch/kratos-src
mkdir -p "$D/upstream_tests"
cp -r "$K/applications/ConstitutiveLawsApplication/tests/ThicknessIntegratedShellConstitutiveLaw" "$D/upstream_tests/" 2>/dev/null || true
ls "$D/upstream_tests/ThicknessIntegratedShellConstitutiveLaw"
cat "$D/upstream_tests/ThicknessIntegratedShellConstitutiveLaw/thickness_integrated_cl_test_materials.json"
echo "=== params ==="
cat "$D/upstream_tests/ThicknessIntegratedShellConstitutiveLaw/thickness_integrated_cl_test_parameters.json"
