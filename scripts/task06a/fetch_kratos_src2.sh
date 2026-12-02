#!/usr/bin/env bash
# Additional source fetch for the Task 06a audit. Run inside Debian WSL2.
set -euo pipefail
K=/home/sebastian/task03a-kratos-v10.4.3/Kratos
D=/mnt/c/Users/sflab/.vibe-scratch/kratos-src
mkdir -p "$D/utils"
cp "$K/applications/StructuralMechanicsApplication/custom_utilities/EICR.hpp" "$D/utils/" 2>/dev/null || true
cp "$K/applications/StructuralMechanicsApplication/custom_utilities/structural_mechanics_element_utilities.h" "$D/utils/" 2>/dev/null || true
cp "$K/applications/StructuralMechanicsApplication/custom_utilities/shellq4_corotational_coordinate_transformation.hpp" "$D/utils/" 2>/dev/null || true
cp "$K/applications/StructuralMechanicsApplication/custom_utilities/shellt3_corotational_coordinate_transformation.hpp" "$D/utils/" 2>/dev/null || true
grep -rn "CustomTriangleAreaCoordinatesQuadrature" "$K/applications/StructuralMechanicsApplication/custom_utilities/" | head -5
grep -rn "CustomTriangleAreaCoordinatesQuadrature" "$K/kratos/" 2>/dev/null | head -5
