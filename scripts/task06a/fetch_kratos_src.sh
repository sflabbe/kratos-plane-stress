#!/usr/bin/env bash
# Copy the pinned Kratos shell-element and section-law sources into the Windows
# scratchpad for audit reading. Run inside Debian WSL2.
set -euo pipefail
K=/home/sebastian/task03a-kratos-v10.4.3/Kratos
D=/mnt/c/Users/sflab/.vibe-scratch/kratos-src
mkdir -p "$D/shell_elements" "$D/cl" "$D/app"
cp "$K/applications/StructuralMechanicsApplication/custom_elements/shell_elements/"*.h \
   "$K/applications/StructuralMechanicsApplication/custom_elements/shell_elements/"*.hpp \
   "$K/applications/StructuralMechanicsApplication/custom_elements/shell_elements/"*.cpp \
   "$D/shell_elements/"
cp "$K/applications/ConstitutiveLawsApplication/custom_constitutive/structural_elements_constitutive_laws/thickness_integrated_isotropic_constitutive_law.h" \
   "$K/applications/ConstitutiveLawsApplication/custom_constitutive/structural_elements_constitutive_laws/thickness_integrated_isotropic_constitutive_law.cpp" \
   "$D/cl/"
cp "$K/applications/StructuralMechanicsApplication/structural_mechanics_application.cpp" \
   "$K/applications/StructuralMechanicsApplication/structural_mechanics_application.h" \
   "$D/app/"
find "$K/applications/StructuralMechanicsApplication" -iname "*corotational*" -o -iname "*cr*shell*" | head -20
echo "--- copied ---"
ls "$D/shell_elements" | head -40
