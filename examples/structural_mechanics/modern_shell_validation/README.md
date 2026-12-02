# Modern shell validation examples (Task 06a)

Canonical examples qualifying the integration of the plane-stress constitutive
laws (elastic Kirchhoff control, `PlaneStressJ2ProjectedLaw`,
`PlaneStressJ2ElastoPlasticLaw`, stock `SmallStrainIsotropicPlasticityPlaneStressVonMisesVonMises`)
into the modern Kratos shell architecture: `CSDSG3ThickShellLinearElement3D3N`,
`MITCThickShellElement3D4N` and their corotational variants, all using the
upstream `ThicknessIntegratedIsotropicConstitutiveLaw` (5 Simpson
through-thickness points).

Each `source/` directory is a complete standard Kratos example (MainKratos.py,
ProjectParameters.json, StructuralMaterials.json, Mesh.mdpa) run with
StructuralMechanicsAnalysis from its own directory. Prescribed kinematics make
the section deformation exactly known; reactions are compared against an
independent per-thickness-point reference in
`results/modern_shell_integration/`.
