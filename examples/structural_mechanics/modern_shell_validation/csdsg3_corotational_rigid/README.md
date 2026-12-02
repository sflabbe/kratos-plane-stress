# csdsg3_corotational_rigid

Corotational rigid-body translation control for `CSDSG3ThickShellCorotationalElement3D3N` with the
thickness-integrated wrapper around `PlaneStressJ2ProjectedLaw`. All 8 steps prescribe the pure
rigid-body translation (0.7, -0.4, 0.2) with ROTATION dofs = 0 and
move_mesh_flag = true so the corotational frame tracks the mesh. All force and
moment reactions must remain numerically zero (no spurious stress or plastic
history under rigid motion), verified in
results/modern_shell_integration/corotational_checks.csv.
