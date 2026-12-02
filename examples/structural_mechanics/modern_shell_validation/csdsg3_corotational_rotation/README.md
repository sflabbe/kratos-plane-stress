# csdsg3_corotational_rotation

Deterministic reproducer for a corotational-element limitation (Task 06a
finding, deferred): `CSDSG3ThickShellCorotationalElement3D3N` with the thickness-integrated wrapper around
`PlaneStressJ2ProjectedLaw`, subjected to a pure rigid-body rotation about z (angle 0.6 t) imposed
through the displacement field u = (R_z(0.6 t) - I) x, ROTATION dofs = 0,
move_mesh_flag = true. The pinned corotational transformation produces a
nonzero self-equilibrated reaction under this finite in-plane rotation
(recorded in results/modern_shell_integration/corotational_checks.csv). This
is an element-level corotational property, not a constitutive-interface
defect: the same wrapper and law give exact results in the linear elements
and at section level.
