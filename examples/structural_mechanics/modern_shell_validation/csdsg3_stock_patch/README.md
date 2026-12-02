# csdsg3_stock_patch

Prescribed affine membrane patch (10 mm x 10 mm square, thickness 2 mm) with
the modern shell element `CSDSG3ThickShellLinearElement3D3N` and the upstream
`ThicknessIntegratedIsotropicConstitutiveLaw` wrapper (5 Simpson thickness
points) around `SmallStrainIsotropicPlasticityPlaneStressVonMisesVonMises`.

All displacement and rotation DOFs are prescribed:
  u_x = 0.004 sin(2 pi t) x + 0.001 sin(2 pi t) y
  u_y = 0.002 sin(2 pi t) y + 0.001 sin(2 pi t) x
  u_z = 0, rotations = 0
so the generalized section strain is uniform:
  (ex, ey, gamma_xy) = sin(2 pi t) * (0.004, 0.002, 0.002).

The history covers elastic loading, first yield (fy = 235 MPa), plastic
loading, unloading and reverse reloading over 8 steps. Reactions are written
to vtk_output and must equal the section resultants times the edge length,
N_xx * 10 on the x = 10 edge, etc., as verified in
results/modern_shell_integration/shell_reaction_comparison.csv against an
independent per-thickness-point reference.
