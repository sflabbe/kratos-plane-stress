# csdsg3_corotational_deformation

Corotational deformation control for `CSDSG3ThickShellCorotationalElement3D3N` with the thickness-integrated
wrapper around `PlaneStressJ2ProjectedLaw`. All 8 steps prescribe the affine membrane history
sin(2 pi t) (0.004, 0.002, 0.002); steps 5-8 superpose an additional rigid-body
translation (0.3, -0.2, 0.1), which must not change the local section response.
Reactions on the x = 10 edge are compared against the independent
per-thickness-point section reference at every step in
results/modern_shell_integration/shell_reaction_comparison.csv.
