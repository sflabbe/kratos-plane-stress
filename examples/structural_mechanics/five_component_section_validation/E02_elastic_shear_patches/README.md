# E02 elastic transverse-shear patches

Bounded native MITC4 interface example for the opt-in
`ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw`.

## Model

- One unchanged `MITCThickShellElement3D4N` element, 10 x 10 mm, thickness 2 mm.
- Parent Properties: the new section law, `THICKNESS = 2.0` and
  `SHELL_CL_SECTION_THICKNESS_POINTS = 17`.
- Homogeneous sub-property: `PlaneStressJ2Projected5DLaw`,
  `E = 210000 MPa`, `nu = 0.3`, `fy = 235 MPa`, perfectly plastic.
- Every translation and rotation DOF is prescribed, first by
  `assign_vector_variable_process` (fixing) and then by `prescribe_kinematics.py`,
  a verification-only process. There is no free structural DOF and no drilling
  stabilization tuning; the drilling rotation is prescribed to zero.

## Prescribed kinematics

Three independent runs isolate the shear slots with admissible native shell kinematics: run 1 prescribes the in-plane `gxy` engineering shear, run 2 a linear transverse displacement along `x` and run 3 along `y`. The committed generalized strain read back from the element identifies the active slot, so no element sign convention is assumed.

Each run has its own parameters file: `ProjectParameters_in_plane_gxy.json`, `ProjectParameters_transverse_wx.json`, `ProjectParameters_transverse_wy.json`.

## Reproduction

```
python3 MainKratos.py
```

`MainKratos.py` runs the bounded static steps, reads the committed section
diagnostics directly from the element with `CalculateOnIntegrationPoints` and
writes `results.json`.

## Scope

These examples qualify the element/section interface, the constitutive assembly
and the committed output semantics. They do not qualify global nonlinear
convergence, EAS robustness, drilling behaviour or corotational kinematics.
