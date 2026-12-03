# E05 native committed material output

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

Same fixture as E04, used to verify that the supported MITC4 surface outputs return the committed section state: the top, middle and bottom von Mises values are recomputed from the committed layer stresses of an independent section reference and repeated queries do not change the committed state.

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
