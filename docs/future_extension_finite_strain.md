# Future extension note — roadmap tracks F01–F03 (NOT implemented in Task 04)

**Date:** 2026-12-01. Planning note only. No finite-strain C++ code was
written; F01–F03 need separate owner approval and start only after the
verified small-strain shell baseline (Tasks 06a/06b).

## What the companion v1.1 material demonstrates (Python only, quoted from rev 7)

A restricted exact finite-strain modal reduction under: multiplicative
plasticity, quadratic Hencky elasticity, associated isotropic J2 perfect
plasticity in Kirchhoff stress, **block-diagonal** deformation gradient
F = diag(A, lambda_z), a **compatible block-diagonal committed plastic
metric**, and zero transverse shear in the restricted block formulation.
The retained logarithmic predictor is independent of the unknown thickness
stretch, so the existing scalar modal equation can be reused and the
thickness stretch lambda_z recovered directly after the constitutive
correction (no thickness iteration). Archived Python evidence (40-step block
vs constrained 3D, quoted, not rerun here): stress 1.88e-10 MPa, thickness
1.33e-15, Piola tangent vs Schur 4.61e-14 relative; finite-strain campaign
24/24 checks. A stateless modal integration kernel could in principle be
shared between future material interfaces.

## Limitations (recorded, not resolved)

- General finite transverse shear breaks the block-independence argument;
  the constrained 3D route (or a separately proved reduction) is required.
- A Cauchy-stress yield law changes the consistency condition through J.
- Finite-strain history requires plastic metric management (SPD metric,
  plastic volume preservation).
- The Piola derivative is **not** interchangeable with the existing
  small-strain tangent.
- Finite-strain shell kinematics and section integration require separate
  qualification; corotational small-strain shells (CSDSG3/MITC4 corotational
  variants) are **not** general finite-strain shells. No claim is made that
  existing CSDSG3 or MITC4 elements support this formulation merely because
  the constitutive reduction exists.
- Exact reduced incompressible case (nu = 0.5, Task 08): J = 1 and
  lambda_z = 1/det A under these assumptions; separate optional gate.

## Track gates

- **F01** — multiplicative 3D material point: quadratic Hencky, Kirchhoff J2,
  plastic metric, full Piola derivative vs independent F perturbations and
  FD, repeated/nearly repeated eigenvalues (stable logarithm divided
  differences), frame objectivity, committed-state lifecycle, small-strain
  limit; independent finite 3D oracle; hardening separately qualified.
- **F02** — restricted finite block reduction: block-diagonal F and committed
  metric, H = 0, direct thickness recovery, reduced Piola tangent vs condensed
  3D; exact reduced nu = 0.5 case separately.
- **F03** — actual finite shell formulation: deformation-gradient/thickness
  map, reference/current integration, work-conjugate section/element tangent,
  membrane then bending, then nonproportional and shell-level objectivity.

Background reference (verified via Crossref 2026-12-01): Simo & Miehe (1992),
CMAME 98(1), 41–104, DOI 10.1016/0045-7825(92)90170-O.
