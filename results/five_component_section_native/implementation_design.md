# Task 07b-B — native section implementation design

## 1. Scope

This document records the native implementation of the owner-approved Task 07b-A
section model as a separate opt-in constitutive law:

`ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw`

Inner material: `PlaneStressJ2Projected5DLaw` (five-component plane-stress J2).

The law is derived directly from `ConstitutiveLaw`. It does not inherit the
existing three-component thickness wrapper, so it carries neither that wrapper's
separate elastic shear treatment nor its synthetic two-dimensional
deformation-gradient semantics. No existing constitutive law, shell element,
contact algorithm or Core file was modified.

## 2. Files

| File | Role |
| --- | --- |
| `applications/ShellConstitutiveLawsApplication/custom_constitutive/thickness_integrated_plane_stress_j2_projected_5d_section_law.h` | declaration, `Configuration`/`LayerState`/`State`, fixed layer geometry |
| `.../thickness_integrated_plane_stress_j2_projected_5d_section_law.cpp` | configuration validation, layer construction, response, atomic finalization, diagnostics, serialization |
| `applications/ShellConstitutiveLawsApplication/shell_constitutive_laws_application.cpp` | constitutive-law and serializer registration |
| `.../shell_constitutive_laws_application_variables.{h,cpp}` | eighteen new observable variables |
| `.../custom_python/shell_constitutive_laws_python_application.cpp` | Python exposure of the new variables |
| `applications/ShellConstitutiveLawsApplication/CMakeLists.txt` | one new translation unit |
| `bench/task07bb_atomic_probe.cpp` | verification-only failure-injection and call-count probe |
| `scripts/task07bb/*` | build, campaign, probe, serialization, example, timing and regression drivers |

## 3. Advertised behaviour

- `GetStrainSize() == 8`, `WorkingSpaceDimension() == 3`.
- Infinitesimal strain measure, incremental response.
- `RequiresInitializeMaterialResponse()` returns false.
- `RequiresFinalizeMaterialResponse()` returns true.
- `CalculateMaterialResponseCauchy` is the primary response; the PK1, PK2 and
  Kirchhoff entry points return the same generalized section quantities without
  finite-deformation transformations. No finite-strain behaviour is advertised.
- `USE_ELEMENT_PROVIDED_STRAIN` is set to true on every inner material
  evaluation. A trial without that flag is rejected; no deformation gradient is
  ever reconstructed.

## 4. Fixed layer map and quadrature

The generalized strain order is
`[exx, eyy, gxy, kxx, kyy, kxy, gyz, gxz]`; the resultant order is
`[Nxx, Nyy, Nxy, Mxx, Myy, Mxy, Qyz, Qxz]`. The inner five-component strain order
is `[exx, eyy, gxy, gyz, gxz]`. Shear strains and the twisting curvature are
engineering measures.

For every thickness point the fixed map is

```text
epsilon_5(z) = [exx + z kxx, eyy + z kyy, gxy + z kxy, f(z) gyz, f(z) gxz]
f(xi)        = (5/4)(1 - xi^2),  xi = 2z/h
```

with the reference thickness `h` held fixed for the whole run. The profile is
normalized continuously; sampled amplitudes are never renormalized and physical
weights are never rescaled. Outer layers keep the prescribed zero shear
amplitude but remain in the membrane and bending integration.

Composite Simpson integration with default `N = 17` and configurable odd
`N >= 3` supplies `Delta_z = h/(N-1)` and weights
`(Delta_z/3)[1,4,2,4,...,2,4,1]`. Construction verifies finite positive weights,
weight sum equal to `h`, zero first moment, `h^3/12` second moment, symmetry and
the top/middle/bottom indices, and rejects even, below-three, non-integer or
overflowing configurations.

No Stenberg factor `eta = h^2/(h^2 + 0.1 L_max^2)` exists anywhere in the law, no
`sqrt(eta)` multiplies the profile, no returned shear block is rescaled and no
second 5/6 correction is applied. The virgin shear stiffness is exactly
`G sum_i w_i f_i^2 = (5/6) G h [1 + 4/(N-1)^4]`.

## 5. Response pipeline

`CalculateMaterialResponse*` accepts an explicit eight-component generalized
strain, validates the size and flags, and integrates every layer with
`B_i` and the committed history of that layer. It assembles

```text
s8 = sum_i w_i B_i^T sigma_i ,   C8 = sum_i w_i B_i^T C5_i B_i
```

into private buffers and writes only the requested outputs. The full 8x8 tangent
retains `C_mm`, `C_mb`, `C_ms`, `C_bb`, `C_bs`, `C_ss` and their transposes; no
block is symmetrized, regularized or scaled after constitutive integration. A
combined request performs exactly one inner integration per layer; a
tangent-only request fills only the tangent; a request with neither output skips
constitutive integration entirely. Inner `Parameters` objects are separate,
reference the homogeneous sub-property and live only for the duration of the
call.

## 6. Atomic accepted-state commitment

The committed state is a `State` value owned by the section: one cloned layer law
and one `LayerState` per thickness point, plus the accepted generalized strain,
resultants, direct shear integral, integrated energies and increment counter.

`FinalizeMaterialResponse*` implements:

1. validate the complete accepted eight-component target,
2. build a candidate `State` holding an independent copy of every committed
   layer law,
3. finalize each candidate layer with its accepted five-component strain,
4. read back each candidate layer state and rebuild all committed diagnostics,
5. validate the candidate,
6. commit by a nonthrowing move of the candidate into `mCommitted`.

Any failure while building or validating the candidate propagates an actionable
error and leaves `mCommitted` untouched: the previous layer histories, accepted
strain, resultants and diagnostics remain observable. Live layer histories are
never mutated and then partially restored. Candidate copies are deliberate and
not optimized away; their cost is measured in `native_timing_summary.csv`.

The guarantee covers one section instance only. It does not provide atomicity
across surface points, elements or the solver, does not roll back nodal, EAS,
drilling or contact state, and does not implement cutbacks.

## 7. Failure-injection seam

The production law accepts an inner law whose dynamic type is
`PlaneStressJ2Projected5DLaw`; a subclass passes that gate. The verification
binary `bench/task07bb_atomic_probe.cpp` defines
`MockLayerLaw : PlaneStressJ2Projected5DLaw`, which counts finalization and
diagnostic calls and can fail on a planned layer. That subclass exists only in
the probe translation unit; the production library contains no failure switch
and cannot be induced to fail by configuration.

The probe exercises failures before the first layer, after one layer, at an
interior layer, at the last layer and inside candidate diagnostic construction.
For each injection it snapshots every committed observable as hexadecimal
floating-point text, attempts a different accepted target, verifies the raised
error, verifies byte-identical preservation, then applies a discriminating trial
and compares the continuation against an untouched independent control section.

## 8. Diagnostics and output semantics

Eighteen variables are registered; `interface_audit.json` records their types,
sizes, units and meaning. Layer vectors and matrices are ordered top to bottom
with the same length `N` as the quadrature. `Has`/`GetValue` serve the committed
state and never mutate it; `CalculateValue` builds a trial diagnostic from an
explicitly supplied generalized strain and rejects flagless requests. The
generalized shear force `sum_i w_i f_i tau_i` and the direct integral
`sum_i w_i tau_i` are separate variables and neither is reported in place of the
other. Committed top, middle and bottom von Mises values are derived from the
committed five-component layer stress including both transverse-shear
components; no legacy scalar aggregate is fabricated.

## 9. Cloning and serialization

`Clone()` deep-copies the configuration, the layer prototype and every committed
layer law, so an initialized clone continues independently. Serialization writes
the base class state, configuration, quadrature data, layer prototype, committed
strain and resultants, every layer law (by registered type identity) and every
stored diagnostic. The round trip recorded in `serialization_checks.csv`
restores a nontrivial mixed elastoplastic history and reproduces the
uninterrupted continuation. The qualified scope is one section; element EAS and
corotational state are not restored and no transactional rollback is implied.

## 10. Registration and build

The law is registered with `KRATOS_REGISTER_CONSTITUTIVE_LAW` and its serializer
through the application's supported mechanism, and the library is built with the
pinned compile line of the existing application. Because the new law is opt-in,
existing decks keep selecting their original constitutive laws unchanged, and
the original three-component and five-component material sources remain
byte-identical to the committed revision (verified in
`regression_metadata.json`).

## 11. Deliberate limitations

- Element family is not inferred from geometry; only
  `MITCThickShellElement3D4N` is in the qualified scope and the CSDSG3 slot
  permutation is not implemented.
- Corotational elements are outside the qualified scope.
- The reduced kinematics leaves a residual direct shear-stress integral after
  elastic unloading; it is reported, not removed by redistribution.
- The reconstructed thickness strain is diagnostic only and never feeds a
  geometric thickness change.
- Nonlinear EAS robustness, free-DOF elastoplastic response, drilling behaviour
  and distorted-element performance are reserved for Task 07b-C.
