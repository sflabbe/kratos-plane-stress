# Task 03b · Native plane-stress J2 constitutive qualification

**Date:** 2026-12-01. **Status:** complete, all gates green.

## Environment

Pinned Kratos v10.4.3 Release at `96bad120e292818e24589cb5edc5a1237c89c550`,
reported as `10.4."3"--96bad120-Release-x86_64`, compiled with GCC 13.3.0 on
Debian WSL2 (glibc 2.41), CPython 3.13.5. Stock Core; no library interposition.
The staging `ShellConstitutiveLawsApplication` extension loads from
`.build/install/libs` next to the five upstream application modules, all
verified inside the install prefix by `scripts/check_native_install.py`.
Preflight: the existing native suite (`tests.test_native`,
`tests.test_canonical_native`, `tests.test_reference`) passed 13/13 before the
new suite ran; both runs are in
[results/projected_qualification/test.log](../results/projected_qualification/test.log)
(exit 0). Material: E = 210000 MPa, nu = 0.3, fy = 235 MPa, H = 0; strain
`[exx, eyy, gamma_xy]` with engineering shear, stress `[sxx, syy, tau_xy]`.

## 1. Projected-law stress qualification (section 4)

`PlaneStressJ2ProjectedLaw` was compared at every accepted increment against an
independent modal backward-Euler reference (bisection solve of
`F(kappa) = m^2/(1+a k)^2 + 3(d^2+t^2)/(1+b k)^2 - fy^2`, 200 iterations;
cross-checked against `verification.stock_replay.modal_backward_euler` at <1e-9
MPa) over 15 deterministic histories, 94 increments: elastic, constrained
uniaxial strain (S235), uniaxial stress with a consistently solved transverse
strain (bisection on the reference map), pure shear, equibiaxial
tension/compression, mixed normal+shear, nonproportional, reversal,
unload/reload, repeated elastic-plastic transitions, an 8-increment ramp, one
large increment (0.02, 0.005, 0.01), and a 60-increment seeded random path
(seed 20261201, newly documented; no archived 03b seed exists).

| Diagnostic | Worst value | Target | Result |
|---|---:|---:|---|
| Max abs stress error vs modal BE | 8.64e-11 MPa (large_increment inc 1) | 1e-4 MPa | PASS |
| Yield residual \|q-fy\|/fy (plastic steps) | 3.31e-13 | 1e-8 | PASS |
| Plastic-flow direction residual (relative) | 1.46e-16 | 1e-8 | PASS |
| Equivalent plastic strain error | 8.98e-15 | 1e-10 | PASS |

S235 virgin increment `(0.002, 0, 0)`: native `(269.2471177761836,
105.39186073494513, 0)` MPa; the reference reproduces the published rounded
values (269.24711778, 105.39186073) to 1e-7, q = 235 to 1e-9, and
kappa = 6.015418427215e-6 to 1e-18, independently of the rounded oracle.
Committed-state consistency was verified by re-evaluating committed strains
(bit-identical stress) and by `SHELL_CL_EQUIVALENT_PLASTIC_STRAIN` matching the
reference alpha. Newton iteration counts are not exposed by the projected
law's public interface and are recorded as not observable.

## 2. Constrained 3D comparison (section 5)

`PlaneStressJ2ElastoPlasticLaw` at H = 0 over the same histories: worst max-abs
stress error 5.6e-7 MPa vs the modal BE reference and vs an independent
constrained 3D radial-return reference (per-increment bisection solve of the
out-of-plane strain enforcing sigma_zz = 0; the reference's final |sigma_zz| is
<= 4.5e-13 MPa), well inside the preserved 0.005 MPa tolerance. No internal
substepping was triggered in any of the 94 increments (max substeps = 1, max 4
local return iterations, zero tangent fallbacks), so all comparisons are on
identical discrete loading paths; the substep-matched-reference contingency was
not needed. The plane-stress constraint is observable through
`SHELL_CL_PLANE_STRESS_RESIDUAL` (worst 2.4e-9 MPa) and
`SHELL_CL_YIELD_RESIDUAL` (worst 1.2e-15); sigma_zz itself is not exposed by the
native interface and is documented as unobservable.

## 3. Analytical tangent verification (section 7)

Central differences `h in {1e-5..1e-10}` with every perturbed evaluation on a
fresh instance carrying the identical committed history (state isolation
asserted: committed alpha and stress unchanged after all perturbations).

| State | Best rel. Frobenius error | At h | Continuum-tangent rel. error | Max asymmetry (MPa) |
|---|---:|---:|---:|---:|
| elastic_virgin | 1.97e-15 | 1e-5 | 0.468 | 0 |
| plastic_virgin | 2.30e-11 | 1e-8 | 0.812 | 1.5e-11 |
| plastic_nonvirgin | 4.01e-11 | 1e-8 | 0.821 | 1.1e-11 |
| mixed_nonproportional | 4.15e-15 | 1e-5 | 0.796 | 0 |
| after_unload_reload | 3.75e-11 | 1e-8 | 0.235 | 1.8e-12 |
| near_transition_elastic | 3.78e-15 | 1e-5 | 0.626 | 0 |
| near_transition_plastic | 4.48e-11 | 1e-8 | 0.0481 | 3.6e-11 |

All smooth states pass the 1e-6 relative Frobenius target; the error shows the
expected U-shaped convergence (truncation-dominated ~1e-5 at h=1e-5,
cancellation-dominated ~1e-9 at h=1e-10, optimum near h=1e-8), so no single
perturbation magnitude is required to pass. **Negative control:** the continuum
elastoplastic tangent evaluated at the same stress differs from the FD
derivative by 0.048–0.82 relative Frobenius on the plastic states — the
verification clearly distinguishes the consistent discrete algorithmic tangent
from the continuum tangent.

## 4. State management (section 8)

All 12 checks PASS (see `state_management.csv`): repeated identical trials are
bit-identical with committed alpha frozen; trial A then uncommitted trial B both
match the virgin reference; a rejected trial followed by commit of the original
is identical to a clean single commit; multiple trials plus one finalize commit
only the finalized strain; unloading is elastic with alpha frozen; reloading
returns to the yield surface with increased alpha; clone instances are
independent. Response-flag semantics: stress-only and combined calls return
identical stress; a tangent-only call returns the identical tangent but does
**not** write the stress vector (verified with a poison value) — callers must
not read stress after a tangent-only request.

## 5. Stock Kratos comparison (section 6)

The stock law was re-run on the archived Task 01 configurations and matches the
archived `results/stock_s235/stresses.csv` within 1e-6 MPa, confirming the
configuration is unchanged. Against the exact discrete backward Euler at
matching N (S235 path), the stock finite-step flow differs by 19.06 MPa (N=1),
11.24 (N=4), 3.37 (N=16), 0.876 (N=64), 0.221 MPa (N=256), decreasing with
refinement — the established Task 01/02 behavior of a different discrete
integrator, not a defect. No new stock investigation was performed.

## 6. Modern shell interface audit (section 9)

All four target elements (`CSDSG3ThickShellLinearElement3D3N`,
`CSDSG3ThickShellCorotationalElement3D3N`, `MITCThickShellElement3D4N`,
`MITCThickShellCorotationalElement3D4N`) instantiate by name at runtime;
`ThicknessIntegratedIsotropicConstitutiveLaw` and both staging laws are
registered. Both staging laws expose strain size 3, stress size 3, a 3x3 tangent,
`Clone`, and `SHELL_CL_EQUIVALENT_PLASTIC_STRAIN` — the expected subproperty
shape for the thickness-integration wrapper. This is an interface inspection
only; no CSDSG3 constitutive compatibility is claimed (Task 06a scope).

## Limitations

- Projected-law Newton iteration counts are not observable through the public
  interface (recorded, not measured).
- sigma_zz of the constrained law is not exposed; plane-stress constraint is
  verified via its residual variable and the independent 3D reference.
- No substepping/fallback path of the constrained law was exercised by these
  histories; those regimes remain covered only by the existing regressions.
- Tangent-only requests do not populate the stress vector (contract behavior,
  now documented and tested).

## Task 03b.1 — coverage closure (supplemental, original 03b evidence above unchanged)

A review of commit `56d583b` identified test-methodology gaps; the supplemental
suite `tests/test_projected_coverage_closure.py` (7/7, exit 0, with the original
03b suite re-run 8/8 in the same log) closes them. Evidence:
[results/projected_qualification/coverage_closure/](../results/projected_qualification/coverage_closure/).
Task 04 regenerated the coverage-closure outputs once, solely for the
flow-angle metric correction described above (all other diagnostics are
unchanged); the suite was re-run green in
[results/scientific_qualification/test.log](../results/scientific_qualification/test.log).

- **Random coverage corrected.** The original seeded random path (seed 20261201)
  is retained as an *elastic* control (60/60 elastic increments, max q =
  108.29 MPa). New `random_elastoplastic` path (seed 20261208, documented
  procedure: 80 increments, each component iid uniform [-0.004, 0.004],
  coverage asserted before native evaluation): 75 plastic / 5 elastic
  increments, 6 elastic-plastic transitions, max strain 0.004, max trial
  q = 2012 MPa, max plastic flow-direction change 173.52 deg (nonproportional).
  Task 04 correction: the flow angle is the normalized dot product in the
  Euclidean metric of the engineering-coordinate stress vector
  (sxx, syy, tau_xy) with zero-vector guard and clamping; the earlier 180 deg
  value used the unnormalized dot product (grad q is not unit norm in this
  metric).
  Worst projected stress error on all 158 supplemental increments: 3.36e-11 MPa.
- **Native flow and state variables verified directly.** Committed
  `SHELL_CL_PLASTIC_STRAIN_VECTOR` differences give the native plastic
  increments (directly observed); over 84 plastic increments the worst
  component error vs the reference is 3.08e-16, the worst flow-direction
  residual at the native final stress 1.23e-15, the worst reconstructed
  multiplier error (kappa from the best-fit relation dep_eng = (2q/3) kappa
  grad q) 6.36e-18, and the worst alpha error 5.11e-15. Provenance
  (observed / reconstructed / reference-only) is recorded in
  `coverage_summary.json`.
- **Genuinely plastic nonproportional tangent state.** Committed
  [(0.002,0,0), (0.0026,0.0008,0.0008)], evaluated at (0.0022,0.0020,0.0026):
  q_trial = 489.17 MPa (outside the yield surface), nonzero plastic increment,
  q_final = 235, flow direction rotated 48.55 deg vs the previous plastic step
  (Task 04 normalized-angle correction; the earlier 52.00 deg value used the
  unnormalized dot product).
  Full h-curve (all six perturbations branch-preserving): 1.09e-5 (h=1e-5) down
  to 2.76e-11 (h=1e-8), rising to 6.46e-9 at h=1e-10; continuum negative
  control 1.21 throughout — clearly distinguished.
- **Corrected uniaxial-stress history.** `uniaxial_stress_incremental` (14
  increments: elastic, plastic, unloading, reloading) solves the transverse
  strain per increment on the reference committed state for sigma_yy = 0 and
  applies the identical strains to all laws: max |sigma_yy| = 9.24e-13 MPa
  native, 5.68e-14 MPa reference. The original ramp is retained as
  `uniaxial_stress_interpolated` (interpolated biaxial strain path).
- **Near-transition tangent acceptance explicit.** Elastic state at
  ex = 0.001135 (all six h branch-preserving, best 5.31e-15) and plastic state
  at ex = 0.001155 (h = 1e-5 crosses the transition and is recorded separately;
  h <= 1e-6 branch-preserving, best 4.3e-11 at h = 1e-8). Both pass the 1e-6
  target on their branch-preserving ranges.

## Reproduction

```bash
# Debian WSL2, WSL copy of this repo synced with the working tree:
bash scripts/run_projected_qualification.sh    # 03b preflight + qualification
bash scripts/run_coverage_closure.sh           # 03b.1: 03b regression + coverage closure
```

Evidence: [metadata.json](../results/projected_qualification/metadata.json),
[stress_comparison.csv](../results/projected_qualification/stress_comparison.csv),
[tangent_comparison.csv](../results/projected_qualification/tangent_comparison.csv),
[state_management.csv](../results/projected_qualification/state_management.csv),
[test.log](../results/projected_qualification/test.log). Test suite:
`tests/test_projected_qualification.py` (8 tests, exit 0).
