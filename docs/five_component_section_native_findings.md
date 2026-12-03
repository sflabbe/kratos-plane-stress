# Task 07b-B — native fully coupled five-component shell section

## Scope

Task 07b-B implements the owner-approved Task 07b-A section model as a separate
opt-in native law, `ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw`, and
qualifies its constitutive response and its basic integration with the unchanged
linear `MITCThickShellElement3D4N`. The complete nonlinear structural
qualification remains Task 07b-C and was not started.

The implementation contract is `results/five_component_section_design/proposed_native_interface.md`.
No interface incompatibility required a departure from it.

## Native build and registration

Pinned Kratos v10.4.3 Release at `96bad120e292818e24589cb5edc5a1237c89c550` with
stock Core (`libKratosCore.so` SHA-256 `fda39024…a2e43f5`), GCC 13.3.0,
`-O3 -DNDEBUG -std=c++20 -fPIC -fopenmp`, Python 3.13.5, NumPy 2.2.4 and one
thread. Only the ShellConstitutiveLaws application was rebuilt incrementally and
staged; the staged `libKratosShellConstitutiveLawsCore.so` hashes to
`b60303e1…a06cef`. `scripts/task07bb/install_check.py` verifies the pinned
version, that every non-staged module resolves inside the stock prefix, that Core
is the stock build, and that the new law, the five-component inner law and the
original three- and five-component laws are all registered. The loaded law
reports strain size 8, working-space dimension 3 and a Cauchy stress measure.

## Public interface

`GetStrainSize() = 8`, `WorkingSpaceDimension() = 3`, infinitesimal strain,
incremental response, `RequiresInitializeMaterialResponse() = false`,
`RequiresFinalizeMaterialResponse() = true`. `CalculateMaterialResponseCauchy`
is primary; PK1, PK2 and Kirchhoff return the same generalized section resultants
without finite-deformation transformation. The public response is a set of
generalized resultants, never a three-dimensional point stress. Every inner
evaluation sets `USE_ELEMENT_PROVIDED_STRAIN`; a trial without the flag, or with
an invalid or nonfinite generalized strain, is rejected.

## Supported Properties contract

The parent carries the section prototype, a positive finite `THICKNESS`,
optional `DENSITY` and optional `SHELL_CL_SECTION_THICKNESS_POINTS`. Exactly one
homogeneous sub-property must hold a `PlaneStressJ2Projected5DLaw` with valid
`YOUNG_MODULUS`, `POISSON_RATIO` and `YIELD_STRESS`. Twenty-five invalid-input
cases were exercised (`invalid_input_checks.csv`), covering missing, zero,
negative and NaN thickness, even, too small and too large quadrature counts,
wrong inner type, missing and duplicated sub-properties, both shear-modulus
overrides, an offset, nonzero hardening, `nu = 0.5`, a Poisson mismatch, zero
yield and Young modulus, missing density, wrong strain size, nonfinite strain,
flagless trial and flagless finalization, plus density inheritance from the
sub-property. All rejected with actionable messages; no explicitly supplied
incompatible setting is silently ignored.

## Approved layer map

The canonical generalized order is
`[exx, eyy, gxy, kxx, kyy, kxy, gyz, gxz]`; the resultant order is
`[Nxx, Nyy, Nxy, Mxx, Myy, Mxy, Qyz, Qxz]`; the inner order is
`[exx, eyy, gxy, gyz, gxz]`. With `xi = 2z/h` the layer map is

```text
epsilon_5(z) = [exx + z kxx, eyy + z kyy, gxy + z kxy, f(z) gyz, f(z) gxz]
f(xi)        = (5/4)(1 - xi^2)
```

with engineering shear and twist, positive thickness toward the local top
surface, and the reference thickness fixed for the whole stateful run. The
fourteen convention checks include slot assignment, zero transverse shear for
pure membrane inputs, exact zero profile amplitude at both outer surfaces,
the engineering shear factor (error 3.3e-16) and the engineering twist factor
(2.2e-16), and no unintended twist coupling. The parabolic profile has
`f(0) = 1.25` at the midsurface.

## Quadrature and absence of Stenberg scaling

Composite Simpson integration is used with default `N = 17` and supported odd
`N >= 3`. Twenty-one quadrature checks over multiple thicknesses verify the
weight sum (`1.8e-15`), zero first moment (`9.2e-16`), `h^3/12` second moment
(`1.7e-16`), coordinate and weight symmetry (exact), the surface profile (exact),
the middle coordinate (exact) and the native layer layout. The virgin shear
stiffness reproduces `(5/6) G h [1 + 4/(N−1)^4]` to `4.4e-16`; the coefficient
`5/4` is applied continuously and never renormalized after sampling.

No `eta`, no `sqrt(eta)` and no additional `5/6` correction exists in the law.
`element_size_independence.csv` shows identical resultants, tangents and layer
stresses (difference exactly 0) for the same thickness, generalized strain,
material, quadrature and committed history across different admissible reference
geometries. This is independence of the section constitutive response; it is not
a claim that a finite-element solution is mesh independent.

## Elastic and quadrature controls

Two hundred and seventy elastic comparisons over `N = 3, 5, 9, 17, 33` and three
thicknesses verify all eight basis responses against the analytical section:
`A = h D`, `B = 0`, `D = h^3 D/12`, `K_s = G sum w_i f_i^2`. Resultant error is
`4.5e-13`, tangent `3.7e-16`, virtual work `2.3e-13` and energy `1.7e-16`;
membrane–shear, bending–shear and membrane–bending coupling vanish exactly in
the virgin state. Pure YZ and pure XZ are tested separately and the tangential
slot is isolated (error `3.3e-16`).

## Pure transverse shear

Twenty-eight native pure-shear states cover pure YZ, pure XZ, proportional
combined shear, first yield at the middle layer, progressive interior
activation, substantial partial plasticity, high strain near the generalized
limit, unloading, reversal, nonproportional shear and reloading. Against
reference A (independent native 5D layers) and reference B (independent
constrained-3D material) the maximum errors are: layer stress `8.0e-14`,
generalized resultant `0`, consistent tangent `1.4e-16`, direct integral
`8.5e-14`, recoverable energy `5.6e-17`, plastic dissipation `4.4e-16` and layer
history `8.9e-16`. Outer-surface shear stress is exactly zero for virgin shear
histories and no unintended stress components appear.

The archived Task 07b-A S235 `h = 2 mm` history is reproduced: the generalized
shear resultant at `gamma = 0.0054` and the direct shear-stress integral match
the archived values to `2.2e-16` and `1.2e-9`, and the unloaded state to
`6.4e-14` and `4.8e-9`. The continuous capacity identity
`(5/6) tau_y h` holds to `2.5e-9` and the continuous first-yield strain
`tau_y/((5/4)G)` to `1.1e-6` relative. The residual direct integral after
unloading (about 32 N/mm in the archive) is reported as an identified limitation
of the reduced kinematics; it is not redistributed away.

## Mixed membrane–bending–shear response

Twenty-three accepted states from nine histories (uniform membrane plasticity,
pure bending, partial bending plasticity, membrane plus shear, bending plus
shear, asymmetric membrane–bending–shear, nonproportional loading from an
accepted plastic state, elastic unloading and reversal/reloading). Against
reference A the membrane, bending and shear resultants agree exactly; the
maximum errors are membrane `0`, bending `0`, shear `0`, layer stress `9.3e-11`,
tangent `5.8e-17`, direct integral `5.7e-12`, tangent symmetry `1.1e-16`
(absolute), energy `2.7e-14`, dissipation `1.8e-13`, virtual work `5.7e-14` and
layer history `4.4e-16`. Against reference B the largest section-level error is
`1.9e-11` (membrane resultants) and the largest full-tangent error `3.7e-14`.
All three coupling groups are demonstrably nonzero in the asymmetric and
nonproportional cases.

## Native 8×8 tangent

Every case establishes a committed prefix, selects a new uncommitted target,
identifies the active branch at each layer and verifies branch preservation for
both perturbation signs. Five hundred and sixty-one tangent rows cover all nine
blocks with three perturbation sizes; 396 branch-coverage rows confirm at least
two valid smooth sizes per column and mixed directional derivatives. Full scaled
relative errors: `5.8e-17` against reference A and `3.7e-14` against reference B;
blockwise worst cases are `C_mb 1.2e-11`, `C_ms 4.1e-12`, `C_bs 6.3e-13`,
`C_sm 1.4e-12`, `C_sb 1.3e-12` and `C_ss 2.0e-16`. Fixed-history central
differences of the native resultants agree to `2.2e-8` relative, and the random
campaign's finite differences to `5.4e-9`, both inside the declared `1e-6`
smooth-derivative limit. No perturbed state was finalized.

## Zero-transverse-shear subspace

Against the qualified original three-component section with identical thickness,
coordinates, weights and equivalent discrete histories, twenty-four states
reproduce membrane resultants (`1.1e-13`), bending resultants (`1.1e-13`), the
retained membrane–bending tangent (`4.3e-16`), plastic strains (`4.3e-19`),
equivalent plastic strain (`4.9e-19`) and plastic dissipation (`4.9e-17`). The
section shear tangent reproduces `G/(1+b kappa)` with `b = E/(1+nu) = 2G` and the
increment form `kappa = 3 Δalpha/(2 f_y)` to `3.0e-16`; the active plastic
derivative is distinguished from the elastic unloading derivative and the
sampled branch agreement is exact. The complete 8×8 tangent is deliberately not
required to coincide, because the old section adds an independently elastic and
stabilized shear block.

## Work, energy and dissipation

Virtual work, layer-resolved work, incremental work (`2.2e-16`), endpoint
backward-Euler work (`1.7e-13`), recoverable energy and accumulated plastic
dissipation all satisfy the Task 07b-A discrete conventions, with nonnegative
dissipation in all fourteen accepted increments. The nonnegative elastic
increment term of endpoint work is reported separately from physical plastic
dissipation; endpoint work is not claimed to equal stored energy plus plastic
dissipation without that correction. No extra shear scaling is applied to layer
energy or dissipation.

## Layer and surface-point ownership

Initialization validates the Properties contract, builds the fixed coordinates,
weights and profile, clones the inner prototype independently for every
thickness point, initializes each layer with the supported native interface and
establishes virgin committed diagnostics. MITC4 passes empty shape-function
vectors and no geometry-specific arrays are required. Independent layers,
independent surface points, independent instances sharing one Properties object
and independent initialized clones are all verified; the clone campaign records
identical committed state at the cloning point (difference 0), divergent
continuations, and an untouched source instance. Because the pinned element clone
path shares existing section pointers, stateful element cloning, remeshing and
live history transfer remain out of scope.

## Atomic commitment and injected failures

Accepted state is committed through a complete candidate object: validate the
accepted eight-component target, clone every committed layer, finalize the
candidates, rebuild candidate diagnostics, validate, then commit by a
nonthrowing move. The verification binary exercises six deterministic
injections — before the first layer, after eight layers, at the last layer, and
during candidate diagnostics at three positions — using a test-only subclass
that exists only in the probe translation unit; the production library exposes no
failure switch. For every injection the hexadecimal snapshot of the complete
committed section and layer state is preserved unchanged, the error propagates,
and a discriminating subsequent trial matches an untouched control section
exactly (difference 0). The designed mechanism and its experimental
demonstration therefore coincide for these paths. Atomicity is per section: no
element, surface-point, solver, EAS, drilling or contact rollback is provided.

## Response contracts and call counts

Seventeen contract checks verify repeated-trial idempotence, trial A then trial
B, that trials never commit, finalization at a target different from the last
trial, finalization without a preceding matching trial, several trials followed
by one accepted finalization, stress-only versus combined agreement,
tangent-only versus combined agreement, that unrequested output buffers and
caller strains and flags are preserved, that a no-output request leaves buffers
untouched and skips inner integration, and that re-initialization resets state.
The probe counts exactly 17 inner integrations for combined, stress-only and
tangent-only responses, and zero for a request with neither output. No persistent
response caching exists and every object referenced by the inner `Parameters`
stays alive for the duration of the call.

## Cloning and serialization

`Clone()` produces an independent layer set, identical committed history,
identical fixed configuration and independent diagnostics. Serialization restores
the base class state, quadrature count, reference thickness, layer-law identities
and histories, fixed configuration and committed observables. Fourteen
serialization checks report zero difference between the uninterrupted continuation
and the restored section, including the archive round trip recorded in
`logs/section_serializer_round_trip.bin.rest`. This is section-level restart of
one law; it does not restore element EAS or corotational history and does not
solve the transactional-rollback problem.

## Committed and trial output semantics

`Has`/`GetValue` serve committed state only; `CalculateValue` builds a trial
diagnostic from an explicitly supplied generalized strain, requires
`USE_ELEMENT_PROVIDED_STRAIN` and never commits. Committed top, middle and bottom
von Mises values derive from the committed five-component layer stress including
both transverse-shear components and return documented virgin values before the
first accepted finalization. No legacy scalar aggregate is fabricated and no
committed diagnostic is silently reinterpreted as a current trial stress. The
generalized shear force and the direct stress integral are separate variables.

## Basic MITC4 integration

Five bounded canonical examples under
`examples/structural_mechanics/five_component_section_validation/` use the
unchanged element with the new section in the parent and the five-component
material in the homogeneous sub-property: E01 elastic membrane patch, E02 elastic
YZ and XZ shear patches, E03 mixed elastic section patch, E04 prescribed
elastoplastic path and E05 native committed material output. All seven runs
converge with four free drilling-adjacent DOFs, reproduce the prescribed
generalized strains, match independent section resultants and direct integrals
exactly (`0.0`), satisfy virtual work to `1.3e-16`, show reaction sums below
`1.1e-9`, and expose committed layer plasticity through the element interface.
These are fully prescribed patches: they qualify the interface and constitutive
assembly only. Zero-free-DOF convergence norms are not used as evidence of global
nonlinear convergence, and no free-DOF elastoplastic structural qualification,
nonlinear EAS robustness, complete element tangent consistency, free drilling
robustness, corotational compatibility or CSDSG3 compatibility is claimed.

## Native computational cost

Compiled responses were measured with initialized buffers, matched workloads,
warm-up, three rotated-order runs of 2000 iterations, fixed thread settings and
recorded CPU affinity. At `N = 17` the native medians are 3880 ns for a combined
resultant-and-tangent response, 3768 ns for an accepted atomic finalization and
6037 ns for a complete accepted update; the legacy three-component section takes
1827, 789 and 1738 ns. The native-to-legacy cost ratios are 2.12 for a combined
response, 4.78 for finalization and 3.47 for a complete accepted update, rising
with quadrature count (`N = 33`: 2.59, 5.47, 3.90). The two sections do not
implement identical transverse-shear physics, so these ratios characterise
computational cost only. Atomic finalization was not weakened. Per-component
instrumentation is unavailable for the inner material evaluation and the layer
mapping share; those breakdowns are reported as unavailable rather than invented.

## Random campaign

A seeded campaign (numpy PCG64, seed 20261202) covers 256 virgin generalized
states, 1024 accepted incremental states across 16 independent paths and 64
smooth tangent targets. Reference comparison errors are `0` for membrane and
bending resultants, `1.3e-10` for layer stress, `1.0e-16` for the tangent and `0`
for history; virgin states match reference A exactly and reference B to
`5.1e-11`; tangent targets match analytical derivatives to `6.6e-17` and
fixed-history finite differences to `5.4e-9`. Seeds, generator definitions and
input hashes are archived.

## Thickness-quadrature reproduction

At identical Simpson order and loading history, the maximum native-wrapper
differences from the independent constrained 3D assembly were
`2.23e-11 N/mm` (membrane), `2.22e-11 N` (bending) and `6.14e-12 N/mm`
(shear) over 18 rows. These values come from `campaign_refinement.json`.

The separate thickness-integration comparison uses an independent 257-point
reference with the same physical profile and a history integrated at that
resolution. At 17 points, the bending-only fixture differed by `0.55623 N`
in bending. The asymmetric fixture differed by `0.25524 N/mm` in membrane,
`0.19459 N` in bending and `0.15439 N/mm` in generalized shear. See
`thickness_quadrature_refinement.csv` for all six Simpson orders and the
reversal and reloading case. Errors vary nonmonotonically as plastic fronts
move. A new loading regime requires its own quadrature check.

## Existing regressions

`regression_checks.csv` records four passing groups: the pinned installation and
registration check, the previously qualified native material and section suites
(`stock`), the Task 06b B02/P01 structural controls and the C01b full-quad/E03
plus C02 `c_material_projected` contact controls with their previously qualified
environment. The original three- and five-component material sources and the
upstream MITC4 element and thickness wrapper are byte-identical to the pinned
revision; the staged libraries are unchanged before and after the campaign. Only
the A+B2 interposition files remain modified in the upstream tree, exactly as
previously qualified. Historical performance and optimization campaigns were not
repeated.

## Supported and unsupported features

Supported: opt-in selection, the documented Properties contract, odd Simpson
quadrature `N >= 3` (default 17), the fixed parabolic layer map with continuous
normalization, full coupled 8×8 tangent, pure and mixed elastoplastic section
response, atomic per-section accepted commitment, committed and trial
diagnostics, deep cloning, section serialization, and bounded linear MITC4
integration within the qualified scope.

Unsupported: CSDSG3 (including any slot permutation), corotational elements,
other inner laws, hardening or softening, `nu = 0.5`, finite strain, geometric
thickness update, alternative or adaptive shear profiles, Stenberg scaling
inside the law, nonlinear EAS qualification, free-DOF elastoplastic structural
qualification, stateful element cloning or remeshing, transactional global
rollback, automatic cutbacks, contact-state rollback and new contact or GMNIA
formulations.

## Proposed Task 07b-C verification sequence

1. Nonlinear EAS tangent verification with full derivatives of the enhanced
   membrane terms against fixed-history finite differences.
2. Enhanced equilibrium and conditioning: EAS Schur complement stability at
   yield onset and through unload/reload, with deterministic reproducers for any
   singular mode.
3. Drilling-dependent element tangent: isolated drilling fixtures and combined
   membrane-drilling derivatives.
4. Distorted-element behaviour: aspect-ratio, skew and warping sweeps with element
   size independence of the section response held fixed.
5. Free-DOF elastoplastic structural response on bounded patches and plates,
   with the C02-C fail-fast acceptance boundary.
6. Shear-dominated structural benchmarks and comparison against independent
   structural references.
7. Mesh and thickness-quadrature refinement at structural level, keeping
   per-resolution independent histories.
8. Global convergence and structural performance characterisation.

These steps are not started. Contact, incompressibility and finite-strain tracks
remain separate.

## Limitations

- The reduced kinematics leaves a residual direct shear-stress integral after
  unloading; no local three-dimensional equilibrium is claimed.
- The reconstructed thickness strain is diagnostic only and never drives a
  geometric thickness change.
- Element-family identification is impossible from Properties alone; the
  qualified scope is enforced by the canonical examples and input validation, not
  by the law.
- Atomicity is per section; global solver rollback and cutbacks are absent.
- Section serialization restores one law, not element EAS or corotational state.
- The generalized and direct shear quantities are intentionally different and
  neither is an independently equilibrated three-dimensional stress integral.
