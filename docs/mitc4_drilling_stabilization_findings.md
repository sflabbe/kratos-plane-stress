# 07b-C1.1-C reference-elastic drilling stabilization

The experimental linear MITC4 candidate compiled and loaded with the
pinned stock Core. Its drilling force and tangent are derivatives of the
same reference-elastic quadratic potential. The bounded mechanical
recommendation is `STABILIZATION_FACTOR = 0.02` with free normal rotations
and zero applied drilling moments. Both original distorted S03 failures
remain unqualified. [Evidence](../results/mitc4_drilling_stabilization/)

| Gate | Outcome |
|---|---|
| C0 Baseline and design | PASS. Reproduced 36 archived comparisons and verified the pinned, B and protected sources. |
| C1 Native implementation | PASS. The separate Release overlay compiled and loaded. The opt-in element holds fixed reference coefficients. Zero-factor and option-off controls reproduced. |
| C2 Mathematical and native derivatives | PASS WITH DOCUMENTED LIMITATIONS. Smooth derivatives, work, modes and local EAS independence passed. D06 brackets a constitutive activation transition. |
| C3 Mechanical admissibility | PASS WITH DOCUMENTED LIMITATIONS. The tested free-normal-rotation envelope passed. Fixed and imposed rotations exhibited substantial bias in the negative controls. |
| C4 Regressions and evidence | PASS WITH DOCUMENTED LIMITATIONS. The scoped regressions and private patches passed. Timings characterize the native API and assembly together. |

## Coefficient and residual

The pinned stock implementation reevaluates its weighted drilling
coefficient from the trial section tangent. Its returned drilling tangent
omits the derivative of that coefficient when the drilling measure is
nonzero. At the original 0.004 rad D04 amplitude, the archived stock error
was 1.4517% for the scaled complete tangent and 116.4121% for the
normal-rotation rows. The C errors were `2.83e-11` and `3.91e-11`,
respectively. The stock and corrected derivative tests use their own
enhanced-state contracts. [Baseline](../results/mitc4_drilling_stabilization/baseline_reproduction.csv)
· [D04 figure](../results/mitc4_drilling_stabilization/figures/d04_native_tangent.svg)

For each fixed-reference surface point, `q = b u`. The audited local
row uses `[-Ny/2, Nx/2, -N]` at each node's `ux, uy, rz`. The
reconstructed row agrees with the row inferred from the native paired
normal and translation blocks. The latter uses the observed native axes
and area weights. With an isotropic centered membrane,
`C00 = C11 = E h / (1 - nu²)`, `C01 = nu C00`, and `C22 = G h`.
The stock combination `0.2 (C00 - 2 C01 + C11 + C22)` reduces to
`G h`. The resulting coefficient `k = s W G h` has units N·mm
and uses the membrane shear entry. Four points on each of four
elastic geometries matched the independently integrated virgin section,
the stock and the candidate for the tested `E, nu, h, s` combinations.
[Coefficient checks](../results/mitc4_drilling_stabilization/reference_coefficient_checks.csv)
· [Row checks](../results/mitc4_drilling_stabilization/drilling_row_checks.csv)

The C element saves the reference row and coefficient before any material
trial. It adds `Σ k bᵀ b` after Schur condensation, and subtracts
`Σ k bᵀ q` from the native RHS before transforming and applying body
loads. The same potential `0.5 Σ k q²` governs both operations. The
factor is part of the checked reference configuration. Configuration
changes require a fresh element. B's accepted-target ownership, checked
enhanced solves, trial initialization, quadrature and material calls
apply unchanged. [Design](../results/mitc4_drilling_stabilization/implementation_design.md)
· [Activation tests](../results/mitc4_drilling_stabilization/activation_scope_checks.csv)

## Native derivative and energy checks

The paired comparisons gave a maximum scaled drilling force error of
`1.55e-12 N` and drilling tangent relative error of `3.46e-11`.
Independent constrained-3D section integration checked the full
equilibrated physical response on the smooth column campaign. All 17 full
configurations passed 442 coordinate and mixed directions. The worst
scaled matrix and normal-row errors were `4.82e-11` and `4.89e-11`.
The factor sweep added 144 fixed-target comparisons on elastic, extensive
coupled plastic and nonproportional states. Matched trials had identical
alpha, section strain and resultants, enhanced residual and scaled H
spectrum, branch and committed layer state. Positive drilling added zero
material trial evaluations. D06 reports the activation transition as a
branch diagnostic. [Tangent checks](../results/mitc4_drilling_stabilization/complete_tangent_comparison.csv)
· [Fixed-target checks](../results/mitc4_drilling_stabilization/eas_independence_checks.csv)

The quadratic energy agreed with `0.5 uᵀ Kd u` and its directional
derivatives. The maximum difference between potential change and
trapezoidal drilling work was `1.78e-15 N·mm` across proportional,
nonproportional, unloading and closed-cycle increments. The positive
spring gave the same force at the same target after virgin,
nonproportional and reverse histories. The structural tables give physical
recoverable energy, accumulated plastic dissipation, the backward-Euler
endpoint quadratic term and artificial drilling quantities individually.
The maximum physical endpoint balance error was `2.28e-11 N·mm`.
[Energy and work](../results/mitc4_drilling_stabilization/drilling_incremental_work_checks.csv)
· [Structural energy histories](../results/mitc4_drilling_stabilization/structural_energy_histories.csv)

## Modes and normal-rotation relaxation

The six infinitesimal rigid modes produced roundoff-scale `q` on every
tested geometry. Compatible membrane extension, shear, nonaffine motion,
bending and transverse shear gave the same cancellation. Holding
normal rotations fixed can produce an artificial moment and membrane
force on the same physical perturbation. The mode tables give the
directional stiffness with fixed alpha and after enhanced equilibrium.
[Rigid body](../results/mitc4_drilling_stabilization/rigid_body_mode_checks.csv)
· [Compatible modes](../results/mitc4_drilling_stabilization/compatible_mode_checks.csv)
· [Mode stiffness](../results/mitc4_drilling_stabilization/physical_mode_stiffness_checks.csv)

The normal-rotation sampling matrix is, up to point and node ordering,
the tensor product of the two one-dimensional Gauss sampling matrices.
Each one-dimensional matrix has singular values `1` and `1/√3`.
The resulting four singular values are `1, 1/√3, 1/√3, 1/3`, so the
normal rotations span all four sampled drilling measures. With positive
weights this gives rank four and nullity 20 for isolated `Kd`.
The nullspace consists of physical targets paired with the unique
normal rotations that cancel their `q`. Substitution of
`r* = -solve(Krr, Krp p)` gives
`Kd,red = Kpp - Kpr solve(Krr, Krp) = 0` to roundoff on every isolated
geometry. For square E03 at 0.02, the scaled `Krr` eigenvalues are
`89.74, 269.23, 269.23, 807.69 N/mm`, with condition nine.
Distortion changes the weighted spectrum while the shape matrix retains
its full rank. The complete free elastic element has six rigid modes
and four drilling mechanisms at zero. Positive drilling controls those
four drilling mechanisms. Plastic ill-conditioning remains a separate
physical and numerical question. [Spectrum](../results/mitc4_drilling_stabilization/drilling_spectrum.csv)
· [Rotation relaxation](../results/mitc4_drilling_stabilization/rotation_relaxation_checks.csv)

## Structural gallery and limits

The guarded solver accepted 381 increments across the S-C01 through S-C07
gallery. These include prescribed and force-controlled degrees of freedom,
affine and nonaffine membrane response, coupled plasticity, asymmetric
bending and shear, nonproportional unloading, shared rotations and the
imposed-rotation diagnostic. The models share matched physical prescribed
components and loads. Zero-factor models prescribe normal rotations to
remove the drilling mechanism. Free-rotation cases use different normal
rotation constraints. The archives report physical and drilling reactions,
layer activity and plastic strain, final residuals and iteration counts.
[Structural results](../results/mitc4_drilling_stabilization/structural_control_results.csv)
· [Matched physical comparisons](../results/mitc4_drilling_stabilization/structural_physical_comparison.csv)

With shared rotations, free normal rotations leave a positive minimized
artificial stiffness in the nonaffine mesh control. The regular and
moderately distorted membrane grids use 2×2, 3×3 and 4×4 elements, with
1 and 2 mm thicknesses. At factor 0.02 and 2 mm thickness, free-rotation
stored energy on the regular grids decreased from `7.89e-4` to
`3.75e-4` and `2.26e-4 N·mm` at the final target. The elastic matrix
and eigenvalue scaling account for local area and thickness. The
assembled difference also reflects interpolation and shared nodal
rotations. The mesh series exercises membrane response. Transverse-shear
locking and plastic redistribution under mesh refinement require their
own studies. [Mesh data](../results/mitc4_drilling_stabilization/mesh_sensitivity.csv)
· [Mesh figure](../results/mitc4_drilling_stabilization/figures/mesh_artificial_energy.svg)

The native factor-0.1 square P06 control increased fixed-normal shear
stiffness by 10.5505%. The historical imposed-normal-rotation work was
`10.0369 N·mm` on the square and `6.84705 N·mm` on the distorted element.
These are 1.4936% and 1.3717% of the historical physical work scales.
The low-load E03 control reached 38.6237%. Compatible and stationary
free-normal-rotation targets canceled the isolated-element term. Fixed
normal rotations in the structural gallery exceeded the 2% directional
stiffness screen at 0.02 and both screens at 0.1 and 0.2.
[Negative controls](../results/mitc4_drilling_stabilization/p06_negative_controls.csv)
· [Factor sweep](../results/mitc4_drilling_stabilization/factor_sensitivity.csv)

The work screen uses the larger of stored artificial energy and accumulated
absolute drilling work, relative to accumulated absolute trapezoidal
physical work with floor `1e-8 E h A`. The stiffness screen uses 2% of
the resolved physical directional stiffness. At 0.02 with free normal
rotations, peak work and stiffness shifts were 0.001321% and 0.001326%
across 39 accepted steps. The small free-rotation factor 0.001 passed
those screens and gave weaker drilling conditioning. For example, the
S-C05 step-four restricted condition dropped from about 10,095 at
0.001 to 505 at 0.02 using the declared scaling. Higher tested factors
also passed the free-rotation screens. They accumulate larger artificial
work on shared-rotation meshes. The 0.02 recommendation applies to the
tested linear, planar, serial scope, with free normal rotations and zero
applied drilling moments. The input-valid interval has broader coverage
than the mechanical evidence. [Mechanical envelope](../results/mitc4_drilling_stabilization/supported_envelope.json)

## Cost, regressions and handoff

The candidate retains 101 additional scalar doubles per initialized
element, plus row vector storage overhead. Five alternating 200-call
repeats compare native combined, RHS and LHS calls. Matched C factor-0.1
combined medians were approximately 30–96 µs. Observed differences versus
C zero ranged from −4.48 to +3.40 µs. These deltas include the native API,
local solve and response assembly. The observed variability limits an
estimate of the isolated spring kernel. Section evaluations and Newton
corrections were identical at each matched fixed target. The structural
history records the actual global Newton costs.
[Cost checks](../results/mitc4_drilling_stabilization/computational_cost_checks.csv)

Zero-factor P05 and P06 derivatives and accepted-target solver outputs
matched B byte for byte. Positive-factor order, target identity,
prescribed-only acceptance and multi-element rejection passed, including
rank-deficient R03 rejection. The native material tangent, coupled
section tangent, six atomic failure injections, serialization, C02-C
fail-fast lifecycle and option-off and corotational controls executed.
The final source inventory verifies byte preservation of the qualified
constitutive and section implementations and the B checked enhanced
algorithm. The native setup initially exposed Git patch discovery and
incompatible reuse of earlier template objects. The final build applied
the patch outside the enclosing Git discovery scope and recompiled all
three affected Release units. [Executable logs](../results/mitc4_drilling_stabilization/regressions_executions.csv)
· [Build](../results/mitc4_drilling_stabilization/logs/candidate_build.log)
· [Patch and source provenance](../results/mitc4_drilling_stabilization/patch_metadata.json)

Both original S03 variants rejected before accepted finalization with
the pinned A and B zero-drilling formulations. Their load-equilibrium
existence, absolute stiffness loss and global Newton trajectory remain
assigned to C1.1-D. C1.1-D is ready for separate owner review and
authorization. E and 07b-C2 remain pending or blocked under their current
gates. Structural restart, initialized cloning and global rollback remain
outside the supported scope. [S03 status](../results/mitc4_drilling_stabilization/s03_diagnostic_status.json)
· [Reproduction](../results/mitc4_drilling_stabilization/REPRODUCE.md)
