# C01b fixed-pair physical-face contact with modern linear shells

The bounded V1 campaign uses `CSDSG3ThickShellLinearElement3D3N` and
`MITCThickShellElement3D4N` with the existing
`ThicknessIntegratedIsotropicConstitutiveLaw` and five Simpson points.
Both families carried normal and frictional loads through the original condition
and equilibrated a four-free-DOF normal patch. The flexible and elastoplastic
cases use MITC4. The gallery runs through `StructuralMechanicsAnalysis` in
N-mm units.
[Gallery](../examples/contact_structural_mechanics/modern_shell_validation/)
[Results](../results/modern_shell_contact/summary.json)
[Actual runs](../results/modern_shell_contact/test.log)

## Release environments and historical controls

The native pin is Kratos v10.4.3 at
`96bad120e292818e24589cb5edc5a1237c89c550`. Debian WSL2 used GCC 13.3.0
and CPython 3.13.5, with one OpenMP, OpenBLAS and MKL thread. S maps the
archived stock Core (`d59b91b3…`). G maps the qualified A+B Core
(`fda39024…`) with the existing G01d A+B2 interposition
(`c8ce7823…`). Both map the existing ShellContact and fused projected
constitutive libraries. The metadata identifies the exact paths, full
SHA-256 values, source revisions and loader resolution.
[Runtime evidence](../results/modern_shell_contact/metadata.json)

The captured 1520/565 case returned 1.9661930199193391 mm² under G,
matching the prior G01d measurement. The convex-quad focused test
also returned success under S, so that single check cannot distinguish the
two libraries. The original crossed-diagonal partial overlap does. Under G
its raw weights sum to 31.25, 6.25, 6.25 and 6.25 mm², and the final
reaction is 10 N. Under S the last pair yields 3.125 mm² with six zero
weights and the condition raises `Invalid mortar weight.` during
initialization. The other four original launchers pass in both environments.
The portable inputs and C++ kernel and the native gallery assertions passed
under G. The B02 and P01 launchers for both modern families passed on S.

The established standalone G01d membership executable passed the first
run. A fresh replay and three of the six additional invocations failed
on the eight winding and cyclic variants of `scaled-down-offset-edge`.
All returned zero inverse calls there. The captured overlap, original
partial-overlap discriminator and C01b engineering checks reproduced
in the fresh campaign. This limits the repeatability claim for that
standalone G01d probe. The evidence retains the passing and failing
outputs and the selected library fingerprints.
[Focused replay statuses](../results/modern_shell_contact/segmentation_environment_checks.csv)
[Captured geometry](../results/modern_shell_contact/logs/G_g01d_captured.log)
[Original regression](../results/modern_shell_contact/legacy_contact_regression.csv)

## V1 interface and sign convention

The pair process gives each condition a slave geometry in the parent
slot, the second geometry in the paired master slot and independent
contact Properties. Each geometry retains its shell connectivity and
original node order. The binding captures half of the full parent
`THICKNESS` once. The slave block precedes the master block, with
`[UX, UY, UZ, RX, RY, RZ]` at every node. The four registered templates
constructed through the pair factory use 36 (TRI3/TRI3), 42
(TRI3/QUAD4 and QUAD4/TRI3) and 48 (QUAD4/QUAD4) entries. Segmentation
uses temporary offset geometries at reference coordinates, order-four
integration and the original cell weights. The block builder assembles the
condition together with elements and loads through their common equation
IDs. For each tested step, the observer compared reactions on fixed
equations with the combined shell, contact and load residual.
[Interface audit](../results/modern_shell_contact/interface_audit.json)

With the reference normal **n** from master to slave, the offsets are
**r**ₛ = −hₛ**n**/2 and **r**ₘ = +hₘ**n**/2. Each face displacement is
**u** + **θ** × **r**. For the relative displacement **d** = **Bq**,
the gap is g = g₀ + **n** · **d**. The pressure is p = kₙ max(0, −g).
The traction used internally is −p**n** + **τ**, with **τ** returned to
the Coulomb disk. The native RHS is −∫**B**ᵀ traction dA and the LHS
is ∫**B**ᵀ **C B** dA. The contact moments are the rotational part of
this virtual-work map. The overlap, projection and normal are held
fixed for planar parallel TRI3 and affine QUAD4 faces with distinct
physical nodes. V1 integrates pointwise penalty traction over mortar
segments. Its kinematics use infinitesimal rotations and small motions.
[Condition source](../applications/ShellContactApplication/custom_conditions/fixed_pair_shell_contact_condition.h)
[Kernel source](../applications/ShellContactApplication/custom_utilities/fixed_face_penalty.h)

## N01–N03 geometry and physical gap

Both N01 patches give 100 mm². The final reference-to-current midsurface
distance is 2.95 mm and the physical gap is −0.05 mm with 2 and 4 mm
parent thicknesses. At kₙ = 2 N/mm³ the pressure is 0.1 MPa and each
plate has a 10 N contact resultant. Nodal forces agree with integration
of each shape function over the independent intersection. The N03
comparison holds the 3.05 mm midsurface distance fixed. Changing the
parent thicknesses from (3, 3) to (2.1, 4) mm changes the initial face
gap from 0.05 mm to zero. At 0.025 mm closure the touching case carries
5 N while the equal-thickness case remains open. Both release on
opening.
[Full overlap](../results/modern_shell_contact/normal_contact_comparison.csv)
[Gap controls](../results/modern_shell_contact/physical_gap_checks.csv)

The N02 clipper computes intersections of the exact rational values of
the input coordinates. A separate Duffy quadrature integrates the nodal
force and moment reference over those polygons. For each deck the
explicit Cartesian pair list combines disjoint cell interiors on each
body, so a point in the rectangle intersection belongs to one pair
almost everywhere. The summed pair area matches the independent
50 mm² rectangle intersection and the final pressure gives 5 N for
opposite triangular diagonals, nonmatching triangular and quadrilateral
grids and both directions of mixed pairing. Swapping the bodies reverses
the normal and preserves the physical resultants by body. The four
disjoint family controls have zero area and force. S fails its
additional modern TRI3 full and partial controls at the same native
weight guard. Each failing deck is retained.
[Raw per-pair quadrature](../results/modern_shell_contact/overlap_area_comparison.csv)
[Per-pair forces and moments](../results/modern_shell_contact/mixed_pair_nodal_results.csv)
[Mixed and exchanged bodies](../results/modern_shell_contact/mixed_pair_comparison.csv)
[Stock full TRI3 failure](../results/modern_shell_contact/logs/S_n01_full_tri_launch.log)

## F01 friction and R01 rotations

In both families the upper-shell signed tangential force is −1 N in
the first stick step, −6 N in first and continued slip, and +6 N on
reversal. The normal force is 20 N at those targets. Both open steps
give zero traction. Recontact at the last accepted open displacement
gives 20 N normal and zero tangential force. Renewed tangential loading
starts in stick at −2 N with 15 N compression and a 4.5 N cap.
At the first slip cap the lower and upper contact moments about y
are +6 and +12 N mm. The corresponding support moments are −6 and
−12 N mm. The full support wrench about reference positions has
a +0.3 N mm y component. This balances the force couple
g₀**n** × **F**ₛ from the fixed noncoincident reference points.
Using the displaced midsurfaces gives +1.4 N mm at that step, illustrating
the difference from imposing finite-motion angular momentum balance.
[Friction data](../results/modern_shell_contact/friction_cycle_comparison.csv)
[Eccentric moment checks](../results/modern_shell_contact/eccentric_moment_checks.csv)

For in-plane rotations the offset term is tangential and a drilling
rotation about **n** gives zero offset motion. When only the upper
plate rotates with the corresponding affine midsurface displacement,
its displacement field varies the normal gap across the patch. The
common compatible infinitesimal rigid motion of coincident physical
faces gives a relative displacement at roundoff and less than 2e−16 N
of contact force in the first step. With a 0.03 mm reference gap the
same rotation gives (−0.00006, −0.00003, 0) mm of relative face
motion, equal to **ω** × (g₀**n**). The faces remain open in that
control. The checker uses the native condition RHS and subtracts the
separately assembled shell contribution when comparing support reactions.
[Rotation checks](../results/modern_shell_contact/rotation_kinematics_checks.csv)

## E01–E03 free equilibrium

All five free-DOF decks use the standard static Newton strategy, block
assembly, the structural displacement/rotation residual criterion and
Skyline LU. LU also handles the nonsymmetric slip contribution. E01
fixes all rotations and in-plane motion of the upper plate and leaves
its four vertical translations free. The initial −0.05 mm physical
gap removes the open rigid vertical mode. Uniform pressure determines
the common vertical motion, which has zero shell strain. Tributary
nodal loads reproduce the constant-pressure distribution. For both
families each of the four increments takes one Newton iteration and
one linear solve. Final displacements are −0.05 mm, pressure is
0.2 MPa, the lower support carries 20 N, and the residual L2 norm is
below 1.5e−12 in the solver coordinates.
[Free patch equilibrium](../results/modern_shell_contact/free_dof_equilibrium.csv)
[Newton history](../results/modern_shell_contact/global_newton_history.csv)

E02 uses a 20 × 20 × 0.5 mm clamped plate with one free center vertical
translation and three center rotations against an entirely supported
0.8 mm plate. A center load brings a 0.003 mm reference gap into
contact. The 2 N step is open. The 8 N step activates two quadrature
points. At 150 N the center moves −0.0186663 mm, 26 of 48 points are
active, and the peak sampled pressure is 2.48081 MPa. The resultant
is 200.395 N, of which 109.142 N acts on the free center. The remaining
force acts on prescribed boundary nodes. The lower support carries
200.395 N and the upper clamp has a −50.395 N vertical resultant.
The independent four-equation active-set solver uses the open elastic
element stiffness and its own interpolation, contact law and assembly.
At the same contact samples it agrees with the native result. Reintegrating
with dense independent points changes the final force by 2.12537 N and
the center displacement by 0.00004348 mm at fixed shell discretization.
This isolates the effect of contact quadrature. A shell mesh error
estimate would require a separate refinement study.
[Flexible plate](../results/modern_shell_contact/flexible_shell_contact.csv)
[Pressure samples](../results/modern_shell_contact/figures/flexible_pressure_samples.svg)

E03 prescribes an affine axial extension up to 0.045 mm over 20 mm
while retaining the free center response to transverse load. The two
laws share the same nine increments, properties, solver and contact
pair list. At the peak, normal and signed tangential contact resultants
on the upper shell are 183.907 N and −54.359 N. There are 20 sliding
and two sticking contact points. All 80 slave section layers have
committed plastic strain, with a maximum equivalent plastic strain
of 0.00122654. The maximum center rotation magnitude by component is
0.000267 rad. The strains, stresses and equivalent plastic strains
come from the serialized active layer state after finalization. On
unloading to a 0.02 mm extension the plastic strain remains while the
maximum equivalent stress falls to approximately 40.35 MPa. The
projected and constrained comparisons use the same discrete loading
path and the Task 06b material interpretation. The maximum paired
differences are 3.03e−7 MPa in layer stress, 8.00e−13 in equivalent
plastic strain and 3.65e−10 N in contact force or support reaction.
The 32 accepted free-DOF increments have a maximum mixed solver
residual of 1.56e−7 against the declared 1e−6 bound. The trace also
records the residuals separately in N and N mm. Prescribed patches
are judged by reactions and equilibrium and carry no free-DOF
convergence evidence.
[J2 comparison](../results/modern_shell_contact/elastoplastic_contact_comparison.csv)
[Committed layer data](../results/modern_shell_contact/contact_material_layers.csv)
[Task 06b controls](structural_benchmark_findings.md)

## Native local system, history and input boundaries

The probe checks the actual equation vector, dof list and current and
previous values vectors, and independently calls combined and separate
LHS and RHS evaluations. Each of the four templates is differentiated
in open, frictionless, sticking and sliding states with the committed
history held fixed. The native result is compared to −dRHS/dq for every
column using distinct displacement and rotation steps and a 10 mm scale
for the combined norm. The worst scaled relative error across all
672 column checks is 5.34e−11. The sliding tangent includes the measured
normal derivative of the friction cap and is nonsymmetric. The
independent branch checks confirm a smooth stencil.
[Local interface](../results/modern_shell_contact/native_local_system_checks.csv)
[Tangent errors](../results/modern_shell_contact/contact_tangent_checks.csv)

Repeated evaluation, discarded sliding and opening trials, accepted
sliding, accepted opening and recontact agree with an independent
committed-slip reference. Conditions sharing contact Properties keep
separate histories. A dedicated one-iteration probe at tighter solver
tolerances recorded five native Newton failures. The standard
`AnalysisStage.RunSolutionLoop` calls finalization even after a
false solver return, and the static scheme finalizes the conditions.
The observer for the qualified campaign aborts before commitment on
a failed free-DOF step. The standard solver path therefore provides
no rejected-step rollback guarantee. The bounded input probes record
the runtime messages for orientation, rotation DOF, penalties, shared
nodes, duplicate and self pairs, geometry validation, clone and
restart.
[History and solver lifecycle](../results/modern_shell_contact/contact_history_checks.csv)
[Native validation messages](../results/modern_shell_contact/input_validation_checks.csv)

## Stock configuration comparison

The original C01a MITC4 physical-gap and friction cases already use
the modern shell and wrapper. Their dedicated C01b counterparts share
the shell geometry, thicknesses and displacement commands. In the
gap case the tested stock midplane stays 2.95 mm from the other
midplane and its contact reaction remains zero. The candidate reaches
10 N with −0.05 mm at the physical faces. In the friction case the
candidate reaches 20 N normal, 6 N tangential and direct rotational
contact moments, while the stock physical case remains inactive.
The C01a positive stock control activates on midsurface penetration
and develops tangential force. Its assembled mortar pair contains
translations only. This comparison covers the inspected shared-node
stock nodal penalty mortar decks. The normalization and discrete
operators differ from integration of pointwise penalty tractions.
[Matched comparison](../results/modern_shell_contact/stock_candidate_comparison.csv)
[C01a findings](stock_shell_contact_findings.md)

## Reproducibility and C02

The evidence stores pair counts, samples, native local-system dimensions,
activation counts and analysis/observer timing. The timing columns
include observation and assembly work and do not assign a standalone
production kernel cost. The portable manifest covers required CSV/JSON,
figures, input decks, code and successful and failed logs. The
regenerable manifest tracks scratch output and the observer binary.
The fresh campaign exactly reproduced the non-timing records in all 20
engineering tables. The standalone segmentation replay outcomes are
retained independently of that numerical comparison.
[Acceptance metrics](../results/modern_shell_contact/acceptance_metrics.json)
[Reproduction](../results/modern_shell_contact/REPRODUCE.md)
[Fresh campaign comparison](../results/modern_shell_contact/reproduction_comparison.json)
[Portable manifest](../results/modern_shell_contact/portable_evidence_manifest.json)

For C02, extend the tests across orientations and committed histories,
with explicit smooth-stencil and transition classifications. Include
near-edge overlap and a controlled quadrature study of a nonuniform
active set. Address the unsuccessful-step finalization behavior before
qualifying solver-level rollback. Keep moving projection, finite rotations,
history transport and restart on their separate gates.
