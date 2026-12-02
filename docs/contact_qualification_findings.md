# C02 fixed-reference shell contact qualification

| Gate | Status | Qualified scope |
|---|---|---|
| C02-A | PASS | Geometry, coordinate covariance, virtual work, derivatives and independent point, pair and material histories |
| C02-B | PASS WITH DOCUMENTED LIMITATIONS | Accuracy of fixed quadrature against clipped affine regions and independent friction histories |
| C02-C | PASS | Verified termination before accepted-step finalization and reproducibility from a fresh model |

The tested V1 condition uses explicit fixed pairs, a fixed reference overlap,
projection and normal, planar parallel TRI3 or affine convex QUAD4 faces,
infinitesimal rotational offsets and small relative motion. It integrates
pointwise penalty pressure and Coulomb friction. The production contact,
material, structural element and solver implementations are the original ones.
[Gate and execution summary](../results/contact_qualification/gate_summary.json)

## Baseline and dependency

Kratos v10.4.3 Release at `96bad120e292818e24589cb5edc5a1237c89c550`
ran on Debian WSL2 with GCC 13.3, CPython 3.13.5 and a Ryzen 9 9950X3D.
OpenMP, OpenBLAS and MKL each used one thread. The loader maps the G01b
A+B Core and the selected G01d A+B2 interposition. It also maps the existing
ShellContactApplication and the fused projected-law binary. The complete
paths, hashes, compiler settings and loader resolution were recorded before
and after the campaign.
[Initial metadata](../results/contact_qualification/metadata.json)
[Final metadata](../results/contact_qualification/metadata_final.json)

The original full and partial overlaps gave 100 and 50 mm², respectively,
with 10 N at the final target in each case. The four partial-overlap pair
areas were 31.25, 6.25, 6.25 and 6.25 mm². The portable and native contact
tests, five original launchers, 24 C01b launchers, fused-response contracts,
06a.1 section histories and B02/P01 completed in the baseline. The final
regression repeated representative cases including elastic flexible and
elastoplastic contact. C01b's intermittent standalone G01d translated-edge
classification remains a dependency limitation. C02 used the deterministic
full and partial benchmark controls and the verified binary fingerprints.
[Baseline](../results/contact_qualification/baseline_regression.log)
[Final regression](../results/contact_qualification/final_regression.log)
[Partial-overlap raw samples](../results/contact_qualification/baseline_normal_partial_overlap.json)
[Historical G01d limitation](../results/modern_shell_contact/segmentation_environment_checks.csv)

## C02-A geometry, tangent and history

Seed 625859 generates 64 bounded affine polygon pairs per template. Eight
explicit cases per template add full and partial overlap, small positive
area, containment, disjoint, edge and vertex touch, and skew cases. All
288 fixtures passed with 259 positive-measure intersections. Exact clipping
uses the represented input coordinates and independent triangle quadrature
for first moments. Native weights, independent geometry and reconstructed
quadrature were compared without rescaling. The largest area and first
moment errors were 1.57e−13 mm² and 8.53e−13 mm³. Rotated frames include
oblique normals with mixed signs, an in-plane rotation and exchange of
physical roles. The largest covariance tangent error was 2.39e−14.
[Geometry and inputs](../results/contact_qualification/C02-A/geometry_checks.csv)
[Coordinate covariance](../results/contact_qualification/C02-A/orientation_covariance.csv)

Under a length factor s, the coordinates, thickness, gaps and translations
scale by s, rotations retain their numerical value and kₙ and kₜ scale
by 1/s. Pressure stays fixed, force scales by s² and moment by s³. The
scaled stiffness scales by s. The sweep used s = 0.25, 1 and 4. Coordinate
covariance transforms the complete reference problem with a proper
rotation, including the axial rotation components of the DOFs.
[Scale checks](../results/contact_qualification/C02-A/scale_checks.csv)

The oracle independently assembles the relative-motion map B and computes
RHS = −∫Bᵀt dA and LHS = ∫BᵀCB dA, with
t = −p n + τ. In sliding, τ = μp e, where e is the tangential trial
direction. Differentiating gives a direction term proportional to
μp kₜ / |τ_trial| times (Pₜ − e⊗e), and the pressure term −μkₙ e⊗n.
The latter gives the observed nonsymmetry. The point traction and tangent
are inferred independently from native uniform-response resultants and
translation blocks. Pointwise branch labels for distributed targets come
from the independent oracle at the native quadrature coordinates.

The 68 native matrices cover 2,856 columns using four perturbations of
q_scaled = (u, Lθ). With T = diag(I, I/L), the work-conjugate quantities
are TᵀR and TᵀKT. Every column had a branch-preserving perturbation at
every sample. The worst best-column scaled relative error was 6.29e−11.
Separate versus combined local responses and the DOF/equation order
agreed. Distributed cases included open, stick and slip within the
triangular and mixed templates. The QUAD4/QUAD4 target sampled open and
slip states. Virtual work agreed within 2.09e−17 N·mm. Reference force
lever arms and eccentric moments produced the expected wrench
g₀n × Fₛ about the stated origin. Its maximum component was 0.228 N·mm.
Using displaced midsurfaces raised the maximum moment mismatch to
4.42 N·mm on the tested paths, illustrating the fixed-reference
approximation.
[Native derivatives](../results/contact_qualification/C02-A/native_tangent_checks.csv)
[Branch-preserving stencils](../results/contact_qualification/C02-A/tangent_branch_coverage.csv)
[Virtual work](../results/contact_qualification/C02-A/virtual_work_checks.csv)

The two-dimensional path covers proportional and nonproportional slip,
direction change, reversal, and a pressure increase and decrease at fixed
tangential target. Repeated and discarded trials preserve committed history.
An accepted opening resets the tangential spring reference at the open
target. The separate-pair probe uses distinct nodes and shared contact
Properties. In the coupled shell fixture the isolated contact-only
finalization changed the native friction probe by 57.32 N and left all
committed material fields identical. Finalization of the shell-only
submodel part changed the layer α by 0.001482 with zero contact-probe
change. Material history was observed directly through serialized layer
state. Contact history was inferred through independent predictions at
fixed RHS probe targets.
[Friction path](../results/contact_qualification/C02-A/friction_history_checks.csv)
[History ownership](../results/contact_qualification/C02-A/history_ownership_checks.csv)

At each sample the recoverable tangential penalty energy is
ψₜ = kₜ‖eₜ‖²/2 with eₜ = τ/kₜ. The returned traction and the committed
slip increase give nonnegative sliding work τₙ₊₁·Δs. With both
endpoints on the compression update, the endpoint rule satisfies
τₙ₊₁·Δuₜ = Δψₜ + τₙ₊₁·Δs + kₜ‖Δeₜ‖²/2. The last term is the
endpoint integration term and is distinct from dissipation. The largest
integrated slip dissipation was 1.447 N·mm. The open reset removed up to
0.0648 N·mm of stored tangential spring energy in this path. Work from
changes in imposed closure is tracked through Δ(p²/(2kₙ)). Changing
normal pressure also changes the friction cap. The pressure derivative
couples into the tangential traction, so the sliding law has no smooth
single potential whose Hessian represents the coupled tangent.
[Work and dissipation](../results/contact_qualification/C02-A/friction_work_diagnostics.csv)

## C02-B fixed quadrature and active boundaries

For a width h active strip of breadth b, pressure
p(x) = kₙ α(h − x), with x ∈ [0,h], yields area bh, normal force
bkₙαh²/2, and center of pressure x = h/3. This closed form validates
the independent clipped-polygon polynomial integral. The 152 cut positions
span all templates, from open to full activation. On these fixtures the
maximum normal force error was 0.145 N, pressure first-moment error
0.859 N·mm and normal tangent error 15.91 N/mm. The exact region gave
positive force at 29 targets with no active production sample. The
discrete force is continuous across sample activation. Its derivative
changes by the sample contribution. Same-rule RHS comparisons and the
smooth-state derivative checks distinguish this quadrature behavior
from an assembly error.
[Analytical checks](../results/contact_qualification/C02-B/analytical_active_region_checks.csv)
[Boundary sweep](../results/contact_qualification/C02-B/active_boundary_sweep.csv)
[Force and tangent figure](../results/contact_qualification/figures/tangent_vs_gap.svg)

Independent Duffy orders 4 to 96 carry their own point histories through
uniform sticking, uniform sliding, varying pressure, mixed branches and
nonproportional return. Relative to the order-96 numerical integral, the
production maximum tangential force difference was 0.203 N and eccentric
moment difference 0.406 N·mm. Order 64 differed from order 96 by up to
0.000105 N tangentially and 0.000209 N·mm in eccentric moment. The scaled
tangent remains more sensitive to the active boundaries. The maximum
order-64 to order-96 difference was 0.160 N/mm, compared with up to
5.21 N/mm for the production rule.
[Frictional quadrature](../results/contact_qualification/C02-B/frictional_quadrature_checks.csv)
[Pressure first moment](../results/contact_qualification/figures/pressure_first_moment_convergence.svg)

At 150 N the C01b 2×2 plate gives a normal contact resultant of 200.395 N.
Reintegration of its accepted displacement at fixed configuration reduces
the resultant by 2.883 N (1.44%). Solving equilibrium again on the same
shell mesh with the dense discrete contact reference reduces it by
2.125 N (1.06%). With unchanged production quadrature on a 4×4 plate,
the midpoint displacement changes from −0.01867 to −0.02952 mm and
the contact resultant is 200.071 N with 98 active samples. The mesh
refinement keeps the center point load, supported lower plate and
clamped perimeter. It changes the shell interpolation as well as
contact sampling. Each mesh uses one matching pair per overlapping cell
and covers exactly 400 mm².
[Fixed configuration and equilibrium](../results/contact_qualification/C02-B/flexible_shell_quadrature.csv)
[Mesh comparison](../results/contact_qualification/C02-B/flexible_shell_mesh_refinement.csv)
[Spatial pressure at sampled points](../results/contact_qualification/C02-B/flexible_shell_pressure_samples.csv)

| Future integration option | Benefit and cost | Derivative and history implications |
|---|---|---|
| Higher fixed order | More samples improve force and moment for a preselected static overlap. Cost increases with samples per pair. | Keep one rule within a run and differentiate the same discrete response. Starting with a denser rule keeps point ownership fixed. |
| Affine active-region clipping | Exact pressure and pressure moments for frictionless planar affine gaps with clipped polygons. | Moving integration bounds change the derivative of the integral. The zero-pressure boundary contributes zero traction work in this case. Frictional history introduces a separate transfer question. |
| Fixed subcells | Increase spatial resolution for affine and bilinear fields with simple cell bookkeeping. | Fixed point identities preserve history ownership. Discrete tangents still change at individual sample crossings. |
| Adaptive subcells or stick/slip splitting | Concentrate effort near branch changes at additional geometric and assembly cost. | Sample creation and deletion require state transfer, verification of dissipated work and consistent differentiation. Moving overlap adds projection and history transport. |

With future moving overlap, even a fixed order would rebuild points when
segmentation changes. Fixed subcells retain history naturally only
while their physical support and identity persist. Clipping can be
applied after an updated projection for frictionless affine gaps.
Adaptive splitting would need a history transfer that follows both the
overlap and the moving stick or slip boundaries.

## C02-C safe increment acceptance

The pinned stage advances time and clones the solution-step buffer. The
step initializer applies constraints and processes, calls Predict and then
initializes the solver step. The Newton strategy updates nodal values and
element state, calls nonlinear iteration callbacks, checks convergence and
computes reactions. The structural solver propagates its actual Boolean
result. The standard stage discards that result and calls solver and process
finalization followed by the output callback. The static scheme finalizes
both elements and conditions. Source pointers and file fingerprints are
archived separately from the native call trace.
[Pinned source audit](../results/contact_qualification/C02-C/lifecycle_audit.json)
[Callback trace](../results/contact_qualification/C02-C/finalization_call_trace.csv)

Six structural targets failed in one real Newton iteration with four free
DOFs. The six target pairs cover sliding, opening, projected and constrained
plasticity, and the two combined cases. Force residual L2 norms ranged from
1.032 to 121.513 N. Before finalization, the friction probe and committed
plastic state still matched the accepted prefix. Standard finalization
changed a nodal friction probe by 16.962 N in the sliding case and by
18.255 N in the opening case, where no trial sample remained active.
For the combined projected case the same rejected target changed a
friction probe by 11.020 N and increased maximum committed equivalent
plastic strain from 0.000804649 to 0.001914624. In the separate material
control, the projected and constrained maximum α both increased from
approximately 0.000799466 to 0.001903770. The corresponding diffs in
committed plastic strain, stress and dissipation are archived.
The reported layer dissipation is energy per unit volume in MPa. Contact
work in C02-A is integrated over the interface and reported in N·mm.
[Actual failed targets](../results/contact_qualification/C02-C/failed_step_reproducer.csv)
[Opening](../results/contact_qualification/C02-C/opening_history_comparison.csv)
[Material histories](../results/contact_qualification/C02-C/material_commit_comparison.csv)

The opt-in verification stage accepts only the native Boolean `True`.
It terminates with process status 2 when the solver returns false or an
ambiguous result. For all six native rejections the guarded run retains
the same trial solution and stops before accepted finalization and output.
The accepted prefixes reproduce nodal displacements, reactions, Newton
counts, layer state and inferred contact history with one finalization and
output per accepted step. A separate model replayed the accepted combined
prefix and converged at a valid alternative continuation. Its result
exactly matched the uninterrupted standard run of that accepted history.
This is safe termination and fresh-model reconstruction. The failed
model remains advanced and its trial nodal, EAS and solver state may have
changed.
[Verification stage](../scripts/taskc02/fail_fast.py)
[Successful path comparison](../results/contact_qualification/C02-C/fail_fast_success_controls.csv)
[Rejection checks](../results/contact_qualification/C02-C/fail_fast_failure_controls.csv)
[Fresh replay](../results/contact_qualification/C02-C/fresh_model_replay.csv)

A future retry transaction needs an accepted model boundary before time
advance and controlled process side effects until acceptance. The state
inventory covers nodal buffers, IDs and constraints, coordinates,
ProcessInfo, corotational history, EAS modes, section and layer instances,
contact projection and history, Newton caches and process state. In
particular V1 contact rejects cloning and restart. A future retry test
must establish full state restoration and equality to an independent
fresh-model continuation for a rejected opening and a coupled plastic
sliding attempt.
[State restoration inventory](../results/contact_qualification/C02-C/rollback_state_inventory.json)

## Reproducibility

The portable package includes required tables, figure sources, input
decks, per-executable working directories and exit statuses. The separate
regenerable inventory fingerprints scratch histories and output.
The independent reproduction matched all 15,552 numerical rows across
28 tables and loaded the same library fingerprints.
[Reproduction commands](../results/contact_qualification/REPRODUCE.md)
[Reproduction comparison](../results/contact_qualification/reproduction_comparison.json)
[Execution index](../results/contact_qualification/execution_index.log)
[Portable manifest](../results/contact_qualification/portable_evidence_manifest.json)
