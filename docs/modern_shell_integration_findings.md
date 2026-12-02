# Task 06a — Modern shell integration and constitutive section qualification (findings)

Qualification of the three-component projected plane-stress J2 law (and the
elastic / constrained-3D / stock controls) as a material component of the
modern Kratos shell architecture on the pinned Kratos v10.4.3 Release
(`96bad120e292818e24589cb5edc5a1237c89c550`, GCC 13.3, Release, Python 3.13.5,
`OMP_NUM_THREADS=1`).

Evidence package: `results/modern_shell_integration/`
(`metadata.json`, `interface_audit.json`, all comparison CSVs, `summary.json`,
`test.log`, `logs/`, per-example run directories with `run.log`,
`input_hashes.txt`, `vtk_hashes.txt`, `reproduction_commands.txt`,
`evidence_hashes.txt`). Drivers: `scripts/task06a/`
(`section_verify.py`, `element_verify.py`, `gen_examples.py`,
`run_examples.py`, `finalize.py`, `kratos_section.py`, `element_harness.py`).
Canonical examples: `examples/structural_mechanics/modern_shell_validation/`
(14 examples, each a complete standard `StructuralMechanicsAnalysis` deck).

No production code was modified. No git staging/commit/push was performed; all
changes are unstaged for owner review.

## 0. Task 05b preflight closure

The archived Task 05b logs (`results/constitutive_optimization/test.log`,
`baseline/test_baseline.log`, `optimized/test_optimized.log`) record
`probe_exit=127` and `j2_projected_*_patch exit=1 vtk_files=0` — those runs were
invoked from a working directory without `MainKratos.py` /
`ProjectParameters.json` and are preserved unchanged as historical evidence.
They are **not** evidence of constitutive failure. The separately identified
successful rerun evidence lives in
`results/constitutive_optimization/preflight_rerun/`:

- `probe_rerun.log`: initial-state probe rerun against both the preserved
  baseline install (`.build/install-task05b-baseline`,
  `libKratosShellConstitutiveLawsCore.so` sha256 `5b85aad5…`) and the optimized
  install (`.build/install`, sha256 `5dfd40d9…`), with exact executables,
  sha256s, `ldd` output, exit=0, 640 rows each, and byte-identical
  `initial_state_baseline.csv` vs `initial_state_optimized.csv`.
- `examples_rerun.log` + `examples_baseline/` + `examples_optimized/` +
  `vtk_comparison.csv`: `j2_projected_shell_patch` and `j2_projected_mitc4_patch`
  rerun from their own directories on both installs, exit=0, 8 VTK files each,
  VTK trees byte-identical baseline vs optimized.

## 1. Native environment and loaded-library verification

- Kratos pin `96bad120e292818e24589cb5edc5a1237c89c550`; source tree revision
  and repo revision recorded in `metadata.json`.
- Optimized install `.build/install`: `libKratosShellConstitutiveLawsCore.so`
  sha256 `5dfd40d9…` (carries the Task 05b fused-response
  `PlaneStressJ2ProjectedLaw`); `libKratosCore.so` sha256 `fda39024…` is the
  stock Core (Core unpatched). The preserved Task 05b baseline library
  (`5b85aad5…`) was used only for the preflight rerun, never for Task 06a runs.
- Enabled applications: KratosCore, ConstitutiveLawsApplication,
  ShellConstitutiveLawsApplication, StructuralMechanicsApplication.
- All three verification drivers exited 0 (`logs/exit_status.txt`); all 14
  canonical examples exited 0 with 8 VTK outputs each (`example_run_summary.json`).

## 2. Interface audit (source + runtime; `interface_audit.json`)

Targets (all registered and instantiated at runtime):
`CSDSG3ThickShellLinearElement3D3N`, `MITCThickShellElement3D4N`,
`CSDSG3ThickShellCorotationalElement3D3N`, `MITCThickShellCorotationalElement3D4N`.

Section wrapper `ThicknessIntegratedIsotropicConstitutiveLaw` (upstream,
unmodified):

- Section (wrapper) strain/stress size **8**: components
  `(ε0, ε1, γ2 | κ3, κ4, κ5 | γ6, γ7)` = membrane, bending, transverse shear.
- Inner 3-component plane-stress law per thickness point: strain
  `ε(z) = (g0 + z·g3, g1 + z·g4, g2 + z·g5)`.
- Through-thickness: default 5-point Simpson rule, normalized weights summing
  to 1, multiplied by the thickness; layer 0 at `z = +h/2`, last layer at
  `z = −h/2` (verified against `quadrature()` replication and runtime calls).
- Resultants `N = ∫σ dz`, `M = ∫z σ dz` with the wrapper's sign convention
  (as implemented; the independent reference uses the same convention).
- Transverse shear is **elastic only**, with the Stenberg factor
  `5/6 · t²/(t² + 0.1·h_max²)`. This is 0.79365 for the unit-edge section
  fixture and 0.13889 for the 10 mm shell patch with `h_max = √2·L`.
- Material history: one cloned inner-law instance per thickness point per
  surface integration point; `InitializeMaterialResponse` /
  `FinalizeMaterialResponse` are forwarded per point.
- The elements request stress and tangent together
  (`COMPUTE_STRESS | COMPUTE_CONSTITUTIVE_TENSOR`), so the Task 05b fused
  response path is active for the projected law through the wrapper.
- CSDSG3 uses 3 edge-midpoint surface GPs; MITC4 uses 2×2 Gauss with EAS/MITC
  interpolation. Both instantiate the same wrapper with the same sub-law.

## 3. Independent section reference

`scripts/task06a/kratos_section.py` implements an independent reference that
drives one separate constitutive instance per thickness point through the same
discrete quadrature, using the qualified modal backward-Euler reference
(`verification.scientific_reference.modal_be_step`) for the projected and
constrained laws and independent native instances for elastic/stock. The
wrapper's own returned stresses are never reused as reference inputs.

## 4. Elastic section verification (`section_elastic_comparison.csv`)

Prescribed section states (membrane extension, shear, equibiaxial, pure
bending about each axis, twisting, combined, transverse shear) on the
5-point Simpson section vs analytical expectations:

- The archived maximum **6.9e-7** combines membrane, moment and shear
  components in the legacy numerical coordinates. See §15 for the
  dimensioned comparison and the corrected elastic reference.
- Section 8×8 tangent vs analytical: max relative error **3.0e-6**; vs the
  natively assembled wrapper tangent: consistent to machine precision.
- Transverse shear stiffness matches the Stenberg-corrected elastic value
  exactly (analytical check in the driver).

## 5. Elastoplastic section verification (`section_plastic_comparison.csv`)

Deterministic prescribed section histories A–F (uniform membrane plasticity,
pure bending through first yield, progressive partial yielding, combined
membrane+bending asymmetric states, unloading/reloading, nonproportional
loading), projected and constrained inner laws, 5-point quadrature:

- The archived mixed-component maximum is **2.8e-8** and all 108 rows carry
  the legacy OK status. See §15 for the separated membrane, moment and
  shear errors against the independent projected/constrained references.
- First yield occurs at the outer quadrature layers (z = ±h/2) as expected for
  the Simpson layout; elastic and plastic points coexist in partial bending;
  the membrane-bending coupling block becomes nonzero for asymmetric plastic
  states.
- `section_quadrature_refinement.csv` records convergence under thickness
  quadrature refinement (separate question from exact agreement).

## 6. Section-level consistent tangent (`section_tangent_comparison.csv`)

Full 8×8 section tangent vs central finite differences of the section
resultants (history held committed during perturbation; per-component
perturbations scaled to membrane/curvature/shear units):

- Smooth columns: FD relative error ≤ **2.0e-9**; vs the natively assembled
  wrapper tangent: **2.7e-17** (machine precision).
- The original OK statuses describe the filtered comparisons. The
  asymmetric and originally labelled nonproportional states do not establish
  full smooth-branch coverage. See §15 for uncommitted smooth trials and
  the new nonproportional history.
- Columns whose perturbation crosses a yield transition are classified
  separately (`classification` column); their larger FD values are the
  documented kink of the perfect-plastic yield surface, not a tangent defect.
- Tangent symmetry holds where mathematically expected
  (`max_tangent_asymmetry` ~ 0 on smooth branches).

## 7. Through-thickness material-history ownership (`section_history_checks.csv`, `element_history_checks.csv`)

All 9 + 2 checks OK, max diffs ≤ 2e-12 (mostly ~1e-18):
independent yielding at top/mid/bottom layers (asymmetric bending vs modal
reference), trial idempotence, trial-A-then-trial-B without commit, rejected
trial then accepted different target, multiple trials then one finalize,
unloading after asymmetric yielding, clone independence, reinitialization, and
independence between two distinct section-law instances and between two
distinct shell elements.

## 8. Canonical modern shell examples (`examples/structural_mechanics/modern_shell_validation/`)

14 standard examples (MainKratos.py + ProjectParameters.json +
StructuralMaterials.json + Mesh.mdpa + README), all run from their own
directory via `StructuralMechanicsAnalysis`, all exit=0 with 8 VTK files:

- 8 linear membrane patches: CSDSG3 + MITC4 × {elastic Kirchhoff E,
  projected P, constrained C, stock S}, prescribed affine history
  `sin(2πt)·(0.004, 0.002, 0.002)` covering elastic → yield → plastic →
  unloading → reverse reload.
- 2 corotational rigid-translation controls, 2 corotational deformation
  controls (translation-superposed), 2 corotational rotation reproducers.

Element-level patch checks (`shell_patch_comparison.csv`, 32 rows OK):
reactions = section resultants × edge length with max abs error **3.9e-9 N**
(rel ≤ 7.2e-13), equilibrium residual ≤ 2.8e-12.

Example-level reactions (`shell_reaction_comparison.csv`, 80 rows):
78 OK + 2 `OK_STOCK_ELASTIC_STEP1`. The stock law
`SmallStrainIsotropicPlasticityPlaneStressVonMisesVonMises` returns a pure
elastic predictor at `STEP==1 && NL_ITERATION_NUMBER==1`
(`generic_small_strain_isotropic_plasticity.cpp`, "first computation always
pure elastic"); the example solver converges in 1 iteration at every step, so
the committed step-1 stock state is the elastic predictor — it matches the
analytic elastic section response to 7.1e-6 N (rel 4.7e-10) and steps 2–8 match
the native per-layer reference to ~1e-8. This is the documented stock
integration behavior, not a shell-interface failure.

Corotational deformation examples match the Green-Lagrange-driven section
reference within 1e-2 relative (yield-scale floored denominator); CSDSG3 and
MITC4 agree with each other to all printed digits. The residual is the
finite-strain corotational kinematics vs the small-strain section law, not the
wrapper.

## 9. Prescribed curvature controls (`shell_bending_comparison.csv`)

Per-element prescribed curvature κ ∈ {2e-4, 1e-3, 3e-3} (elastic, first yield,
partially plastic) on both linear elements: per-GP top/mid/bottom von Mises
stress vs the section reference at z = ±h/2, 0 — max error **1.0e-10 MPa**
except MITC4 P at first yield/ elastic (**0.10 MPa, rel 5e-4**, MITC4
bending-interpolation difference at the GP; stress-based agreement still
5e-4 relative). Membrane force under pure bending ≤ 0.09 N (negligible vs the
bending force scale ~8.4e2–1.3e4 N). All 18 rows OK / OK_PS_NOT_EXPOSED (the
projected law does not expose `PLASTIC_STRAIN_VECTOR` at element level — it
returns zeros; its plastic history is verified at section level; the
constrained law's surface plastic strain matches the modal reference to
4e-16 on the first element).

## 10. Corotational controls (`corotational_checks.csv`)

- Rigid-body translation (move_mesh_flag=true, all 8 steps): max reaction
  force/moment **~1e-9 N / N·mm** for both corotational elements — no spurious
  stress, no plastic history. OK.
- Deformation with superposed rigid translation: matches the section reference
  per step (rows in `shell_reaction_comparison.csv`).
- **Rotation-constrained diagnostic (reclassified in Task 06a.1):**
  a finite rigid in-plane rotation about z imposed through the displacement
  field `u = (R_z(0.6t)−I)x` with `move_mesh_flag=true` produces a nonzero
  self-equilibrated reaction in both pinned corotational elements
  (max |R| ≈ 1.2e3–3.2e3 N, |M| ≈ 7e3–1.1e4 N·mm, growing with the angle;
  16 rows `FINDING_ROTATION_SPURIOUS` in the `*_corotational_rotation`
  examples). The deck fixes all nodal rotational DOFs at zero, making the
  shell orientations incompatible with the prescribed positions. Task 06a.1
  establishes stress-free response with compatible motion and the native
  static scheme. See §15.
- The original direct element-call probes retain their `HARNESS_LIMITED`
  status. Task 06a.1 uses the Python static strategy and scheme to dispatch
  `FinalizeNonLinearIteration` and reads the accepted orientations from the
  restart trace.

## 11. Wrapper material-call structure (observed)

Per section response the wrapper performs, per surface integration point:
5 thickness points × 1 combined inner-law response call (stress+tangent
together → the Task 05b fused path for the projected law), and 1 finalize call
per thickness point per accepted step. CSDSG3: 3 surface GPs → 15 inner calls
per element response; MITC4: 4 GPs → 20. Confirmed by source inspection and the
runtime call pattern in the audit; no production counters were added.

## 12. Compatibility limitations and reproducers

1. Stock-law elastic first computation at STEP==1/NL_ITER==1 — see §8; rows
   `OK_STOCK_ELASTIC_STEP1` with the analytic elastic reference recorded.
2. Prescribed in-plane rotation with fixed zero nodal orientations induces
   reactions — see §10 and §15; examples `*_corotational_rotation`.
3. Projected law does not expose `PLASTIC_STRAIN_VECTOR` at element level —
   surface outputs return zeros; history verified at section level.
4. MITC4 bending GP surface stress differs from the exact section value by up
   to 5e-4 relative at yield onset (interpolation, not wrapper).

## 13. Recommendations for Task 06b

- Use the linear CSDSG3/MITC4 patches as the constitutive-coupling baseline;
  add free-DOF bending and small-strain equilibrium cases (Task 06b scope).
- Apply the iteration-update convention verified in §15 when prescribing shell
  orientations alongside nodal positions.
- Keep the stock-law step-1 elastic behavior in mind when interpreting
  first-step stock reactions.
- Do not extrapolate the Task 05b material-point speedup to element/solver
  level; measure wrapper-level cost in 06b if needed.

## 14. Files

New: `results/modern_shell_integration/**`, `scripts/task06a/**`,
`examples/structural_mechanics/modern_shell_validation/**`,
`results/constitutive_optimization/preflight_rerun/**`, this document.
Modified: `WORK_PLAN.md`, `docs/VERIFICATION_PLAN.md`,
`docs/constitutive_optimization_findings.md` (preflight closure note),
`.gitignore` (narrow evidence exceptions). No production code touched.

## 15. Task 06a.1 verification coverage closure

The pinned v10.4.3 Release loaded the Task 06a fused projected-law library. All
four library hashes match the Task 06a records. Fresh runs passed both Task 06a
drivers, all 14 original canonical examples, 14 native regression tests, 22
qualification tests and 14 fused-response contract tests. Each example has
its own successful run log. Original examples, numerical evidence, logs and
Task 05/05b results remain archived. [Supplemental evidence](../results/modern_shell_integration/coverage_closure/)

### Rigid motions and covariance

The installed Static solver selects `StructuralMechanicsStaticScheme`.
Before each accepted step the fixture prescribes `x = R X + c` and lets the
native scheme and strategy run. Both transformations restore the converged
quaternion at step initialization. At iteration finalization they subtract the
last observed `ROTATION` vector, form the increment quaternion and multiply on
the left. The fixture therefore adds `log(R_next R_prevᵀ)` to the stored DOF
coordinates. For fixed-axis motion this sum is the axis times the angle.
At step finalization the transformation commits its quaternion. The native
read-only observer records it with full restart-trace precision and compares
its rotation matrix with the intended matrix at every accepted step. The
current frame comes from current positions and the reference frame from the
initial positions. [Source and lifecycle audit](../results/modern_shell_integration/coverage_closure/rotation_kinematics_audit.json)

Both elements passed translation, in-plane and out-of-plane rotations, combined
translation and rotation, rotation followed by its inverse, and a two-axis
rotation. The elastic amplitude sweep covered 0.0001, 0.1, 0.6 and π/2 rad
with eight increments per leg. Projected J2 repeated the suite at 0.6 rad,
with zero committed plastic history. Across 890 compatible accepted steps
including refinement the maximum orientation error was 9.44e-16, material
stress 1.87e-10 MPa, nodal force 2.02e-9 N, nodal moment 5.35e-9 N·mm, and
integrated half-contraction `½∫q·r dA` 1.58e-23 N·mm. Per-element residuals
agree with the negative of the nodal reactions. GP strains and resultants are
available in the rigid-motion CSV. The triangle uses its native B operators,
and the square uses Q4/MITC kinematics with observed EAS and local nodal
entries. Projected layer strains and stresses are read directly from the
restart trace. The elastic stresses and resultants are reconstructed from
the same strain observations and checked against public surface Mises.
[Rigid-motion steps](../results/modern_shell_integration/coverage_closure/rigid_motion_checks.csv)

At 0.6 rad, the 1, 2, 4, 8, 16 and 32 step compatible rotations stay at
roundoff after acceptance. The initial evaluation with previous-iterate
quaternions produces a residual that decreases with subdivision, and the
optional explicit scheme callback before solving gives the same accepted
out-of-plane response. Prescribing the logarithm of the absolute orientation
for a two-axis path produces a 0.176 maximum rotation-matrix entry error at
32 subdivisions. The zero-`ROTATION` controls produce a persistent force in
both elastic fixtures. In MITC4, setting the drilling coefficient to zero
eliminates that force to roundoff while the orientation is still wrong.
CSDSG3 drilling contributes through the membrane interpolation. The original
16 `FINDING_ROTATION_SPURIOUS` rows are rotation-constrained diagnostics.
[Refinement and constrained controls](../results/modern_shell_integration/coverage_closure/rotation_refinement.csv)

Four six-step reference/rotated pairs passed covariance with a 0.6 rad final
superposed rotation about `[1,1,1]`. The projected specimens were preloaded
plastically before rotation. Maximum differences were 3.71e-16 in scaled
strain, 9.92e-11 MPa in layer stress, 2.46e-16 in committed plastic strain,
1.04e-9 N in transformed force, and 2.46e-9 N·mm in transformed moment.
These are flat prescribed membrane histories with strains at or below 0.0035.
MITC4's public surface-Mises query leaves the provided-strain flag unset, so
the two tested laws use the Green–Lagrange strain of the wrapper's synthetic
`F` for that query. The query also passes the covariance check. The accepted
assembly and material history use the provided section strains. The public
output discrepancy is reproducible with the supplied covariance deck.
[Covariance comparisons](../results/modern_shell_integration/coverage_closure/rotation_covariance.csv)

### Section derivatives and elastic reference

The smooth trials were uncommitted and evaluated from identical committed
histories. Independent modal backward Euler gives the layer branches, listed
top to bottom. Central differences covered all eight columns and a mixed
direction at common branch-preserving perturbation sizes.

| Target | Layer branches | Scaled full relative error |
|---|---|---:|
| Fully elastic | EEEEE | 2.45e-16 |
| Uniform plastic membrane | PPPPP | 5.22e-10 |
| Symmetric partially plastic bending | PPEPP | 2.88e-11 |
| Asymmetric membrane–bending | PPPPE | 2.54e-11 |
| Nonproportional membrane–bending | PPPPP | 6.46e-11 |
| Elastic unload after asymmetric plasticity | EEEEE | 9.17e-16 |

Across the six accepted checks the largest relative column, block or mixed
direction error was 1.96e-9, below 1e-6. Independent implicit differentiation
of each modal layer and Simpson assembly agrees to 7.26e-14 relative at
worst. The asymmetric scaled coupling block has norm 3.41e4 N/mm and agrees
with independent assembly to 1.45e-14 relative. Dropping both coupling blocks
changes the full scaled matrix by 0.108 relative. The nonproportional trial
follows an accepted fully plastic increment and changes the normalized
plastic-flow tensor directions by 69.3–80.9°. These are Frobenius angles
on full strain tensors, with twice the weight on tensor shear in the inner
product. The transition-only control at committed yield shows different
forward and backward derivatives and is recorded separately.
[Tangent curves](../results/modern_shell_integration/coverage_closure/section_tangent_comparison.csv)
[Layer branches](../results/modern_shell_integration/coverage_closure/section_tangent_branch_coverage.csv)
[Transition control](../results/modern_shell_integration/coverage_closure/section_tangent_transition_checks.csv)

Kratos registers the `LinearPlaneStress` type as
`LinearElasticPlaneStress2DLaw`. It passes the wrapper check and gives
`A=hC`, `B=0`, `D=h³C/12`, and `V=sGhγ` with
`s=(5/6)h²/(h²+0.1ℓ_max²)`. The scaled analytical matrix error is 2.33e-16
and its derivative error is 4.85e-13 at worst. For the historical Kirchhoff
law, the wrapper synthesizes `F=I+sym(∇u)` from layer strain. The Cauchy
response recomputes Green–Lagrange strain, forms PK2 stress, pushes it forward
and divides by `det(F)`. Its returned tangent is the pushed material
matrix divided by `det(F)`. The chain-rule derivative of the wrapped
Cauchy stress includes the variation of `F` and its determinant. The
independently pushed matrix reproduces the original approximately 3e-6
relative discrepancy from the linear matrix at amplitude 1e-6. Amplitude
reduction gives convergence to the linear reference.
[Elastic comparisons](../results/modern_shell_integration/coverage_closure/section_elastic_comparison.csv)

### Material history and dimensional acceptance

Two section instances share the same actual Properties and inner prototype.
Each modern linear element family also has a two-element fixture with one
actual shared Properties. The first element yields while the second remains
elastic in the first two steps. The subsequent equal prescribed deformation
reveals different responses. At the single-element surface GPs, CSDSG3
uses a varying nodal drilling field with membrane displacement, and MITC4
uses bilinear nodal bending rotation. The native accepted histories show
distinct GP strains, plastic activation and layer stresses when unloaded or
reloaded. The active wrapper's full restart entries give direct evidence of
layer strain, stress and plastic strain. The largest surface GP errors
against independently advanced layer histories were 1.31e-10 MPa in stress
and 5.74e-16 in plastic strain. The ownership checks use the accepted
layer records from the restart trace.
[Shared Properties checks](../results/modern_shell_integration/coverage_closure/shared_properties_history_checks.csv)
[Surface GP checks](../results/modern_shell_integration/coverage_closure/surface_gp_history_checks.csv)

Use N–mm units for the supplement. Weight sums give membrane and shear
bounds `Σw δσ` in N/mm and a bending bound `Σw|z| δσ` in N·mm/mm.
Nodal tolerances use separate force and moment scales, 4700 N and 47000 N·mm.
Tangent scaling uses `q_s=S q`, `r_s=S⁻ᵀr` with curvature entries of
`S` equal to `h`, so the scaled tangent entries all have units N/mm.
The preserved legacy mixed resultant error cannot be read as MPa. The
fresh 72-row projected/constrained comparison separates the component
errors and preserves the 1e-4 MPa and 0.005 MPa material stress budgets.
[Acceptance metrics](../results/modern_shell_integration/coverage_closure/acceptance_metrics.json)
[Corrected resultants](../results/modern_shell_integration/coverage_closure/section_resultant_acceptance.csv)

The portable manifest lists the required inputs, scripts, logs, summaries,
and extracted fields, with raw and canonical LF hashes for UTF-8 files.
The separate manifest lists the 112 regenerable VTK files, their input
hashes and the exact command to recreate them. An export-only rerun matched
all 112 VTK files and all 13 supplemental CSVs. Reproduction requires the
pinned optimized Release installation; only the read-only observer is
compiled. Free-DOF convergence, arbitrary shell geometry and finite-strain
constitutive response remain outside this coverage.
[Reproduction commands](../results/modern_shell_integration/coverage_closure/reproduction_commands.txt)
