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
  `5/6 · t²/(t² + 0.1·h_max²)` (for the test patch `h_max = √2·L`, factor
  0.79365…); no plastic transverse-shear coupling exists in the wrapper.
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

- Max resultant error vs analytical: **6.9e-7 MPa-equivalent** (force/length
  units); membrane-bending coupling block ~1e-12 (zero for the symmetric
  section, as expected).
- Section 8×8 tangent vs analytical: max relative error **3.0e-6**; vs the
  natively assembled wrapper tangent: consistent to machine precision.
- Transverse shear stiffness matches the Stenberg-corrected elastic value
  exactly (analytical check in the driver).

## 5. Elastoplastic section verification (`section_plastic_comparison.csv`)

Deterministic prescribed section histories A–F (uniform membrane plasticity,
pure bending through first yield, progressive partial yielding, combined
membrane+bending asymmetric states, unloading/reloading, nonproportional
loading), projected and constrained inner laws, 5-point quadrature:

- Max trial-resultant error vs the independent per-point modal-BE reference:
  **2.8e-8** (force/length units); all 108 rows OK.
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
- Cases: elastic, uniform plastic membrane, partial bending, asymmetric
  membrane-bending, nonproportional plastic — all rows OK.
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
- **Finding (deferred, element-level, deterministic reproducer retained):**
  a finite rigid in-plane rotation about z imposed through the displacement
  field `u = (R_z(0.6t)−I)x` with `move_mesh_flag=true` produces a nonzero
  self-equilibrated reaction in both pinned corotational elements
  (max |R| ≈ 1.2e3–3.2e3 N, |M| ≈ 7e3–1.1e4 N·mm, growing with the angle;
  16 rows `FINDING_ROTATION_SPURIOUS` in the `*_corotational_rotation`
  examples). Rigid translation is exactly stress-free, and the same wrapper +
  law is exact in the linear elements and at section level, so this is a
  property of the pinned corotational coordinate transformation (frame
  extraction vs nodal rotation handling), not a constitutive-integration
  defect. Deferred to Task 06b / upstream; no element code was modified.
- Direct element-call rotation probes are marked `HARNESS_LIMITED`: the Python
  harness cannot drive the elements' `FinalizeNonLinearIteration` quaternion
  accumulation, so the analysis-level examples above are the authoritative
  corotational controls.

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
2. Corotational finite in-plane rotation not stress-free — see §10; reproducer
   examples `*_corotational_rotation`.
3. Projected law does not expose `PLASTIC_STRAIN_VECTOR` at element level —
   surface outputs return zeros; history verified at section level.
4. MITC4 bending GP surface stress differs from the exact section value by up
   to 5e-4 relative at yield onset (interpolation, not wrapper).

## 13. Recommendations for Task 06b

- Use the linear CSDSG3/MITC4 patches as the constitutive-coupling baseline;
  add free-DOF bending and small-strain equilibrium cases (Task 06b scope).
- Investigate the corotational rotation finding upstream (frame extraction vs
  nodal drilling rotation) before using corotational elements under finite
  in-plane rotation.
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
