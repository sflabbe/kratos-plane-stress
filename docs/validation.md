# Validation status of this extraction

## Task 03a · Clean native baseline

Kratos v10.4.3 at `96bad120e292818e24589cb5edc5a1237c89c550` compiled
with GCC 13.3.0 in Release on Debian WSL2. Python loaded both staging
applications from the shared installation. The direct native suite passed
9/9 after its driver adopted the standard Initialize-before-Check lifecycle.
All four original constitutive launchers ran and passed the canonical
reaction checks. Four of five staged contact cases passed. The partial
TRI3 case stopped at initialization with a half-area pair and zero
quadrature weights. [Native baseline](native_baseline_findings.md)

The native C++ segmentation diagnostic reproduced G01, G02 and G03 with
both template specializations. [Mortar baseline](mortar_segmentation_findings.md)

## Task 03b · Native plane-stress J2 qualification

Kratos v10.4.3 `96bad120-Release` on Debian WSL2 (GCC 13.3.0, CPython 3.13.5), stock Core with the staging extension from the shared install. Preflight native suite 13/13, then `tests.test_projected_qualification` 8/8, exit 0. Projected law vs independent modal BE: worst 8.64e-11 MPa over 94 increments / 15 histories (target 1e-4). Constrained H=0 vs BE and independent 3D reference: worst 5.6e-7 MPa (target 0.005), no substepping triggered. Analytical tangent vs fixed-history central FD: best 2e-15 to 4.5e-11 relative Frobenius (target 1e-6), continuum-tangent negative control separated by 0.048-0.82. State management 12/12. Stock re-runs match archived Task 01 results within 1e-6 MPa and preserve the finite-step-vs-exact-BE distinction. Modern-shell elements, wrapper and law registrations verified at runtime; no CSDSG3 compatibility claimed. [Findings](projected_qualification_findings.md)

## Task 03b.1 · Coverage closure

Supplemental suite `tests.test_projected_coverage_closure` 7/7 with the original 03b suite re-run 8/8 (exit 0, archived in `results/projected_qualification/coverage_closure/test.log`). Random elastoplastic path (seed 20261208, 80 increments uniform ±0.004): 75 plastic / 5 elastic, 6 transitions, 180° flow reversal; worst supplemental stress error 3.36e-11 MPa. Native plastic increments from the committed interface: worst dep error 3.1e-16, flow residual 1.2e-15, alpha error 5.1e-15. Plastic nonproportional tangent (q_trial 489 MPa, 52° flow rotation): best 2.8e-11 rel. Frobenius, continuum control 1.21. Incremental uniaxial stress: max |sigma_yy| 9.2e-13 MPa. Near-transition tangent states pass on branch-preserving perturbation ranges; the h=1e-5 branch-crossing point is recorded, not asserted. Original 03b evidence unchanged. [Findings](projected_qualification_findings.md)

## Extraction snapshot

| Check | Result |
|---|---|
| Reference Python unit tests | PASS (3 tests; independent special-case formulas only) |
| Python syntax compilation | PASS |
| Bash syntax | PASS |
| Extraction and naming audit | PASS (all six original law implementation/header files retained; naming and one project-specific comment changed) |
| C++ compilation / linking | NOT RUN — Kratos source/build not available in this environment |
| Native material-point and shell suite | BLOCKED at import — `ModuleNotFoundError: No module named 'KratosMultiphysics'` |
| Upstream branch CI / maintainer review | NOT RUN |
| Redistribution clearance | NOT ESTABLISHED |

The original project contains reports and tests for the original implementations, including a projected J2 native MITC4 integration pass. Those results are not transferable as evidence of this renamed and re-registered application. The original source includes multiple material-state conventions (trial alpha for the constrained 3D-return law vs committed alpha for the projected law); these are deliberately retained for now and must be harmonized or documented before upstream integration. No mechanics changes were intended in the C++ extraction. The new shell patch drivers and tests require live verification, including the MITC4 enhanced-strain formulation and thin-shell integration. No full structural solve, bending or finite-strain validation is claimed.

## Canonical inputs revision

The gallery now contains four standalone `StructuralMechanicsAnalysis` cases. JSON, file links, mesh connectivity and application registration names were statically checked; no Kratos runtime was available. All VTK output and reaction targets remain unverified. The TRI3 element is legacy in v10.4.3, and MITC4 is not supplied with exact NENT because of the singular EAS risk. The low-level tests are retained separately.

Static gallery test: PASS (four cases, one identical launcher). Reference tests: 3/3 PASS. `tests.test_canonical_native` adds full standard-analysis reaction checks, not executed here.
