# kratos-plane-stress — upstream technical verification annex (revision 7)

**Date:** 2026-12-02

**Status:** revision 7, aligned with the upstream structural-element migration. The evidence ledger covers the pinned native constitutive, modern-shell and contact verification runs. Task 06b adds the bounded free-DOF structural campaign described in P4. Task C01b adds the bounded V1 physical-face contact qualification on the selected G01d environment. Publication clearance and upstream acceptance remain separate.

## Objective and scope

Determine whether a specialized plane-stress constitutive integrator improves Kratos Multiphysics, and contribute only the changes supported by evidence. Prefer the existing `ConstitutiveLawsApplication` over a new permanent application. Keep this repository as a small staging and reproducibility project, with canonical `StructuralMechanicsAnalysis` examples.

Two independent deliverables:

1. **Scientific:** reproduce and refine the September 2026 Comment on van 't Hof et al. (2023), emphasizing the non-radial correction, interpretation of their multiplier as an analytic lower bound, and efficient initialization of the classical scalar return.
2. **Software:** test existing Kratos laws first; propose a regression, bugfix, optimization or missing capability only when justified. A new public constitutive law is not a required outcome.

In scope: small-strain associated J2 with perfect plasticity and linear isotropic hardening, reversible normal-elastic no-tension (NENT), constitutive state and tangent, shell/membrane integration. Out of immediate scope: custom shell elements, finite-strain plasticity, fracture, commercial geometry, product instrumentation and new global solver strategies. Five-component plasticity and exact reduced incompressibility are separately gated future extensions; finite strain is deferred research (see P3 extension gates). Shell-face contact and Core geometry are separate tracks sharing the build, not the constitutive acceptance gates. See [contact verification](shell_contact_verification.md) and [work plan](../WORK_PLAN.md).

## Baseline and evidence ledger

| Item | Status |
|---|---|
| Supplied staging snapshot | Latest supplied `kratos-plane-stress-main (7).zip` (03b.1 evidence; reported d0c539a); separate owner-supplied WORK_PLAN revision 6 |
| Kratos baseline | v10.4.3, `96bad120e292818e24589cb5edc5a1237c89c550` |
| Staging implementation | Three C++ laws, external application, four canonical cases, tests and three technical documents |
| Static/reference tests | 4/4 passed in the preceding audits; preserve these tests |
| Native build, native tests, VTK/reactions | Task 03a compiled both staging applications in one pinned Linux Release tree. Native constitutive suite 9/9 after a driver lifecycle correction and four canonical launchers with reaction checks passed (stock Core). [Measured baseline](native_baseline_findings.md) |
| Rights | README says MIT; no LICENSE; `docs/validation.md` says redistribution clearance not established |
| Upstream overlap | Tasks 01/02 completed for perfect plasticity: stock finite-step flow differs from exact BE; refinement supports consistency. No stock defect established. See [S235](stock_s235_findings.md) and [replay](stock_replay_findings.md). |
| Manuscript | Comment v2 (2026-09-03) and superseded technical note recovered; study notes v1.1 refer to Comment v3, but v3 itself is not supplied in the companion ZIP |
| Independent numerical oracle | Earlier v2 harness not recovered; new v1.1 companion supplied separately, with independent constrained 3D oracle and archived full logs; short small-strain and finite-strain campaigns rerun during this revision |
| External verification | code_aster validation documentation and CalculiX 2.18 manual reviewed; case execution and version-specific equivalence pending; no exact NENT external solver established |
| Core/contact | C01a stock capability and segmentation diagnostics archived; G01b/c A+B passes 1,258 cumulative geometry configurations / 7,548 rows and 24 exact-integration tests; all five original contact cases pass on A+B. Eight mapper tests pass with a separate qualified two-value reference proposal. G01d selected combined A+B2: 1,258 configurations / 7,548 rows, 224 focused checks, 24 Core, 56 native mortar, 85 nightly, eight mapper with separate reference and five contact cases pass; grouped 5 failures/2 errors unchanged. Pinned Release interposition; master apply-check only. [G01d](mortar_geometric_membership_findings.md) |
| Projected C++ implementation | 03b/03b.1 qualified 3-component H=0 stress, state, smooth tangent; max 03b stress error 8.64e-11 MPa, supplemental 3.36e-11 MPa; constrained 3D max supplemental 8.24e-7 MPa. Flow-angle diagnostic fix pending 04. [Findings](projected_qualification_findings.md) |
| C01b fixed-pair shell contact | Both modern linear families and all four contact templates qualified on the selected G01d environment for the bounded V1 cases. Physical separation, penalty traction, eccentric moments, fixed-history derivatives, free equilibrium and MITC4 flexible J2 coupling are archived. The tested standard lifecycle finalizes unsuccessful Newton steps. C02 retains its separate qualification scope. [Findings](modern_shell_contact_findings.md) |
| C02 fixed-reference shell contact | A passed geometry, orientation, contact history and native tangents. B passed with documented quadrature limits. C passed safe termination and fresh-model replay after measured standard-path history changes. Transactional retry remains a separate future capability. [Findings](contact_qualification_findings.md) |

Distinguish source inspection, manuscript-reported results, independent audit results and tests actually run against compiled Kratos. Never transfer Python reference accuracy to native C++ without measurement.

## Upstream structural-element alignment (revision 7)

**Evidence, not an accepted implementation contract.** [Issue #14964](https://github.com/KratosMultiphysics/Kratos/issues/14964) explicitly proposes deprecating old shells, beams and trusses in favor of fewer maintained elements with current constitutive-law support; [#14457](https://github.com/KratosMultiphysics/Kratos/issues/14457) documents migration difficulties and temporary legacy names. [#13921](https://github.com/KratosMultiphysics/Kratos/pull/13921) and [#14284](https://github.com/KratosMultiphysics/Kratos/pull/14284) are relevant implementation history; [#15031](https://github.com/KratosMultiphysics/Kratos/issues/15031) shows migration work in GeoMechanics. These are structural plans, not proof of framework-wide consolidation or a scheduled removal date. The pinned [registration source](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/applications/StructuralMechanicsApplication/structural_mechanics_application.cpp) confirms the exact modern element names below. Registration is not proof of compatibility with any particular law.

| Target element | Role |
|---|---|
| `CSDSG3ThickShellLinearElement3D3N` | Primary new triangular small-motion validation |
| `MITCThickShellElement3D4N` | Primary new quadrilateral validation; retain existing projected patch |
| `CSDSG3ThickShellCorotationalElement3D3N` | Later rigid-rotation/objectivity and small-strain response verification |
| `MITCThickShellCorotationalElement3D4N` | Same later scope for QUAD4 |
| `ShellThinElement3D3N` and existing legacy decks | Frozen historical regressions, not primary upstream examples |

Use the existing element + `ThicknessIntegratedIsotropicConstitutiveLaw` + plane-stress sub-law architecture where verified. The current MITC4 example supplies the wrapper on the parent property and `PlaneStressJ2ProjectedLaw` in `sub_properties`. Do not assume that CSDSG3 accepts identical material input, that the wrapper handles each candidate/state/section output identically, or that a thick shell is equivalent to the old thin shell under bending. Qualify those interfaces directly. Do not write a replacement shell element, migrate unrelated beams/trusses, or broaden into finite-strain plasticity during 06a. Compare modern elements to independent references, not to legacy output as ground truth.

## P0 — Rights, license and provenance (parallel release gate)

- [ ] Establish authority to redistribute each implementation and the manuscripts/scripts, including employer-related material, third-party excerpts and notices. Record the decision privately; obtain written clearance where needed. Separate the software-rights analysis (UrhG §69b) from manuscript/other works (including §43 and contractual obligations); ask qualified counsel about the actual facts. Mathematical ideas/methods are distinct from protected expression and confidential information. Do not equate authorship with ownership of exploitation rights.
- [ ] Kratos uses BSD-4-Clause, including its advertising acknowledgement. Prefer BSD-4-Clause for authorized staging code to align terms, while treating the staging license and terms for a contribution to upstream as separate decisions. Confirm applicable file/application notices and contribution terms with maintainers; do not infer a CLA or additional requirement from silence in CONTRIBUTING.md.
- [ ] Only after authorization, add LICENSE, correct the README, include attribution/provenance and source headers, and audit history. Preserve applicable third-party notices and do not invent copyright ownership. If rights are unresolved, retain authorized private access only; no public extracted code or release. Consider independent implementation from public literature only after legal review, not as a cosmetic rename of extracted code.
- [ ] Public discussions must contain only material independently cleared for disclosure; no restricted source, internal details or unpublished manuscript without permission. Public-literature-only tests can be designed independently of the extracted implementation.

- [ ] External benchmark provenance: reference independently written problem definitions, numerical facts and cited sources. Do not copy GPL solver source/test decks, including code_aster `.comm` files, or FDL documentation passages into the BSD staging tree. Check the actual license of each external asset before redistribution. Run external solvers as separate optional executables/environments; do not make them dependencies of the Kratos implementation or relicense their inputs. Record source document revision and solver version separately.

**Exit (for public release/contribution):** scope of authorization and licensing documented; no unresolved distribution blocker. Private verification may proceed in parallel where authorized. No effective license is applied by this work plan.

## P1 — Stufe 0: upstream overlap and decisive test

**Historical first gate, now completed for perfect plasticity (Tasks 01/02).** Preserve the archived discriminator and replay; remaining overlap questions are open.

### P1.1 — Inspect the actual target

- [ ] Record the registration, implementation, material properties, integration rule, tangent selection, history semantics, supported stress measures and shell compatibility of `SmallStrainIsotropicPlasticityPlaneStressVonMisesVonMises` in pinned v10.4.3 and the current proposed target commit. Record the latter explicitly; do not rely on an unpinned master snapshot.
- [ ] Inspect `SmallStrainKinematicPlasticityPlaneStressVonMisesVonMises` (not an automatic equivalent), `ThicknessIntegratedIsotropicConstitutiveLaw` and `DamageDPlusDMinusPlaneStressMasonry2DLaw`. Check for other equivalent laws, including no-tension elasticity, before concluding any functionality is missing.
- [ ] Start with the stock Kratos application, not the extracted application. Use the confirmed v10.4.3 Windows x64 Python 3.12/3.13 wheels first (core and CLA); no staging build or WSL needed for P1. Verify installed package versions, not an inferred commit. Linux/WSL2 is for the later staging build. See archived Task 01 reproduction commands.

### P1.2 — First runnable discriminator: S235

Implement an independent, minimal material-point test using the registered stock law and its documented material setup. Configure associated von Mises, isotropic linear elasticity, perfect plasticity (zero hardening, correct yield/hardening curve settings), zero initial history, small strain, engineering shear and the appropriate stress-measure API. Check the law's `Check`/initialization and response flags. Use a real Triangle2D3 geometry, HARDENING_CURVE=3, positive FRACTURE_ENERGY (e.g. 1000 N/mm; repeat with another value and geometry size), zero initial history and a non-first plastic evaluation (STEP=2, NL_ITERATION_NUMBER=1). Stock first-step/first-iteration calculation bypasses plasticity even with prescribed strain. Check an elastic control; stress-only first, separate tangent run later. Commit exactly once per accepted increment. Use no custom shell element or staging-law dependency.

Inputs (N–mm–MPa): E = 210000 MPa, nu = 0.30, fy = 235 MPa, total target strain `(0.002, 0, 0)` with engineering shear. This is a prescribed strain state, **not** uniaxial stress. Elastic trial `(461.538461538, 138.461538462, 0)` MPa.

| Reference result | sigma_x [MPa] | sigma_y [MPa] | q [MPa] |
|---|---:|---:|---:|
| 2023 Eq. (39), direct radial interpretation | 264.395657 | 79.318697 | 235.000000 |
| 2023 Eq. (41), direct alternative correction | 313.211970 | 128.135011 | 272.739620 |
| Correct projected backward-Euler update | 269.24711778 | 105.39186073 | 235.000000 |
| Independent 3D return with final sigma_zz = 0 | 269.24711778 | 105.39186073 | 235.000000 |

Correct scalar multiplier: `kappa = 6.015418427215e-6 MPa^-1`. Retain the executed `tests/test_upstream_s235.py` diagnostic and archived stock results; repeat only when the target or configuration changes. Compare stress components and q, but do not assert identical one-step stresses for different discrete integrators. The stock integrator accumulates plastic increments using repeatedly updated flow directions; it stops at `F <= abs(1e-4 * threshold)` (0.0235 MPa at FY=235), not the staging exact-return tolerance. Its default tangent is SecondOrderPerturbation. Inspect both stress-only and stress+tangent costs later. Record failures and warnings.

For N=1,2,4,8,16,32,64,128,256, restart from virgin state and commit the same linear strain ramp in stock and an independent backward-Euler reference. Compare like N with like N and both against a refined reference (N=4096 is an approximation, not an exact continuum solution). The reference itself changes: (269.24711778,105.39186073) MPa at N=1, (269.97815235,111.34911129) at N=256, and (269.98576833,111.41824370) at N=4096. Do not treat the one-step 2023 radial result as a continuum target. Assess tolerance effects before interpreting refinement; at very small increments the stock yield tolerance may dominate. Preserve the 1e-4 MPa regression for the exact modal return, not as an unconditional stock pass/fail criterion. Follow with pure shear, equibiaxial strain, mixed normal/shear and committed nonproportional paths. A single stress state does not establish a general bug or shell compatibility.

### P1.3 — Early go/no-go decision

| Measured outcome | Candidate contribution |
|---|---|
| Setup/control failure, first-iteration elastic shortcut, warnings or tolerance-dominated result | Inconclusive; fix driver or characterize tolerance before reporting a defect |
| Different one-step stress, converges toward a common refined reference | Different discrete integrator; quantify accuracy/cost, no automatic bug claim |
| Persistent discrepancy beyond integration/tolerance effects under matching assumptions | Investigate with independent oracle; if confirmed, minimal bug reproducer, fix and regression |
| Correct stress but inconsistent derivative of the implemented discrete map | Tangent fix and discriminatory FD regression |
| Correct but convergence/robustness deficiency | Integrator or failure-handling improvement |
| Equivalent results, materially lower local cost | Specialized optimization behind existing interface, subject to maintainer agreement |
| Equivalent accuracy, robustness and cost | Tests/documentation only; no duplicate public J2 law |
| Linear hardening already works correctly | Keep constrained J2 as a private comparator/oracle; no separate upstream law by default |
| NENT behavior absent | Investigate dedicated law, but only with admissible element/solver evidence |

- [ ] Write `docs/upstream_overlap.md` with each registered candidate, measured behavior, concrete gap, reproducible test and proposed minimal change. Mark unknowns explicitly.
- [ ] If a meaningful gap exists, seek early maintainer feedback with the stock-only reproducer or a public-literature-only proposal, subject to P0. Do not file speculative bug claims or wait until the entire gallery is finished. Follow `subject/short-description` for upstream branches.

**Exit:** stock comparison run and archived, target versions identified, evidence-based scope decision for each law. If no meaningful gap exists, stop upstream implementation work for that law. The scientific track and useful verification tests may continue independently.

## P2 — Restore the scientific verification harness and establish native baseline

### P2.1 — Reproduce the Comment before broadening it

- [ ] Recover the original NumPy/SciPy scripts and fixed seeds, or reconstruct independent scripts transparently. The original v2 harness and Claude's `audit_j2_ps_v2.py` are not currently in the supplied staging ZIP. The v1.1 companion is a new implementation, not a byte-identical rerun; use it as an additional independent source, without replacing existing 03b oracles. If seeds or settings cannot be recovered, record new ones and distinguish independent reproduction from an exact rerun.
- [ ] Keep an independent 3D small-strain radial-return oracle plus a scalar bracketed Brent solve for target transverse strain enforcing final `sigma_zz = 0`. Implement full tensor shear contractions and committed history independently of the projected solver; do not share the production return-map kernel. Record root tolerances and convergence checks. At H=0 avoid using the staging constrained law as the only oracle.
- [ ] Implement the modal reference, direct interpretations of both published 2023 stress-recovery routes, S235 regression, seeded single-step and incremental paths, tangent checks and Newton convergence comparison. Verify against the original published equations and their multiplier convention, retaining an explicit distinction from unpublished implementation behavior.
- [ ] Export compact machine-readable results with seed, parameters, counts, maxima/quantiles, tolerances, solver version and commands. No generated result files masquerading as executed tests. Store small fixtures, not massive random arrays or build outputs.

Manuscript v2 targets (reported values, **not** universal acceptance tolerances):

| Experiment | Published-in-draft reference |
|---|---|
| 20,000 virgin states, strain SD 0.004 | 19,832 plastic; max component stress difference 6.821e-13 MPa |
| 200 paths x 50 increments, increment SD 2e-4 | 10,000 increments; max stress difference 4.87e-10 MPa; plastic-strain difference 1.54e-15; alpha difference 2.70e-15 |
| Three smooth plastic tangent states, central FD h=1e-9 | relative FD error around 1.6–2.1e-10; relative asymmetry around machine roundoff |
| 50,000 additional states | 49,547 plastic; no Newton overshoot; max six iterations at the draft tolerance |

If only new seeds are available, counts/maxima need not match exactly. Require agreement with the independent oracle under documented tolerances and explain any material deviation. Check bounds, residual, state increments and all failed solves, not only successful samples.

### P2.2 — Correct the mathematical narrative

- [ ] Cite Simo–Taylor directly at the spectral diagonalization and scalar return equation, not just in the introduction. The 1985 Berkeley report (candidate Eqs. 1.11a–c, 3.4–3.7 (recheck against the PDF before citation)) and the 1986 journal paper precede the modal formulation. Verify equation numbering separately for each edition; do not claim the classical operator, scalar equation or consistent linearization as new.
- [ ] Cross-reference van 't Hof et al. (2023), Eqs. 36–41; document multiplier normalization, Eq. 39 and Eq. 41 interpretation and the counterexample. Verify whether later papers, corrections or discussions already establish the lower-bound interpretation or convexity argument before claiming originality. A full novelty search remains pending.
- [ ] In the perfect-plastic range E > 0, -1 < nu < 0.5, fy > 0, define a = E/[3(1-nu)], b = 2G, m/d/t modal components and F(kappa) as in the draft. Cite classical modal factors and separate the new comparison from the old machinery.
- [ ] Rewrite the abstract and proof framing: F is decreasing and strictly convex; Newton is monotone from below from **any** admissible initial value in [0,kappa*], including zero. The 2023 multiplier is kappa_b = (q_trial/fy - 1)/b, a sharper analytical starting point and exact for zero mean mode; the monotonicity does not depend uniquely on this initialization. The upper bound kappa_a = (q_trial/fy - 1)/a is an invariant, not a required bisection bracket in exact arithmetic. Retain finite-precision safeguards and explicit failure reporting.
- [ ] Compare zero and lower-bound initialization under identical residual tolerance, iteration counting, trial states and code. Report distributions/maxima and failures; the independent audit observed maxima of 12 vs 6, not a universal factor-of-two speedup. Test pure modal cases, nearly elastic cases, large trial stresses and admissible extreme Poisson ratios. Do not extrapolate the perfect-plastic proof to hardening without a separate derivation.
- [ ] Use the available Comment v2 as the historical baseline; acquire actual Comment v3 before editing it (the study notes v1.1 cite v3 but are not the Comment); archive the September 2 technical note as superseded (its bisection recommendation predates the convexity proof). Add a provenance/versions note. Keep manuscript/source private until authorized; publication is independent of upstream acceptance.

### P2.3 — Build only the staging scope justified by P1

- [x] On Linux/WSL2, build clean pinned v10.4.3 with `scripts/build.sh` (Task 03a archived); record compiler, Python, CMake, Boost, flags and commands. Fix build/registration/import problems before altering constitutive algorithms. Run relevant stock tests before and after registration.
- [x] Task 03a ran `tests.test_native`, `tests.test_canonical_native` and the four canonical `MainKratos.py` entrypoints. Preserve existing tests; native failures or missing Kratos are failures in native jobs, not silent skips. Enable additional Kratos C++ testing only in a dedicated config when needed; avoid a new full build by default.
- [ ] Lightweight static/reference tests on each change. Cached native smoke job for relevant changes when practical; full native build/test nightly, on demand and before PR/release. Record toolchain and exact commit; measure actual CI cost rather than mandate full Kratos rebuilds on every documentation edit.

### P2.4 — External material-point references (optional executable comparators)

- [ ] **code_aster SSNP15 / V6.03.015 (B and L):** reproduce the published nonproportional traction–shear history for linear isotropic hardening in C_PLAN. B uses VMIS_ISOT_LINE; L uses VMIS_ISOT_NL reduced to linear hardening and De Borst plane-stress treatment. These are FE modelings of a homogeneous reference problem, not both literal zero-dimensional tests. Compare accumulated plastic strain with the analytical reference and stresses/strains with the independently executed solvers. Match the hardening definition (plastic modulus versus uniaxial post-yield slope), stress/strain components, load history and increment subdivision; do not feed a stress-driven history as if it were prescribed strain. Use a stress-control adapter or common FE boundary-value problem where needed. The projected H=0 law is not qualified for H>0 by this test. Verify the published deviations against the actual versioned validation document before quoting them; do not use them as a universal point-return tolerance. Refine the time discretization and isolate integration error.
- [ ] **code_aster COMP001 / V6.07.101 (A):** adapt the applicable VMIS_ISOT_LINE material-point cases in 3D and C_PLAN, especially equivalent rotated problems and tangent verification. Preserve rotation conventions (engineering shear) and match each material and path. A separate H=0 adaptation can exercise the projected law, but is not an exact reproduction of the published H>0 fixture. Keep P3's independent FD and negative controls; solver agreement alone cannot establish a consistent tangent.
- [ ] Read **R5.03.03** (De Borst) as prior art for reducing 3D models to plane stress. Its equilibrium-level constraint treatment is related to, not necessarily algorithmically identical with, the staging law's local transverse-strain solve. Do not attribute novelty to enforcing sigma_zz=0.
- [ ] Create optional external-runner fixtures only after P1; pin the code_aster release, model configuration, material constants, source case revision, units, output mapping and solver controls. Record actual failures and unavailable dependencies. Compare to analytical/reference Python results first; cross-code agreement is secondary. Do not copy original decks or import GPL implementation code.

**Exit:** independent references reproducible; manuscript claims properly attributed and bounded; relevant native tests run and results recorded. No production refactor until baseline discrepancies are understood. If scripts remain unavailable, deliver a clearly labelled reconstructed harness, not a claimed exact recovery.

### P2.5 — Study-notes v1.1 companion intake (Task 04; independent evidence)

The owner supplied `radial_return_J2_v1.1(1).zip` (December 2026). It contains `radial_return_J2_ste.tex/.pdf`, README, `j2_verify.py`, `finite_strain_verify.py` and generated tables/logs under `data/`. The notes' v1.1 editorial revision adds literature and mixed-control derivation; it does not change the supplied numerical scripts. Keep the companion distinct from the original manuscript v2 and the native staging tests. Import only with owner-approved provenance/rights; until then run from a separate private directory. Original source hashes:

- `j2_verify.py`: SHA-256 `257a4231596d737e9de276fd318a682cf659215db764ffdfa133b37acecc1517`
- `finite_strain_verify.py`: SHA-256 `583c4094b5cc575ad126aca8ca7671b541eccee5f23fea310f81686b72dfc025`

Reproduce in an isolated copy (Python with NumPy/SciPy):

```bash
python j2_verify.py          # short regression
python j2_verify.py --full   # full archived campaign
python finite_strain_verify.py
```

Roadmap revision 7 independently ran the short campaign (42/42) and finite-strain campaign (24/24), with NumPy 2.3.5, SciPy 1.17.0, single OpenBLAS thread; both returned zero. The full small-strain 42/42 result is archived in the supplied ZIP, not rerun here. Do not overwrite the supplied generated data or call the Python output a native Kratos result.

| Full archived Python evidence | 3 components | 5 components |
|---|---:|---:|
| Virgin samples (plastic subset compared to 3D) | 20,000 (19,830) | 20,000 (19,995) |
| Virgin max stress difference [MPa] | 1.68e-12 | 2.05e-12 |
| Incremental paths / increments | 200 x 50 | 200 x 50 |
| Incremental max stress difference [MPa] | 1.31e-12 | 1.19e-12 |
| Tangent vs FD, relative | 9.46e-10 | 8.88e-10 |
| Tangent vs Schur, relative | 2.20e-15 | 2.20e-15 |
| Newton trials (plastic) | 50,000 (49,532) | 50,000 (49,985) |
| Max corrections / overshoots (lower bound) | 6 / 0 | 6 / 0 |

Base seed 20260903; each component count uses seed + ncomp. Normal virgin strain SD 0.004, path increment SD 2e-4; E = 210000 MPa, nu = 0.3, fy = 235 MPa. The virgin comparison skips elastic states; 04 must still test both regimes. The companion Newton sweep is fixed-nu, lower-start only, not a zero-vs-lower parameter-range benchmark. The companion includes only selected tangent states; retain 03b.1 non-virgin and branch-preserving diagnostics. New 04 native data and independent references remain required; do not mark 04 done because Python passes.

- Correct 03b.1 flow angles via normalized dot product, zero-vector guard and clamp; preserve evidence and regenerate only affected diagnostics/hashes. Expected approximately 173.52 and 48.55 degrees in engineering-coordinate Euclidean metric; tensorial metric is distinct.
- Reproduce the second 2023 counterexample: E=210000 MPa, nu=0.3, fy=400 MPa, ey=-0.5 ex, zero shear, route (39) interpreted algebraically. Radial scaling stays on the elastic ray at approximately (352.1,-82.8) MPa at all later increments; associated exact BE tends toward (400,0) MPa in the proportional infinitesimal-theory limit. Compare matched increments at 40/400/4000 per 1% axial strain; verify actual paper equations and boundary conditions before attribution. The 5% endpoint is a mathematical diagnostic, not validation of physical small-strain steel at that deformation. No claim about authors' unavailable code. Treat Eq. (A2) hardening remark as hypothesis pending separate derivation.
- Attribute the classical scalar/spectral return and quartic to Simo–Taylor and Simo–Govindjee (1988, DOI 10.1108/eb023744); mixed-control Ritto-Correa and Camotim (2001), Valoroso and Rosati (2009 parts I/II). The notes also cite Alfano et al. (1998); 1999 ECCM paper was not located, cited indirectly. Verify bibliographic equations from actual sources; priority of particular bounds remains open. Do not conflate general mixed-control derivation with implemented tests or claim novelty for the block reduction. No manuscript rewrite in 04.

## P3 — Constitutive qualification and performance (selected scope)

- [ ] Compare stock J2, projected C++ and constrained J2 at H=0 using identical committed histories and independent oracle. Include uniaxial stress (solve lateral strain), prescribed uniaxial strain, biaxial loading, pure shear, unloading/reloading, reversal, nonproportional loading, rotational covariance and step refinement. Compare stress, full plastic strain (including transverse component if exposed), equivalent plastic strain and dissipation. Use independent hardening references for H>0; projected law has no hardening implementation.
- [ ] Check yield consistency, sigma_zz when accessible, nonnegative plastic dissipation, plastic incompressibility and monotonic alpha. Exercise constrained-law local failure, substepping and fallback; log whether fallback used. No automatic equivalence between a condensed/fallback tangent and the derivative of a substepped map.
- [ ] Verify NENT compression, mixed principal signs, slack, rotated strain, repeated eigenvalues, recovery and branch transitions. At switches use one-sided directional checks; no smooth FD assertion across a nonsmooth boundary. Preserve exact zero tensile stiffness, no hidden regularization. Check admissible compressive stress and reversible response, not damage evolution.
- [ ] Verify trial idempotence, fixed committed state in repeated global iterations, finalize/commit, reset, clone isolation, serialization/restart, response flags, stress/strain conventions, initial stress/strain semantics, invalid input and thread safety. Document differences in current `GetValue` trial/committed semantics rather than comparing unlike quantities.

### Tolerances and discriminating controls

Preserve every existing assertion. New targets below are provisional until measured with a compiled implementation; any relaxation requires a documented cause, a numerical error budget and a retained regression. Use stress/strain scales, explicit units and finite checks; avoid division by zero.

| Test category | Acceptance / provisional target |
|---|---|
| S235 exact single-step BE component values | abs error <= 1e-4 MPa for the specialized exact return; stock comparison follows P1 and accounts for discrete scheme and local tolerances |
| Projected smooth return vs 3D oracle | normalized stress error <= 1e-8 using max(fy, norm(reference)); report absolute errors too; tighten based on measured root tolerances |
| Projected yield residual | abs(q-fy)/fy <= 1e-8 for regular plastic steps; use a tighter production target where supported |
| Constrained regular yield/plane-stress residual | <= 1e-8 with stated stress scale, when observable; separately track substepping/fallback results and retain current 0.005 MPa comparison regression |
| Projected smooth tangent | target relative Frobenius error <= 1e-6 in a justified FD window; report minimum error and asymmetry; seek manuscript-level accuracy in its representative states without making 2e-10 a universal cutoff |
| Constrained regular tangent / NENT smooth branches | keep existing per-entry assertion max(2 MPa, 0.002*abs(FD)); add scaled norm check with provisional 1e-3 smooth-branch target; fallback regimes measured separately, not silently exempted |
| Canonical affine patches | preserve <= 1 N edge reaction error and <= 0.1 N force imbalance (about 0.02% of the 4700 N projected target, not a blanket 0.5%); preserve existing sign checks and add expected sign assertions |
| Existing direct shell patches | retain current 0.05 N component and 0.1 N balance assertions |
| Simple discretized membrane/bending benchmarks | provisional <= 0.5% on defined nonzero converged resultants, with absolute near-zero tolerance and separate equilibrium, mesh, time and thickness-quadrature errors; not a coarse-mesh collapse-load threshold |
| External stress-controlled histories | predeclare tolerances after matching published time grid, loading and hardening; assess convergence to analytical solution and separately compare matched discrete histories; never relax native point-return tolerances |
| SSNL501 structural collapse | report signed error against analytical line load at every refinement; provisional <= 2% on a demonstrably converged, matching beam-idealization limit and <= 1% change between final two refinements; if physical kinematics differ, document separate reference and mismatch instead of accepting an arbitrary wider band |

- [ ] Sweep central FD perturbations (e.g. 1e-5 to 1e-10 in strain units, adjusted to the state); recompute each perturbed evaluation from the same committed state. Identify a truncation/roundoff window away from branch switches, without cherry-picking an isolated passing h. Include virgin and preloaded states with finite plastic increments, not only infinitesimal loading near the yield surface. Check tangent symmetry on smooth associated projected branches and the expected null/near-null mode where applicable.
- [ ] **Negative controls:** the radial 2023 stress map must fail S235 component regression even if q passes. The inconsistent continuum elastoplastic tangent (and optionally an elastic tangent) must fail the FD test on designated finite plastic increments where the correct algorithmic tangent passes. If the control passes, the test is non-discriminating: select a stronger state/perturbation, not a looser criterion. Verify the actual FD test implementation catches an injected perturbation of tangent entries.
- [x] Compare Newton convergence, local iteration counts, failure/fallback incidence and timing against stock and constrained implementations, separating material-point cost from Python overhead and global shell cost. **Task 05 measured results** (pinned v10.4.3 Release, native C++ benchmark, 9 regime-verified deterministic workloads, 3 process runs, single pinned core; `results/constitutive_performance/`): median ns/call stock / constrained-H=0 / projected — stress-only elastic 160/134/22, plastic 453/1165/124; tangent-only plastic 3403/1157/123 (stock uses its default second-order numerical perturbation); combined plastic 3421/1153/237; accepted increment (96-step mixed history) 2918/1010/344; finalize with new target 351/981/101, finalize with repeated target 146/6/26. Projected vs stock: 3.7–7.4x stress-only, up to 30x tangent-only, 14–15x combined plastic, 8.5x accepted increment. Accuracy alongside cost: projected worst 1.3e-10 MPa vs exact discrete BE (all workloads), constrained 2.2e-6 MPa vs constrained-3D reference, stock actual error 14–168 MPa reported (scheme difference, no BE equality required). Refinement (uniaxial strain, n=1..1024): projected err vs same-n BE <= 3.4e-11 MPa, j2 <= 5.0e-7, stock 19.1 -> 0.055 MPa monotone. Python-API overhead ~3.4 us/call, reported separately, not a kernel cost. No timing pass/fail in deterministic CI; microbenchmarks not extrapolated to structural analyses. Paired Newton replica campaign: 49,564 identical trials, lower-bound start never worse (0 cases), 0 failures. j2 public diagnostics: 0 substepped calls, 0 tangent fallbacks on all benchmark workloads.
- [x] Qualify the fused combined-response optimization with a controlled before/after measurement. **Task 05b measured results** (pinned v10.4.3 Release, corrected native benchmark harness — poisoned output buffers, requested-output-only checksums, committed-state probes, rotated law/op order per repetition, regenerated seed-20261205 workloads verified byte-identical, six separate timing boundaries incl. finalize without/with matching trial — 3 interleaved process runs per implementation on the preserved baseline binaries vs the incrementally rebuilt optimized library, single pinned core; `results/constitutive_optimization/`): combined `CalculateMaterialResponsePK2` on `PlaneStressJ2ProjectedLaw` performs one `Integrate()` instead of two (source-verified dispatch; override symbol present only in the optimized core lib, hashes recorded). Median ns/call combined, baseline -> optimized: elastic 43.19->22.25, plastic-virgin 224.85->116.76, nonproportional 221.25->114.16, near-yield 196.47->99.67, large-overstress 236.42->123.24, mixed history 198.81->100.92 (1.92–1.97x). Controls unchanged: projected stress/tangent/finalize/finalize_repeat/finalize_after_trial 0.98–1.02x, stock and constrained-3D 1.00–1.07x; accepted increment 269.62->181.49 ns/step (1.49x, eval part 1.77x, finalize part unchanged). Optimized projected vs unchanged controls (combined plastic): 27.5x vs stock numerical-tangent law, 9.5x vs constrained-3D (scheme differences explicit). Accuracy: bitwise-identical responses baseline vs optimized on all 12,576 verify rows, 8,384 dump rows (incl. full tangents) and 640 initial-state probe rows; projected worst 1.28e-10 MPa vs modal BE and vs constrained-3D; supplied `test_projected_combined_response.py` (namespace-corrected to `SMA.VON_MISES_STRESS`) plus extended 8.2–8.5 contract tests, 03b/03b.1/04 suites and both canonical projected shell examples pass on BOTH implementations (example VTK trees bitwise identical); initial strain/stress contract verified natively (returned stress = pure return + initial stress once; trial stress excludes it). Historical Task 05 timings kept distinct as the uncorrected-harness baseline. Per-call clock overhead quantified (19.2–19.6 ns) and limited to flagged per-call component splits.

**Exit:** deterministic discriminating tests, independent references and tolerances pass for the selected scope; discrepancies and failure regimes documented; measured value proposition or explicit no-go decision.

### P3 extension gates — after the three-component shell baseline (06a/06b)

These are planned tasks, not authorization to modify production during 04/05/06. Keep each contribution independently reviewable; retain stock and 3-component controls. C01b/C02 can progress on its own gates after 06a, without waiting for these extensions.

**07a — small-strain five-component J2 material point.** Completed on pinned stock Core. The staging law retains `xx, yy, xy, yz, xz` with engineering shear and `sigma_zz = 0`. One scalar consistency solve advances the complete H=0 state. The independent full 3D radial return with thickness bisection verifies 20,000 virgin states, 10,000 incremental states and 50,000 root trials. The 1e-4 MPa stress and 1e-6 smooth FD limits are met. The 5×5 tangent also matches independent Schur condensation, with covariance and lifecycle controls and regression replays from the three-component subspace through existing shell and contact cases. [Task 07a findings](five_component_qualification_findings.md)

**07b-A — section design.** Completed with independent constrained-3D layer integration, full 8×8 fixed-history derivatives, energy and dissipation checks, and native element probes. CSDSG3 and MITC4 use different shear slot orders. Both linear elements consume the full coupled affine matrix, including the relevant MITC4 enhanced-strain terms. The proposed initial model uses a fixed parabolic profile with continuous normalization, odd Simpson quadrature, and no Stenberg factor in the section. Bounded elastic data support initial use in linear MITC4. The thin CSDSG3 control shows locking without Stenberg. [Task 07b-A findings](five_component_section_design_findings.md)

**07b-B — native section wrapper.** Completed for the bounded constitutive scope on pinned stock Core. The opt-in `ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw` advertises eight generalized strains in three working-space dimensions, holds one independent `PlaneStressJ2Projected5DLaw` per thickness point, and implements the approved fixed parabolic map `f = (5/4)(1-xi^2)` with continuous normalization and no Stenberg factor. Composite Simpson integration defaults to 17 points and reproduces `(5/6) G h [1 + 4/(N-1)^4]` to 4.4e-16. The full coupled 8x8 tangent matches independent native-layer and constrained-3D references at 5.8e-17 and 3.7e-14, with fixed-history finite differences at 2.2e-8. Elastic, pure-shear, mixed, seeded (256 virgin, 1024 increments, 64 tangent targets), quadrature-refinement and zero-shear-subspace comparisons pass with the declared tolerances; the generalized and direct shear resultants remain distinct. Accepted state is committed atomically from a candidate copy, and six injected failures preserve a hexadecimal snapshot of the complete committed state and a discriminating continuation. Clone independence, 14 zero-difference serializer checks, committed-versus-trial output semantics and five bounded linear MITC4 examples (E01–E05, four free DOFs) are verified. Native cost at 17 points is 2.12x the legacy section for a combined response, 4.78x for finalization and 3.47x for a complete accepted update; the two models are not physically equivalent, so this characterises cost only. Existing material, structural and contact controls reproduced with byte-identical protected sources. [Task 07b-B findings](five_component_section_native_findings.md)

**07b-C1 — nonlinear linear-kinematic MITC4 element qualification.** Investigation complete. Gate 0 closed the 07b-B portable evidence and audited the actual upstream source. The independent and synchronized drilling-isolated condensed derivatives passed across 23 regular and distorted fixtures. The actual solver can accept a state with a nonzero enhanced residual. Default drilling differentiates a frozen coefficient and omits the derivative of its recomputed section-tangent coefficient. The bounded solver controls and the near-singular enhanced block define additional limits. [Task 07b-C1 findings](five_component_element_qualification_findings.md)

**07b-C1.1-A — source and peer audit.** Investigation complete with documented limitations. Fresh v10.4.3 runs reproduced S01, D04, the rank-loss fixture and both S03 rejections. Source inspection of v10.4.4 and public master retained the three mechanisms. OpenSees ASDShellQ4 supplied a reference-initial drilling precedent and a distinct update lifecycle with no independent enhanced convergence test. Independent replicas supported a fixed-target enhanced-equilibrium solve with a global pre-finalization acceptance check. The reference-elastic drilling candidate passed smooth derivative checks and showed material stiffness bias under fixed normal rotations in extensive plasticity. [Audit findings](mitc4_consistency_audit_findings.md)

**07b-C1.1-B — native local equilibrium and guarded acceptance.** Complete with documented limitations for the opt-in linear, planar, serial MITC4 scope with drilling disabled. The corrected S01 enhanced residual was 2.69e-14 N/mm. The native reduced derivative passed all 23 fixed-history configurations at the 1e-6 scaled relative target, with a worst best-step error of 4.83e-10. Native rank rejection, prescribed-only acceptance, rejected-history integrity and the multi-element guard passed. Both original distorted S03 controls rejected before accepted finalization and remain unqualified. [Findings](mitc4_local_eas_equilibrium_findings.md)

**07b-C1.1-C — drilling.** Complete with documented limitations. The opt-in constant reference coefficient gives a quadratic potential and preserves the B enhanced equilibrium. D04 complete and normal-row errors fell to 2.83e-11 and 3.91e-11. The bounded mechanical recommendation is factor 0.02 with free normal rotations and zero applied drilling moments. The fixed-normal-rotation and low-load imposed-rotation controls bound the recommendation. [Findings](mitc4_drilling_stabilization_findings.md)

**07b-C1.1-D–E — numerical calibration and integrated qualification.** Pending separate authorization. D qualifies scaled rank, conditioning and backward-error policy beyond B's preliminary screens and investigates global stiffness loss and equilibrium existence for both original distorted S03 variants. E repeats representative synchronized and native free-DOF campaigns and documents the supported scope decision for S03. Retain the scaled smooth tangent target of 1e-6. Task 07b-C2 remains blocked. [Implementation sequence](../results/mitc4_consistency_audit/implementation_sequence.md)

**07b-C2 — structural qualification.** Blocked until B–E establish the supported scope and the owner reviews the integrated evidence. Qualify structural cases within an explicitly supported mesh, loading and solver envelope. C1 included B02/P01 and representative contact regressions in their existing scopes.

**07b-C3 — performance qualification.** Deferred until C2 establishes the structural scope and the implementation and stabilization policy are fixed.

**08 — exact reduced incompressibility (optional after 07a, not needed for steel baseline).** At nu=0.5 the reduced a=b=2G, bracket collapses and return is radial. Archived Python matrix-form reference: 3,984 plastic states (3/5), stress error 1.71e-13 MPa, tangent FD 1.4e-9, zero Newton corrections. Implement only a separately qualified reduced law/interface; existing C++ rejects nu=0.5, do not relax shared 3D validation. Use the independent reduced matrix oracle and one-sided nu-limit checks; never construct infinite 3D bulk modulus. Exact reduced incompressibility is not a qualified mixed incompressible FE solver. Hardening is outside this proof.

### Deferred finite-strain research gates (F01–F03)

The companion `finite_strain_verify.py` uses multiplicative plasticity, quadratic Hencky energy, Kirchhoff-stress J2 and plastic metric history. The 24/24 archived and independently rerun checks establish selected material-point results only. F01–F03 need separate owner approval; do not start them during current tasks or claim new theoretical priority.

- **F01 — 3D material point:** qualify native multiplicative model only after small-strain baseline. Preserve SPD metric and plastic volume, frame objectivity, repeated/nearly repeated eigenvalues (stable logarithm divided differences), full Piola derivative vs all independent F perturbations, small-strain limit, committed-state lifecycle. Independent finite 3D oracle and separately qualified H>0 if selected. Supplied Python 60 finite increments at H=2000 MPa and 12 full Piola derivative states; measured stress objectivity 3.55e-14 relative, Piola FD 5.07e-10. No claim for general arbitrary stretches or global ellipticity of quadratic Hencky energy.
- **F02 — restricted finite block reduction:** only for F=diag(A,lambda_z) and committed plastic metric block-diagonal in same reference basis, perfect plasticity, isotropic quadratic Hencky elasticity and Kirchhoff yield. Compute in-plane elastic trial log strain 0.5 log(A M_a A^T); reuse 3-component scalar kernel with zero *additional* plastic strain history (history already in M_a); recover lambda_z from final elastic log strain and flow increment, update metric and alpha. Check stress, thickness, metric, history and direct reduced Piola tangent/thickness derivative vs independent constrained 3D and FD. Archived 40 increments: stress 1.88e-10 MPa, thickness 1.33e-15, metric 2.66e-15, Piola tangent vs Schur 4.61e-14. Exact reduced nu=0.5 has volume J=1 and lambda_z=1/det A under these assumptions; separate verification. No generic finite-strain thickness iteration elimination claimed.
- **F03 — actual finite shell formulation:** after F01/F02, audit deformation-gradient and thickness kinematics, correct reference/current integration, stress/strain work conjugacy and full element tangent (material/geometric terms without double counting); qualify membrane and bending then nonproportional and shell-level objectivity. Existing corotational elements allow large rotations with small local material strains, not general finite-strain plasticity. General finite transverse shear couples log predictor to thickness; use constrained 3D fallback/reference or separately derive a new reduction. Selected sheared finite 3D reference is checked (FD 1.08e-7 relative), not proof of a direct modal solver. Cauchy-stress yield changes the consistency condition through J. No general finite five-component return or finite-strain shell implementation in companion. Contact/impact escalation requires independent kinematic, dynamic and contact gates.

## P4 — Minimal canonical finite-element verification

### P4.0 — Modern-shell migration gate (Task 06a; after Tasks 04/05)

- [x] Audit pinned and proposed target registrations, element kinematics, strain/stress-vector ordering, wrapper material requirements, `sub_properties`, initialization, per-thickness-point cloning/finalization, thickness quadrature, integration-point output, rotational DOFs and EAS/locking behavior. Use the existing upstream tests and conversion guide as inputs, not as evidence that the staging laws already work. Record exact target SHA and configuration. Verify the registration and material schema at runtime. — DONE (Task 06a): `results/modern_shell_integration/interface_audit.json`; wrapper VoigtSize 8 (3 membrane + 3 bending + 2 transverse shear), inner laws 3-component plane stress, 5-point Simpson thickness rule (layer 0 at +h/2), Stenberg elastic transverse shear, per-point cloned history, stress+tangent requested together (fused Task 05b path active). Pin `96bad120e292818e24589cb5edc5a1237c89c550`; optimized shell-laws lib sha256 `5dfd40d9…`; stock Core `fda39024…`.
- [x] Add a new canonical CSDSG3 linear affine membrane patch with stock linear elasticity as a control, then perfect-plastic stock J2, projected J2 and constrained J2 at H=0. Use the identical mesh/BCs, material constants, accepted strain histories, thickness rule and solver settings for law comparisons. Match the existing MITC4 membrane patch with the same three laws. Check every accepted increment, independently predicted membrane resultants/reactions, integration-point state, unloading and equilibrium. Run stock-only material variants without staging registration when possible. Keep the 1 N / 0.1 N patch targets and material-point tolerances; do not infer global convergence from fully prescribed patches. — DONE: 8 patches in `examples/structural_mechanics/modern_shell_validation/`; 32/32 element patch rows OK (rel ≤ 7.2e-13), 80 example reaction rows (78 OK + 2 documented stock STEP==1/NL_ITER==1 elastic first-computation rows), vs independent per-thickness-point reference; section-level elastic 6.9e-7, plastic 2.8e-8, tangent 2.7e-17 vs native-assembled / 2e-9 smooth FD.
- [ ] Modern-shell constrained H>0 and NENT examples. Qualify linear hardening independently first. Verify NENT separately with displacement control and explicit semidefinite and condensation limits. Both remain outside the Task 06a.1 coverage.
- [x] Verify corotational rigid motions and small-strain elastic and plastically preloaded covariance. Task 06a.1 uses compatible fixed translations and rotations with the pinned static scheme, checks the actual accepted quaternions and records section strains, resultants, material history and each nodal force and moment. The original `*_corotational_rotation` cases hold nodal rotations at zero and provide incompatible-constraint diagnostics. [Rotation audit](../results/modern_shell_integration/coverage_closure/rotation_kinematics_audit.json)
- [x] Keep old decks unchanged. Publish modern variants only after qualification and P0; put sweeps in tests. A wrapper/interface defect is a separate minimal upstream issue, not a reason to rewrite all elements. — legacy examples untouched; 14 new canonical examples added under `examples/structural_mechanics/modern_shell_validation/`; no production code modified.

**P4.0 exit met for the selected linear section interface and prescribed corotational histories.** Task 06a.1 adds all eight smooth section tangent columns across six targets, independently integrated asymmetric coupling, a registered linear elastic reference, shared Properties ownership between sections and elements, and independent surface GP history in each linear family. Section acceptance uses separate dimensional tolerances and thickness-scaled tangent coordinates. Portable evidence and regenerable outputs have separate manifests. [Supplemental findings](modern_shell_integration_findings.md#15-task-06a1-verification-coverage-closure)

### P4 — Structural verification after the migration gate

Task 06b completed the bounded free-DOF tests with the pinned modern shell families. M01 checks homogeneous elastic and perfectly plastic uniaxial equilibrium, and M01S compares a separate normal/shear history with increment refinement. B01 and B02 use the cylindrical section reference below with matched Simpson points. P01 resolves nonuniform plate plastification, mesh refinement and residual displacement. The evidence includes accepted and rejected Newton steps, dimensional force and moment checks, committed layer histories, two repeated timing workloads and a free-rotation corotational cantilever. The published collapse cases and later NENT, five-component and contact extensions retain their separate gates. [Task 06b findings](structural_benchmark_findings.md)

- [ ] Retain the four existing canonical cases (three patches with two legacy TRI3 elements each and one projected MITC4). Keep stock `StructuralMechanicsAnalysis`, `MainKratos.py`, `ProjectParameters.json`, `StructuralMaterials.json` and `Mesh.mdpa`. Test observers and independent oracles may live in tests; no custom Python solver loops or mesh construction in examples. Use the modern-shell variants from P4.0 as the primary free-DOF and bending targets; keep the stock thickness wrapper and `sub_properties` where supported.
- [ ] Recognize that existing affine patches prescribe all displacement/rotation DOFs: they verify constitutive coupling and reactions, not nonlinear equilibrium convergence. Add one tiny free-DOF membrane strip with independent force/displacement and reaction references; use stable displacement control for perfect plasticity, and demonstrate actual global Newton iterations. Compare stock and selected candidate with identical mesh, constraints, solver and tolerances.
- [ ] Add one small shell bending strip with through-thickness integration, first yield, progressive yielding and unload. Select **one explicit stress/kinematic idealization before running the test**, and record width, thickness, restraints, shell formulation, moment definition, integration rule and independent reference. Test through-thickness state/resultants, not only displacement or thickness-averaged stress.

Bending reference options (b = width, t = thickness, rectangular section, ideal small-strain J2 perfectly plastic):

| Idealization | First yield M_y | Fully plastic limit M_p |
|---|---|---|
| Uniaxial stress, free transverse contraction/anticlastic response | fy*b*t^2/6 | fy*b*t^2/4 |
| Ideal constrained transverse strain epsilon_y=0, no in-plane shear | fy*b*t^2/[6*sqrt(1-nu+nu^2)] | (2/sqrt(3))*fy*b*t^2/4 |

The second limit assumes fully developed associated plastic flow with vanishing transverse plastic strain rate in the constrained direction; it is an ideal limiting reference, not a finite-curvature identity. For nu=0.3 the factors are about 1.125 and 1.155 relative to the uniaxial stress case. These two alternatives are **not interchangeable** pass conditions. A finite shell strip may realize neither exactly; use independent fiber-section integration with the matching kinematic constraint, and quantify end effects, discretization and thickness quadrature. For pure bending with rectangular fibers, compare the full moment–curvature curve, not just two limit values; full plastic limit may be approached asymptotically.

- [ ] For NENT, characterize compatible elements with displacement control and document semidefinite local tangents/global mechanisms. MITC4 EAS condensation singularity remains an unresolved compatibility issue; do not claim a working MITC4 NENT example or conceal it with artificial tensile stiffness. A separate shell issue may be appropriate, subject to a minimal stock reproducer. Legacy TRI3 success alone does not establish a general shell solution.
- [ ] Check reaction signs/balance, energy where applicable, actual convergence history, mesh/increment/thickness quadrature refinement. Keep only tiny illustrative examples in the public gallery; larger sweeps in verification tests. Do not expand FE cases for a rejected duplicate law solely to satisfy the roadmap.

### P4.1 — Published structural benchmarks and independent controls

| Case | Purpose | Reference / limitation |
|---|---|---|
| HSNS101 / V7.23.101 (adapted) | Cross-element homogeneous stress/strain consistency | Design template only: published thermal/kinematic hardening is outside scope. Use matching small-strain J2, common axes and integration-point results in Kratos point/continuum/compatible shells; do not claim reproduction of original results. |
| SSNP303 / V6.03.303 (NAFEMS) | Perfect-plasticity global Newton and reaction/displacement history | Three superposed QUAD4 plane-stress elements sharing nodes with distinct material properties, not a single material-point test. Match the published reference load curve and compare solver convergence. Cite original NAFEMS guide after confirming exact edition/test identifier. |
| SSNL501 / V6.02.501 | Fixed-fixed elastoplastic bending and collapse | Independent analytical beam limit plus mesh, increment and thickness-quadrature refinement; code_aster shell results are comparison data, not exact truth. |
| CalculiX S8R layered strip / SSNL501 adaptation | Independent 3D stress and structural response | Expanded C3D20R kinematics; not an exact local plane-stress return oracle. |
| NENT | Exact reversible no-tension response | Closed-form branches, energy/rotation checks, independent analytical literature cases; no equivalent native code_aster/CalculiX law established. |

**SSNL501 — separate qualification benchmark, not a replacement for the small bending strip.** The strip isolates through-thickness integration and moment-curvature behavior; SSNL501 tests collapse and global equilibrium.

- [ ] Independently reconstruct the fixed-fixed beam geometry and load from V6.02.501; verify the complete input specification against the pinned source before execution. Proposed reference inputs from the benchmark audit: L=1.5 m, b=0.15 m, t=0.025 m, E=200 GPa, nu=0.3, fy=235 MPa, H=0. For the uniaxial rectangular-section beam idealization, M_p=b*t^2*fy/4=5507.8125 N m and q_L=16*M_p/L^2=39166.6667 N/m. This is a **line load**; the corresponding uniform surface pressure on width b is p_L=q_L/b=261111.111 Pa (0.261111 MPa). Verify load conversion, end restraint, deformation regime and sign convention in each input; first yield occurs at the fixed ends (q_y=12*M_y/L^2=19583.3333 N/m for the same idealization). Do not confuse pressure, line load or total force.
- [ ] Use a suitable equilibrium path-following method, preferably stock displacement/load control where supported. In perfect plasticity, ordinary load control can fail near the limit point; failure to converge is not itself a measured collapse load. If the stock Kratos strategy cannot reproduce the required loading path, report the limitation; do not introduce a custom global solver just for this roadmap. Define the collapse load from a resolved load plateau, with equilibrium checks and a documented criterion before testing. Avoid membrane stiffening or finite-geometry effects when comparing to small-deformation beam theory.
- [ ] Start with a small illustrative canonical case, then refine longitudinal and transverse mesh, step size and through-thickness integration independently (e.g. 10/20/40/80 subdivisions along length, subject to element geometry; thickness quadrature levels chosen from the supported rule). Record first yield, plastic-zone development, reaction/load versus deflection, moment resultants, collapse estimate and signed error for each run. Distinguish transverse restraint and width effects from numerical error.
- [ ] code_aster v17 documentation still reports coarse-shell load-factor overshoots of 11.42% (TRIA3, 20 elements), 9.98% (QUAD4, 10 elements), and 16.82% (TRIA7, 20 elements) in its tabulated results. These are versioned published comparisons, not targets to reproduce blindly. Report refinement, not a blanket 0.5% requirement for coarse meshes. The 2% converged-load and 1% refinement-change targets in P3 are provisional engineering qualification criteria, not published code_aster guarantees. If the finite-width model differs from beam assumptions, compare to matching independently converged kinematics and retain the beam error as a diagnostic rather than tuning the model to force agreement.

**CalculiX optional 3D cross-check.**

- [ ] Pin ccx version. The 2.18 manual documents S8R expansion into C3D20R, composite sections with two through-thickness integration points per layer, and `*SHELL SECTION, COMPOSITE` for S8R/S6. Use identical homogeneous material in all layers and equal total thickness, and verify actual integration-point coordinates, weights, output and constraints. Refine number of layers (e.g. 1/2/4/8) and in-plane mesh independently. A solid C3D20R mesh through thickness is an additional independent control if necessary. Check reduced-integration artifacts, locking, shear and boundary effects rather than assume forum warnings hold for all models/releases.
- [ ] Match geometry, boundary conditions, small-deformation setting, yield/hardening and load path to the Kratos case. Check transverse stresses in free interior regions; the expanded solid does not enforce sigma_zz=0 at each material point. Do not expect exact pointwise equality with a shell plane-stress model at constrained ends or under transverse shear.
- [ ] Export integration-point stresses (not extrapolated nodal averages), rotate to the common local shell axes, and reconstruct N and M with the actual thickness Jacobian, quadrature weights and signed distance from the reference surface. For bending across width, integrate the appropriate resultant over width; cross-check via force/moment equilibrium. Confirm available section output for the pinned release rather than rely on forum reports. No direct comparison of unlike per-width and full-section moments.

**NENT:** keep exact analytic branch fixtures (`nent_axis` and additional mixed-sign/rotated cases), reversible loading and energy checks, and investigate cited no-tension literature for compatible closed-form boundary-value cases. No exact native external-solver equivalent has been established; a damage model, vanishing-but-nonzero tensile stiffness or a UMAT copied from the candidate is not an independent oracle. Do not add a regularization solely to obtain a cross-code plot.

**Exit:** selected candidate(s) have genuine integration evidence, canonical minimal examples and explicit compatibility limits. Existing affine patch thresholds not weakened.

## P5 — Targeted upstream refactoring

- [ ] Revisit P1 findings after P3/P4; agree with maintainers on extending an existing law/integrator, sharing a plane-stress utility, adding missing functionality or contributing tests only. No fixed requirement to upstream three laws. No separate application by default. Align with #14964/#14457: propose modern-shell verification cases even if a separate J2 law is rejected; ask maintainers whether an existing integrator specialization or tests-only contribution is preferred. Keep Core mortar, constitutive, wrapper/element compatibility and contact PRs independent.
- [ ] Prefer a minimal diff implementing the measured improvement. Reuse variables and utilities only when type, units and trial/committed semantics agree. Audit 21 `SHELL_CL_*` declarations; keep essential physical outputs, move wall-time/iteration counters to benchmark diagnostics, retain meaningful failure information without product-specific dependencies. Remove unrelated instrumentation in separate changes.
- [ ] Match target branch C++ style, naming, Doxygen, error handling, registration, serializer, Python exposure, CMake and test registration. Add C++ unit/regression tests using existing Kratos conventions; avoid speculative abstractions. Rerun qualified cases on the actual target commit, preserving evidence and reproducibility.

**Exit:** agreed minimal design, target tests green and relevant improvements demonstrated. Stop or narrow the proposal if the evidence disappears after comparison/refactoring.

## P6 — Contribution and release

- [ ] Subject to P0, use early P1 discussion to agree on scope; submit only evidence-backed PRs with a minimal regression and references. PR order is driven by strength of evidence and dependency, not assumed novelty. A stock J2 bugfix/test may precede optimization; NENT is eligible only after its admissible use and compatibility limitations are established; constrained hardening is not a default standalone PR.
- [ ] Propose separate canonical examples to KratosMultiphysics/Examples if appropriate. Rebase to agreed branch, run relevant upstream tests, respond to maintainers and tag staging release only if rights and validation permit. Do not claim accepted upstream until merged.
- [ ] Treat the Comment as its own deliverable: check literature priority and journal policy, reproduce results and obtain necessary permissions before submission. The scientific result does not require adding a law to Kratos; the software contribution does not require mathematical novelty.

**Exit:** submitted independently reviewable changes or documented tests-only/no-go outcome. Publication and upstream merge remain external decisions.

## Milestones and immediate work queue

| Milestone | Deliverable | Gate/dependency |
|---|---|---|
| M0 | Rights/licensing decision | Parallel; required before public disclosure |
| M1 | Stock S235 test + overlap matrix + go/no-go | Stock runtime; first technical milestone |
| M2 | Manuscript reference harness, optional SSNP15/COMP001 comparators and relevant native baseline | Can reconstruct references in parallel with M1; staging build only for justified scope |
| M3 | Constitutive accuracy, controls and performance evidence | M1, M2 |
| M4 | Small canonical free-DOF/bending cases; selected SSNP303/SSNL501 and optional CalculiX cross-check | M3, only where useful |
| M5 | Maintainer-aligned minimal diff or tests-only result | M1–M4 as applicable |
| M6 | PR/release and independent manuscript submission | M0 and applicable evidence gates |

Task 07a closes the bounded five-component material-point qualification. Task 07b-A closes the section design gate and Task 07b-B closes the bounded native section constitutive gate. Task 07b-C1 completes the element investigation with documented native limitations. Task 07b-C2 remains pending structural entry criteria and 07b-C3 remains deferred. Task 08 remains an optional incompressible extension. F01–F03 and G02/G03 remain deferred. Contact qualification and the Core upstream work retain their separate gates. P0 proceeds in parallel. The owner controls all Git staging, commits, tags, merges, rebases, history changes, configuration, pushes and publication. Leave changes unstaged and uncommitted.

Suggested verification layout (proposed, not existing):

```text
verification/
  README.md
  oracle_3d.py
  modal_reference.py
  counterexample_2023.py
  random_single_step.py
  random_incremental.py
  tangent_verification.py
  newton_convergence.py
  compare_upstream.py
  external/                  # optional, independently authored, not solver dependencies
    README.md                # versioned source IDs, licensing, commands and output conventions
    code_aster/              # SSNP15, COMP001 and selected structural adaptations
    calculix/                # S8R layered bending / SSNL501 adaptation
  benchmarks/                # analytical section and collapse references, refinement drivers
    README.md
tests/
  test_upstream_s235.py
  ... existing tests retained ...
manuscript/                 # only if authorized; v2 active, v1 archived
  comment.tex
  archive/
docs/
  upstream_overlap.md
  ... existing docs retained ...
```

## Sources and evidence

### Scientific

- J. C. Simo and R. L. Taylor, *A Consistent Return Mapping Algorithm for Plane Stress Elastoplasticity*, UCB/SESM-85/04 (1985). https://escholarship.org/uc/item/9919000n — candidate Eqs. 1.11a–c, 3.4–3.7 (recheck against the PDF before citation) in the technical report; check numbering in journal edition.
- J. C. Simo and R. L. Taylor, *A return mapping algorithm for plane stress elastoplasticity*, IJNME 22 (1986), 649–670. https://doi.org/10.1002/nme.1620220310
- C. van 't Hof, H. J. Huetink and A. G. van Erkel, *Closed form radial return algorithm for plane stress elastic-plastic analyses*, IJNME 124 (2023), 2122–2129. https://doi.org/10.1002/nme.7183 — Eqs. 36–41.
- E. A. de Souza Neto, D. Perić and D. R. J. Owen, *Computational Methods for Plasticity* (2008). https://doi.org/10.1002/9780470694626
- NENT references already in `docs/formulations.md`: https://doi.org/10.1007/BF01559418 and https://doi.org/10.2140/jomms.2010.5.583
- Recovered private Comment v2, *Loss of radiality in plane-stress J2 return mapping: a comment on a recent closed-form construction and a minimal corrected formulation*, 2026-09-03, Sections 3–9 and 11–12; private technical note dated 2026-09-02 (superseded). These are drafts, not peer-reviewed publications.

### External verification sources

- code_aster v17, SSNP15 / V6.03.015 (B/L): https://demo-docaster.simvia-app.fr/versions/v17/manuals/man_v/v6/v6.03.015/index.html
- code_aster, COMP001 / V6.07.101: https://docaster-c4ece1.gitlab.io/manuals/man_v/v6/v6.07.101/index.html
- code_aster, SSNP303 / V6.03.303: https://docaster-en-codeaster-doc-4113bb35b8213385c636b94f1536856d7f617.gitlab.io/manuals/man_v/v6/v6.03.303/index.html — NAFEMS source guide cited there; confirm primary bibliography before publication.
- code_aster, HSNS101 / V7.23.101: https://codeaster.gitlab.io/doc/docaster/manuals/man_v/v7/v7.23.101/index.html
- code_aster v17, SSNL501 / V6.02.501: https://demo-docaster.simvia-app.fr/versions/v17/manuals/man_v/v6/v6.02.501/index.html — analytical line-load reference and tabulated shell deviations. Complete input specification and execution remain to be verified.
- code_aster R5.03.03 (De Borst): https://codeaster.gitlab.io/doc/docaster/manuals/man_r/r5/r5.03.03/index.html
- CalculiX 2.18 manual, S8/S8R: https://www.feacluster.com/CalculiX/ccx_2.18/doc/ccx/node41.html ; shell section: https://www.feacluster.com/CalculiX/ccx_2.18/doc/ccx/node325.html . Verify with the manual of the actual installed release.
- External references are literature and optional executable comparators, not completed tests. Check license notices for the specific document/source release before copying anything. Numerical facts and independently constructed models should be attributed.

### Kratos and licensing

- Pinned registrations: https://github.com/KratosMultiphysics/Kratos/blob/v10.4.3/applications/ConstitutiveLawsApplication/constitutive_laws_application.cpp
- Core license: https://github.com/KratosMultiphysics/Kratos/blob/master/kratos/license.txt
- Repository license scope: https://github.com/KratosMultiphysics/Kratos/blob/master/license.txt
- StructuralMechanicsApplication license: https://github.com/KratosMultiphysics/Kratos/blob/master/applications/StructuralMechanicsApplication/license.txt
- Contribution guide: https://github.com/KratosMultiphysics/Kratos/blob/master/CONTRIBUTING.md
- ConstitutiveLawsApplication: https://github.com/KratosMultiphysics/Kratos/tree/master/applications/ConstitutiveLawsApplication
- Constitutive-law contract: https://kratosmultiphysics.github.io/Kratos/pages/Kratos/For_Developers/Data_Structures/Constitutive_Law.html
- Canonical examples: https://github.com/KratosMultiphysics/Examples
- German UrhG §69b: https://www.gesetze-im-internet.de/urhg/__69b.html

### Stock diagnostic source checks (v10.4.3)

- https://pypi.org/project/KratosMultiphysics/10.4.3/ and https://pypi.org/project/KratosConstitutiveLawsApplication/10.4.3/ — Windows wheels confirmed.
- https://github.com/KratosMultiphysics/Kratos/blob/v10.4.3/applications/ConstitutiveLawsApplication/custom_constitutive/auxiliary_files/cl_integrators/generic_cl_integrator_plasticity.h — integration loop, perfect-plasticity enum, mandatory properties and dissipation check.
- https://github.com/KratosMultiphysics/Kratos/blob/v10.4.3/applications/ConstitutiveLawsApplication/custom_constitutive/small_strains/plasticity/generic_small_strain_isotropic_plasticity.cpp — first-iteration shortcut, default tangent, calculate/finalize semantics.
- https://www.gesetze-im-internet.de/urhg/__43.html — separate manuscript rights inquiry; not legal clearance.
