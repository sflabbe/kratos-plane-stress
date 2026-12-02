# Shell face contact: upstream verification plan

Base snapshot: `7cd913568273dd965338011fd077c68c89f2862e` (`kratos-plane-stress-main(4).zip`). This contact track is independent of the J2 tasks; no constitutive code, data, tests or numerical tolerances were changed.

## C0 — Determine stock capability first

Read the pinned implementations of [PairedCondition](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/applications/ContactStructuralMechanicsApplication/custom_conditions/paired_condition.h), [penalty frictionless mortar condition](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/applications/ContactStructuralMechanicsApplication/custom_conditions/penalty_frictionless_mortar_contact_condition.h), frictional mortar and the stock contact search/process. Compare actual stock wheel runs for parallel shell faces with physical offsets, mismatched meshes and tangential force transfer into shell rotations. Do not equate missing configuration with a stock defect. If stock already produces the correct face gap and moment, prefer a regression/example over a duplicate condition. The native application in this patch is a candidate for comparison, not evidence that stock lacks the capability.

## Formulation

Define n from master to slave, r_s=-h_s*n and r_m=+h_m*n, with h equal to half the respective shell thickness. For a fixed interpolation point, the relative face motion is

`du = sum_i N_s_i (u_s_i + theta_s_i x r_s) - sum_j N_m_j (u_m_j + theta_m_j x r_m) = B*q`.

`g = g0 + n . du`; `p = k_n max(0,-g)`. The internal traction is `-p*n + tau`, where `tau` is the tangential penalty predictor projected onto the Coulomb disk `||tau|| <= mu*p`. The stored slip vector is committed only on finalization. In the open branch the trial traction is zero; an accepted open step sets the spring reference to the current tangential relative displacement. The tangent in slip contains the pressure derivative of the Coulomb cap as well as the derivative of the trial direction. It is generally nonsymmetric.

`RHS = -integral B^T traction dA`, `LHS = integral B^T C B dA`. The contact moment follows from virtual work, not from an extra nodal force process. No geometric stiffness terms are claimed: the reference B, n, projection and segmentation remain fixed. Rotations are infinitesimal; this is not a finite-rotation objective contact formulation. The quadrature weights come directly from the [pinned segmentation utility](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/kratos/utilities/exact_mortar_segmentation_utility.cpp); the integration-point overload already applies the segmentation triangle Jacobian. Never multiply by the parent Jacobian again or normalize a failed overlap-area test.

Terminology: pointwise penalty traction integrated over segment-to-segment mortar overlap; not a new dual mortar formulation or a claim to have reproduced stock nodal mortar operators. Background: Puso and Laursen, *A mortar segment-to-segment contact method for large deformation solid mechanics*, CMAME 193 (2004), 601–629, DOI 10.1016/j.cma.2003.10.010; Popp and Wall, *Dual mortar methods for computational contact mechanics*, GAMM-Mitteilungen 37 (2014), 66–88, DOI 10.1002/gamm.201410004. The small-motion offset adapter here is deliberately more limited than those general formulations.

## C1 — Native build and canonical regression

| Case | Elements | Reference | Status |
|---|---|---|---|
| normal_full_overlap | 2 MITC4 | 100 mm²; initial gap 0.05 mm; 10 N per plate at t=1 | PASS. Measured 100 mm² and signed master/slave reaction +10/−10 N. |
| normal_partial_overlap | 4 TRI3, differing diagonals | 50 mm²; 10 N per plate | FAIL at initialization. Raw area 46.875 mm², including a half-area pair with six zero weights. |
| normal_no_overlap | 4 TRI3 | zero area and reactions | PASS. Measured zero area and contact force, with reactions at roundoff. |
| friction_cycle | 2 MITC4 | 20 N compression; 1 N stick, 6 N slip; eccentric moments using 1 mm and 2 mm lever arms; opening and recontact | PASS. Signed Y moments −1/−2 N mm in stick and −6/−12 N mm in slip on master/slave. |
| normal_free_dofs | 2 MITC4, 4 stock point loads | 4 free vertical DOFs; u_z=0.05-0.1*t mm; master reaction 20*t N | PASS. One Newton iteration at each of four steps, final free displacements −0.05 mm. |

For friction-cycle moments the master lever arm is 1 mm and slave lever arm is 2 mm. The independent targets are prescribed geometry and closed-form uniform pressure, not the output of the tested integrator. Patch tolerances: area 1e-8 mm², force/moment 1e-5 N or N mm, free displacement 1e-8 mm. These are proposed regression thresholds, not measured error estimates. Run all native examples; do not weaken thresholds to hide segmentation discrepancies. If numerical roundoff or actual shell stiffness justifies a tolerance change, report and document it separately.

Task 03a ran the five original launchers in the shared pinned Release
installation. Each completed step in the four passing cases converged in
one Newton iteration. The independent C++17 kernel passed 1/1 with GCC
13.3.0 and covers open, stick, slip, reversal, recontact, a finite-difference
tangent check, and local force and moment assembly. The partial-overlap
failure reproduced in the raw segmentation of the staged faces.
[Native measurements](native_baseline_findings.md#staged-shell-contact) ·
[Independent native segmentation measurements](mortar_segmentation_findings.md)

## C1.1 — Corrected Core and upstream element migration

Keep the C1 table above as the historical stock-Core baseline. C01a established the stock shared-node midsurface limitation in the examined penalty mortar conditions; it did not establish that all Kratos contact formulations lack shell-face support. See [stock findings](stock_shell_contact_findings.md).

G01b/c A+B corrected the raw partial-overlap geometry without changing the original deck: pair areas 31.25, 6.25, 6.25 and 6.25 mm², total 50 mm² and final force 10 N. All five original examples pass on the corrected pinned Core. The fully prescribed case retains the known NaN displacement norm; it is not evidence of nonlinear free-DOF convergence. See [G01b](mortar_segmentation_fix_findings.md) and [G01c](mortar_segmentation_review_findings.md). G01d is technically complete: combined A+B2 selected, B2 alone not regression-free. All five canonical contact cases pass with the selected correction, including 50 mm² partial overlap and 10 N reaction. Evidence on pinned Release via library interposition; master applicability only. Preserve A+B historical evidence and rerun relevant tests on agreed target before claiming target verification. See [G01d](mortar_geometric_membership_findings.md). Do not normalize bad quadrature or modify the contact law to compensate for Core defects.

After modern-shell constitutive coupling is qualified in P4.0 of [the technical annex](VERIFICATION_PLAN.md), add minimal contact variants on `CSDSG3ThickShellLinearElement3D3N` and `MITCThickShellElement3D4N`, keeping the old decks untouched. Inspect node/DOF ordering, normals, physical-face offsets, parent thickness ownership, reaction moments and any director convention rather than assuming equivalent behavior from registration. Retain independent prescribed pressure/gap/force/moment references, include mixed/nonmatching meshes, and repeat the free-DOF equilibrium and local fixed-history FD checks. Compare stock and candidate separately; use the selected Core explicitly and record its SHA. No finite-rotation contact is qualified by this exercise.

### C01b modern linear-shell qualification

Both modern linear shell families use the existing V1 condition for
prescribed patches, friction and genuine free-DOF equilibrium on G01d.
The gallery covers the four local templates, mixed role exchange and
bounded elastic and three-component J2 flexible contact. Native trials
preserve committed friction history. The standard analysis loop finalizes
after a failed solve in the one-iteration reproduction. The established
G01d standalone translated-edge probe shows an intermittent classification
on repetition. C2 retains the
broader orientation, history, tangent and solver lifecycle gates.
[Findings](modern_shell_contact_findings.md)
[Evidence](../results/modern_shell_contact/)

## C2 — Qualification before any upstream proposal

C02-A passed the bounded geometry, orientation, history, virtual-work and
smooth-tangent campaign. C02-B established the limitations of fixed
samples at moving active boundaries. C02-C verified termination before
accepted finalization and replay from a fresh model. The observed failed
standard finalization changes both friction and material histories.
[Qualification findings](contact_qualification_findings.md)

- Reproduce the pinned segmentation geometry independently for 100/75/50/25/0 percent overlap, including rotated in-plane meshes and mixed TRI3/QUAD4 pairs. Assert area and constant-pressure resultants; preserve raw quadrature evidence. Any discrepancy belongs in a standalone stock reproduction, not a corrective weight hack.
- Native local system finite-difference test over all translation and rotation columns with fixed committed history; test rotations and offsets explicitly. Verify residual sign, nonsymmetric slip tangent, trial/commit behavior, and equilibrium/reaction moments. Require native global Newton convergence with free DOFs, not only prescribed patches.
- Validate that a common small rigid motion of initially coincident physical faces produces no spurious relative motion. Quantify the small-motion approximation when gap and rotation are nonzero. Add a precise rotational scope or extend the formulation only if evidence requires it.
- Corotational elements are a later kinematics gate, after P4.0 and fixed-pair qualification. Verify rigid-motion objectivity, finite-rotation directors, eccentric moment linearization, dynamic search, moving overlap and history transport before any large-motion/dynamic contact claim. V1 remains small-motion fixed-pair even if instantiated on a corotational element.
- Decide whether to support contact restart and cloning; implement and qualify both before claiming production readiness. Study search, finite rotations, moving overlap and history transport separately, not as silent extensions to V1.
- Keep names, interfaces and data structures aligned with upstream. Replace the portable helper's staging style with the existing Kratos algebra and C++ test conventions where appropriate. Reuse an existing tangential penalty variable if semantically identical; confirm registration before changing. Prefer a small targeted `ContactStructuralMechanicsApplication` patch over a permanent new application.

## Provenance

The implementation is a newly written, deliberately limited kernel and adapter derived from the stated kinematics and public Kratos interfaces, not a copy of the old proprietary application. This is not a certified clean-room process. Redistribution authorization and final BSD-compatible licensing remain separate gates. The patch does not change the original README license text or add a new license. Do not publish without resolving those rights.
