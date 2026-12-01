# Future extension note — Task 07a: five-component plane-stress J2 (NOT implemented in Task 04)

**Date:** 2026-12-01. Planning note only. No C++ law, wrapper or section
change was designed or implemented; Task 07a starts only after Task 06b with
separate owner approval.

## Mathematical relationship to the three-component law

Retained stress vector (sigma_x, sigma_y, tau_xy, tau_yz, tau_xz) with only
sigma_zz = 0 enforced. In engineering shear convention the modal split is
m = (sx+sy)/2, d = (sx−sy)/2 and

    S_trial = d_trial^2 + tau_xy_trial^2 + tau_yz_trial^2 + tau_xz_trial^2,
    q_trial^2 = m_trial^2 + 3 S_trial,

and the small-strain scalar consistency equation keeps the same two-group
form with a = E/[3(1−nu)] and b = 2G:

    F(kappa) = m_trial^2/(1+a kappa)^2 + 3 S_trial/(1+b kappa)^2 − fy^2 = 0.

The two new transverse shear components belong to the same modal stiffness
group b = 2G as tau_xy, so **the existing scalar consistency solver (bracket
[(q/fy−1)/b, (q/fy−1)/a], Newton from the lower bound, same residual and
guards) is reusable unchanged**; only the deviatoric norm S grows. The
companion v1.1 archived Python campaign (quoted, not rerun here) reports
20,000 virgin states and 200×50 increments for the five-component interface
at max 1.19e-12 MPa vs constrained 3D — Python material-point evidence only.

## Requirements for a future native qualification

- Inspect the actual native shell/wrapper interface and strain ordering first;
  do not assume any existing size-5 law or wrapper support exists.
- Independent constrained 3D oracle (as used in Task 04) plus a modal 5-component reference.
- Complete state (5-component plastic strain, alpha) and a consistent **5x5**
  tangent; verify all five tangent columns against FD and a Schur complement,
  on pure and combined transverse shear, nonproportional loading, unloading,
  flow consistency, rotational covariance, response flags, clone isolation,
  trial/commit semantics.
- Conventions: engineering shear gamma in the Voigt vector vs Mandel/tensorial
  shear in modal norms — the factor-2 bookkeeping used in Task 04
  (`dep_eng = 2*dep_tensor`) must be applied consistently to tau_yz, tau_xz.
- Retain the 1e-4 MPa stress and 1e-6 relative-Frobenius smooth-tangent
  acceptance targets; preserve all three-component regressions.
- Audit shell-section integration and transverse shear treatment (Task 07b):
  the wrapper's existing shear handling, shear-correction factors and
  work conjugacy of the section map. The eventual objective is constitutive
  coupling of membrane, bending and transverse shear, not merely expanding
  the stress vector. Do not design or implement a new section wrapper in 07a.

No hardening extension by analogy alone; H > 0 needs its own derivation and
qualification.
