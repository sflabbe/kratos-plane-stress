# Task 04 — Manuscript evidence update and mathematical attribution

**Date:** 2026-12-01. Evidence update only; the scientific Comment manuscript
itself was **not** modified (Task 04 scope). Bibliographic records below were
verified against the Crossref API on 2026-12-01 (see
[provenance.json](../results/scientific_qualification/provenance.json)).

## Verified reference list

| Key | Record (verified) | Relevance |
|---|---|---|
| van 't Hof, Huetink, van Erkel 2023 | IJNME 124(9), 2122–2129; DOI 10.1002/nme.7183 | Comment target; Eqs. (36)–(41) |
| Simo & Taylor 1986 | IJNME 22(3), 649–670; DOI 10.1002/nme.1620220310 | Classical plane-stress return mapping |
| Simo & Taylor 1985 (report) | UCB/SESM-85/04, eScholarship 9919000n | Spectral diagonalization and scalar return; equation numbering to be rechecked against the PDF before citation |
| Simo & Taylor 1985 (journal) | CMAME 48(1), 101–118; DOI 10.1016/0045-7825(85)90070-2 | Consistent tangent operators |
| Simo & Govindjee 1988 | Engineering Computations 5(3), 254–258; DOI 10.1108/eb023744 | Exact closed-form plane-stress return (elasto-viscoplastic context) |
| Alfano, Rosati, Valoroso 1998 | CMAME 155, 325–358; DOI 10.1016/S0045-7825(97)00171-0 | Finite-step J2 formulation |
| Alfano & Rosati 1998 | CMAME 167, 75–89; DOI 10.1016/S0045-7825(98)00110-8 | Consistent tangent evaluation |
| Alfano, Rosati, Valoroso 1999 | CMAME 179(3-4), 379–405; DOI 10.1016/S0045-7825(99)00048-1 | Tangent–secant rate-independent elastoplasticity |
| Alfano, De Angelis, Rosati 2001 | CMAME 190(39), 5123–5147; DOI 10.1016/S0045-7825(00)00370-4 | General elasto/viscoplastic solution procedures |
| Ritto-Corrêa & Camotim 2001 | IJNME 50(5), 1213–1232; DOI 10.1002/1097-0207(20010220)50:5<1213::aid-nme74>3.0.co;2-a | Mixed stress–strain control J2 integration |
| Valoroso & Rosati 2009a | IJSS 46(1), 74–91; DOI 10.1016/j.ijsolstr.2008.08.012 | Plane-stress isotropic plasticity, Part I |
| Valoroso & Rosati 2009b | IJSS 46(1), 92–124; DOI 10.1016/j.ijsolstr.2008.08.021 | Plane-stress isotropic plasticity, Part II |
| De Souza Neto, Perić, Owen 2008 | Wiley, DOI 10.1002/9780470694626 (ch. 9, pp. 357–401, "Plane Stress Plasticity") | Textbook treatment of plane-stress plasticity |
| Simo & Miehe 1992 (background) | CMAME 98(1), 41–104; DOI 10.1016/0045-7825(92)90170-O | Finite-strain thermoplasticity background for the deferred F01–F03 track |

The exact "Alfano, De Angelis and Rosati (1999)" ECCM item cited indirectly in
the study notes could not be located in Crossref; the nearest verified records
are the 1998/1999/2001 items above, and the 1999 ECCM item remains cited
indirectly, not inspected.

## Explicit attribution acknowledgements

- Scalar consistency equations for plane-stress return mapping are
  **established** (Simo & Taylor 1985/1986; De Souza Neto et al. 2008 ch. 9).
- The underlying spectral/modal decomposition of the plane-stress J2 problem
  is **established** (same sources).
- Exact closed-form approaches already exist in the literature (Simo &
  Govindjee 1988; Valoroso & Rosati 2009a,b).
- Mixed-control and projected return frameworks are **established**
  (Ritto-Corrêa & Camotim 2001; Alfano et al.).
- The priority of the particular analytical root bounds remains **unresolved**
  pending a full novelty search; no novelty is claimed merely because the
  current implementation uses a different representation.

## Defensible contributions of the present study (subject to prior-art verification)

1. Numerical qualification of the native three-component C++ implementation
   against independent modal BE and constrained 3D references (Tasks 03b,
   03b.1, 04: worst 1.32e-10 MPa over 20,000 virgin states and 15,000 committed
   increments, native).
2. Practical Newton initialization: the analytical lower bound
   kappa_b = (q_trial/fy − 1)/b as a monotone-convergent start (max 6 vs 12
   iterations at steel parameters over 50,000 trials; not a universal factor
   of two).
3. The specific analytical bounds and convexity/monotonicity argument for the
   scalar consistency equation in the perfect-plastic admissible range
   (priority unresolved).
4. Two counterexamples to the direct algebraic interpretation of the published
   2023 radial construction: the S235 single step (26.07 MPa discrepancy) and
   the verification loading path ey = −0.5 ex at fy = 400 MPa, where route (39)
   stays pinned at (352.091, −82.845) MPa while exact backward Euler tends to
   (400, 0) MPa; the discrepancy is persistent under increment refinement
   (82.78 → 82.80 MPa at 40/400/4000 per 1%), separating it from finite-step
   integration error (0.020 → 0.0017 → 0 MPa). These characterize the
   *published equations as directly interpreted*; they do not establish what
   the authors' unpublished implementation computes.

## Evidence mapping

- Native campaign and references: [scientific_qualification_findings.md](scientific_qualification_findings.md),
  [results/scientific_qualification/](../results/scientific_qualification/).
- Stock-law distinction (Task 01/02): [stock_s235_findings.md](stock_s235_findings.md),
  [stock_replay_findings.md](stock_replay_findings.md).
- Companion v1.1 (Python, archived/quoted, not rerun here): provenance in
  [provenance.json](../results/scientific_qualification/provenance.json);
  intake notes in VERIFICATION_PLAN rev 7 P2.5.
