# Task 04 — Scientific qualification findings (three-component plane-stress J2, H = 0)

**Date:** 2026-12-01. **Status:** complete, all gates green. Companion to
[Task 03b/03b.1 findings](projected_qualification_findings.md); original 03b
evidence preserved, 03b.1 coverage-closure outputs regenerated only for the
flow-angle metric correction (below). No production code, test acceptance
criterion or archived Task 03/03b result was weakened or modified; no Git
operation was performed.

## Environment and reproduction

Pinned Kratos v10.4.3 Release at `96bad120e292818e24589cb5edc5a1237c89c550`
(`10.4."3"--96bad120-Release-x86_64`, GCC 13.3.0, CPython 3.13.5, Debian WSL2),
staging `ShellConstitutiveLawsApplication` from `.build/install/libs`.
Material E = 210000 MPa, nu = 0.3, fy = 235 MPa (campaign default) and
fy = 400 MPa (second counterexample); H = 0; strain `[exx, eyy, gamma_xy]`
engineering shear, stress `[sxx, syy, tau_xy]`, N/mm/MPa.

```bash
wsl bash scripts/run_scientific_qualification.sh   # 03b regression + 03b.1 + Task 04 suite, exit 0
python3 scripts/plot_scientific_qualification.py    # SVG plots
python3 scripts/record_scientific_provenance.py     # hashes + provenance
```

Full log: [results/scientific_qualification/test.log](../results/scientific_qualification/test.log)
(03b regression 8/8, coverage closure 7/7 with corrected angles, Task 04 suite 7/7).
Evidence: [results/scientific_qualification/](../results/scientific_qualification/)
(CSVs, summary.json, metadata.json, provenance.json, plots/).

## 1. Flow-angle diagnostic correction (03b.1)

The 03b.1 flow-angle diagnostic used the raw dot product of two
`grad q` vectors; `grad q` is not unit norm in the Euclidean metric of the
engineering-coordinate stress vector, so the raw value was not a cosine.
Corrected to a normalized dot product with zero-vector guard and clamping
(`flow_angle_deg` in `tests/test_projected_coverage_closure.py`). Regenerated
coverage-closure evidence gives **173.519 deg** (random_elastoplastic maximum)
and **48.553 deg** (plastic_nonproportional tangent state), matching the
expected approximately 173.52 deg and 48.55 deg. Only the affected diagnostics
and hashes were regenerated; the original 03b results are untouched.

## 2. Companion v1.1 intake and provenance

`radial_return_J2_v1.1(1).zip` is **not present in this working environment**
(it resides on the owner network share `\\192.168.50.62\Backup\...`, which is
not accessible from the agent sandbox). The companion scripts were therefore
**not** rerun byte-identically. Recorded provenance (documented original
SHA-256 from VERIFICATION_PLAN rev 7 P2.5, in
[provenance.json](../results/scientific_qualification/provenance.json)):

- `j2_verify.py` SHA-256 `257a4231…cc1517`
- `finite_strain_verify.py` SHA-256 `583c4094…dfc025`

Archived companion results quoted from roadmap rev 7 (not re-derived here):
short small-strain campaign 42/42 and finite-strain campaign 24/24
(independently rerun during the roadmap revision, NumPy 2.3.5 / SciPy 1.17.0,
single OpenBLAS thread); full archived small-strain campaign 42/42 (archived,
not rerun). These are Python material-point checks, **not** Kratos results;
they do not establish native C++ correctness. Task 04 instead used newly
reproduced independent references (`verification/scientific_reference.py`,
stdlib-only, no Kratos import) and native measurements, kept distinguishable
from archived scientific results in every CSV `provenance` column.

## 3. Native scientific qualification campaign

All acceptance targets retained from VERIFICATION_PLAN (projected stress
<= 1e-4 MPa vs exact discrete BE; constrained-3D comparison <= 5e-3 MPa;
yield residual <= 1e-8; alpha <= 1e-10; covariance <= 1e-9 relative).

| Campaign | Scope | Worst result | Target | Result |
|---|---|---:|---:|---|
| Virgin states | 20,000 seeded states (seed 20260903, SD 0.004), 19,811 plastic / 189 elastic; native trial-only from committed virgin state; constrained-3D subset of 800 | 1.32e-10 MPa (1.24e-10 vs constrained 3D) | 1e-4 MPa | PASS |
| Incremental histories | 300 paths x 50 increments = 15,000 committed increments (family A: 200x50 SD 2e-4, the documented companion setting; family B: 100x50 SD 1e-3), 6,280 plastic; yield residual 4.98e-13, alpha error 4.34e-15 | 1.30e-10 MPa | 1e-4 MPa | PASS |
| Rotational covariance | 4 cases (virgin elastic/plastic, preloaded plastic/elastic) x 7 angles, history rotated identically; stress rule `R s R^T`, strain rule engineering shear | 4.27e-16 relative | 1e-9 | PASS |
| Baseline regression | 03b suite 8/8 + 03b.1 closure 7/7 rerun in the same log | exit 0 | green | PASS |

Native Newton iteration counts remain **not observable** through the public
interface (code-inspected: lower-bound start `kappa = (q_trial/fy - 1)/b`, max
16 iterations, relative residual tolerance 1e-12, monotone-interval guards).
These are recorded as code-inspected facts, separately from the Python replica
counts below.

## 4. Newton initialization campaign (Python reference, identical tolerance)

`verification/scientific_reference.newton_solve` with identical residual
tolerance (1e-12 relative), identical trial states, bracket monitoring;
starts: zero vs analytical lower bound. 21 configurations: steel parameters
with 50,000 seeded trials plus a material-range sweep nu in {-0.9, -0.5, 0,
0.3, 0.49} x fy in {100, 235, 400, 1000} MPa with 5,000 trials each, plus
special modal states.

- Steel parameters (50,000 trials): zero start max 12 / mean 8.77 iterations;
  lower-bound start max 6 / mean 4.38; zero failures and zero bracket
  violations for both starts.
- Full range: zero-start overall max 20 (at nu = -0.9), lower-bound overall
  max 10; zero failures/violations everywhere.
- The lower bound is exact (0 corrections) for the zero-mean mode (pure
  deviatoric and pure shear trials), as predicted analytically.
- Interpretation: the lower bound is never worse and typically halves the
  iteration count, but the ratio is **not** a universal factor of two —
  extreme admissible Poisson ratios need more iterations from both starts.
  This matches the earlier independent audit observation (maxima 12 vs 6 at
  steel parameters). No hardening extrapolation is made.

## 5. Literature counterexamples (van 't Hof et al. 2023, DOI 10.1002/nme.7183)

Source verification: bibliographic record verified via Crossref (IJNME 124(9),
2122-2129, 2023; abstract confirms plane-stress trial stresses in a 3D yield
criterion). The original PDF is **not available** in this environment
(paywalled, not in local storage); equation-level reconstruction is therefore
limited to the direct algebraic interpretation stated explicitly below, and
the archived single-step values in `docs/s235_reference_output.txt`. No
undocumented implementation details of the authors' code are inferred; a
discrepancy of the direct interpretation does not establish what the authors'
unpublished code computes.

### 5.1 S235 single step (fy = 235 MPa, strain (0.002, 0, 0))

| Method | sigma_x | sigma_y | q | delta vs BE |
|---|---:|---:|---:|---:|
| Route (39), direct radial reconstruction sigma=(fy/q_trial) sigma_trial | 264.395657 | 79.318697 | 235.000000 | 26.07 MPa |
| Route (41), archived published values (not reconstructed) | 313.211970 | 128.135011 | 272.739620 | 43.96 MPa |
| Modal BE reference (Python) | 269.247118 | 105.391861 | 235.000000 | — |
| Constrained 3D reference (Python) | 269.247118 | 105.391861 | 235.000000 | 1.4e-14 MPa |
| Native `PlaneStressJ2ProjectedLaw` | 269.247118 | 105.391861 | 235.000000 | 7.7e-12 MPa |

The reconstruction of route (39) reproduces the archived published values to
1e-6 MPa, validating the interpretation. The counterexample is discriminating:
route (39) fails the exact-return regression by 26 MPa while q passes.

### 5.2 Second counterexample: verification loading path (E = 210000, nu = 0.3, fy = 400 MPa, virgin, ey = -0.5 ex, gamma_xy = 0)

Analytical first yield: the elastic direction is proportional to
(0.85, -0.20, 0); normalized to q = fy this gives ex_y = 1.79497e-3 and
**sigma = (352.091, -82.845, 0) MPa** — derived independently in
`verification/scientific_reference.first_yield_state` and matching the
reported approximately (352.1, -82.8) MPa.

Results at 4000 increments per 1% axial strain (native projected vs modal BE
agree to ~1e-12 MPa at every point; constrained 3D to ~1e-12 MPa):

| Axial strain | Projected sigma_x | Projected sigma_y | Route (39) sigma_x | Route (39) sigma_y |
|---|---:|---:|---:|---:|
| First yield (1.795e-3) | 352.091 | -82.845 | 352.091 | -82.845 |
| 0.005 | 387.938 | -23.121 | 352.091 | -82.845 |
| 0.010 | 398.511 | -2.962 | 352.091 | -82.845 |
| 0.020 | 399.976 | -0.047 | 352.091 | -82.845 |

Analytical explanation: under the proportional path the elastic trial is
always on the ray (0.85, -0.20, 0); the direct algebraic route (39) scales it
radially to q = fy at every increment, so the stress is pinned at the
first-yield point for all later increments. The exact discrete backward-Euler
update instead accumulates plastic strain with the evolving flow direction;
under the prescribed proportional path the associated perfect-plastic model
tends toward the uniaxial-stress state on the yield surface whose flow
direction aligns with the strain rate, i.e. grad q ∝ (1, -1/2, 0), which gives
sigma_y = 0 and sigma_x = fy = 400 MPa — the asymptotic limit. The finite
endpoint (399.976, -0.047) at ex = 0.02 is close to but **not exactly** the
asymptote; the coincidence of rounded stresses at (400, 0) is not asserted as
equality. The 2% endpoint is a mathematical constitutive benchmark, not
validation of infinitesimal-strain assumptions for a particular structure.

### 5.3 Increment refinement (40 / 400 / 4000 per 1% axial strain)

Endpoint ex = 0.02:

| Refinement | Route (39) vs BE | modal BE vs fine reference |
|---|---:|---:|
| 40 | 82.778 MPa | 0.0202 MPa |
| 400 | 82.796 MPa | 0.00165 MPa |
| 4000 | 82.798 MPa | 0 (reference) |

The route-(39) discrepancy is **persistent**: it does not decrease under
refinement (it is an algorithmic difference of the constitutive evolution, not
finite-step integration error). The consistent updates' finite-step error
decreases toward the fine-increment reference (0.020 -> 0.0017 -> 0 MPa),
separating integration error from the persistent published-route difference.

## 6. Deliverables and provenance

`results/scientific_qualification/` contains: `s235_literature_counterexample.csv`,
`virgin_campaign.csv` (20,000 rows), `incremental_campaign.csv` (15,000 rows),
`newton_convergence.csv`, `rotational_covariance.csv`,
`literature_path_comparison.csv`, `literature_path_refinement.csv`,
`literature_path_curves.csv` (full paths at the finest level),
`summary.json`, `metadata.json`, `provenance.json` (SHA-256 of every evidence
file, documented companion hashes and availability limitation, Crossref-verified
bibliography), `test.log`, and `plots/*.svg` (stress vs axial strain,
sigma_x-sigma_y path with yield surface, refinement endpoints, Newton
iteration comparison, virgin-error histogram), regenerated by
`scripts/plot_scientific_qualification.py` (stdlib only).

## 7. Limitations

- Companion v1.1 scripts were not rerun byte-identically (archive unavailable
  in this environment); archived companion numbers are quoted from roadmap
  rev 7 and clearly labelled.
- Native projected-law Newton iteration counts are not exposed; the zero-vs-
  lower-bound comparison is a Python-replica campaign at identical tolerance,
  with the native start code-inspected.
- The van 't Hof et al. (2023) original PDF was unavailable; route (39) is a
  stated direct algebraic reconstruction validated against archived
  single-step values, and route (41) is quoted archived, not reconstructed.
- The 2% strain endpoint is a constitutive benchmark within infinitesimal
  theory, not a physical large-strain validation.
