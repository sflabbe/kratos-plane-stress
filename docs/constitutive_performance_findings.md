# Task 05 — Native constitutive performance and accuracy qualification (findings)

Measured computational cost of the three available native three-component
plane-stress J2 integrators (S235: E = 210000 MPa, nu = 0.3, fy = 235 MPa,
H = 0) on the pinned Kratos v10.4.3 Release install
(`96bad120e292818e24589cb5edc5a1237c89c550`), with accuracy measured alongside
cost. Evidence package: `results/constitutive_performance/`
(`metadata.json`, `benchmark_configuration.json`, `native_timing_raw.csv`,
`native_timing_summary.csv`, `accuracy_comparison.csv`,
`increment_refinement_cost.csv`, `workload_coverage.json`, `summary.json`,
`test.log`, build/run logs, `python_interface_timing.csv`, `plots/`).
Reproduction: `scripts/generate_constitutive_workloads.py` →
`scripts/run_constitutive_benchmark.sh` (WSL2) →
`scripts/run_python_interface_benchmark.py` →
`scripts/analyze_constitutive_performance.py` →
`scripts/plot_constitutive_performance.py`.

## 1. Benchmark architecture

- **Native level (primary):** `bench/constitutive_benchmark.cpp`, a small
  standalone executable compiled with g++-13 `-std=c++20 -O3 -DNDEBUG -fopenmp
  -funroll-loops` (same flags as the pinned Release build) and linked against
  the already-compiled pinned libraries (`libKratosCore`,
  `libKratosConstitutiveLawsCore`, `libKratosStructuralMechanicsCore`,
  `libKratosShellConstitutiveLawsCore`). The Python interpreter and pybind11
  are entirely outside the timed region. The actual registered law classes are
  instantiated directly: the stock law as its exact registered template
  instantiation `GenericSmallStrainIsotropicPlasticityPlaneStress<
  GenericConstitutiveLawIntegratorPlasticity<PlaneStressVonMisesYieldSurface<
  PlaneStressVonMisesPlasticPotential<3>>>>` (registration name
  `SmallStrainIsotropicPlasticityPlaneStressVonMisesVonMises`), plus
  `PlaneStressJ2ElastoPlasticLaw` (H=0) and `PlaneStressJ2ProjectedLaw`.
- **API level (secondary, reported separately):** `python_interface_timing.csv`
  — the same workloads through the Python bindings. These include interpreter
  and call overhead and are never presented as kernel costs.
- **Common entry point:** `CalculateMaterialResponsePK2` /
  `FinalizeMaterialResponsePK2` for all three laws (the stock law's PK2
  delegates to Cauchy internally). Options per operation: `stress` =
  COMPUTE_STRESS only, `tangent` = COMPUTE_CONSTITUTIVE_TENSOR only, `combined`
  = both. `finalize`/`finalize_repeat` time `FinalizeMaterialResponsePK2`
  alone. `increment` times the accepted history H with evaluation and
  finalization clocked separately per step. `empty` is the harness-overhead
  loop (measured ~0.9 ns/call, reported, not subtracted).
- **Timing methodology:** `std::chrono::steady_clock`; 7 repetitions × 30
  batches × 512 pool inputs per (law, workload, op); one untimed warm-up batch
  per repetition; op order rotated per repetition; 3 independent process runs;
  `taskset -c 4`, `OMP_NUM_THREADS=1`; stress/tangent checksums accumulated
  into every batch row (anti dead-code elimination). Setup (clone, preload,
  commit) is outside the timed region. Median/p10/p90/min/max and per-process
  medians are in `native_timing_summary.csv`.
- **Fixed-history verification:** trial-only loops never finalize; after all
  batches, pool input 0 is re-evaluated and the response compared bitwise with
  the warm-up response (`history_unchanged` flag, `workload_coverage.json`:
  0 violations across all 27 law×workload×op combinations × 3 runs). Note: the
  j2 law's `GetValue(SHELL_CL_EQUIVALENT_PLASTIC_STRAIN)` exposes the *trial*
  value, so a GetValue-based checksum is not a valid committed-state probe for
  it; the response-determinism probe is law-agnostic.

## 2. Environment (metadata.json)

Pinned v10.4.3 Release (`96bad120…`), Debian WSL2, Python 3.13.5, g++-13.3.0
(build compiler; Release `-O3 -DNDEBUG -funroll-loops -fopenmp`, OpenMP, no
MPI), AMD Ryzen 9 9950X3D, 32 cores, 45 GB RAM, single core (cpu4) pinned for
timed runs, OMP_NUM_THREADS=1, LD_PRELOAD unset (stock Core; the G01d mortar
work used test-time library interposition only and does not affect these
libraries). Loaded application libraries listed in `metadata.json`.

## 3. Constitutive configuration (benchmark_configuration.json)

Identical S235 H=0 material, strain/stress conventions (engineering shear
Voigt `(exx, eyy, gamma_xy)` / `(sxx, syy, tau_xy)`) and process info
(STEP=2 to avoid the stock law's STEP==1 elastic-only first-computation
branch; identical for all laws) for all three laws. Tangent strategies differ
by design and are measured, not hidden:

- **stock**: generic backward-Euler integrator (not identical to exact discrete
  BE — its actual error is reported, not forced) + default
  `TANGENT_OPERATOR_ESTIMATION` = second-order numerical perturbation
  (`TangentOperatorCalculatorUtility`).
- **j2 (constrained 3D, H=0)**: one `Integrate` per response computes stress
  and analytical condensed tangent together; local substepping and the FD
  tangent fallback are tracked via the public `SHELL_CL_*` diagnostics
  (`law_diagnostics.json`): 0 substepped calls, 0 tangent fallbacks, max
  substep depth 0 across all benchmark workloads.
- **projected**: analytical tangent, but `CalculatePK2Stress` and
  `CalculateElasticMatrix` each run the full `Integrate`, so `combined` costs
  two return mappings and `tangent`-only does not write the stress vector
  (documented production behavior, preserved). `FinalizeMaterialResponse*`
  re-runs `Integrate` (finalization is not trivial for this law).

## 4. Task 04 preliminary corrections (bounded, Sec 3)

All implemented and green (`results/scientific_qualification/test.log`,
03b + 03b.1 + 04 suites pass):

- **3.1 Paired Newton initialization:** the campaign now draws one shared
  trial sequence and solves both starts on identical trials (same tolerances,
  residual, iteration cap). Steel campaign: 49,564 plastic trials,
  mean lower-minus-zero −4.393 corrections, max 0, **0 cases** needing more
  corrections from the lower bound, 0 convergence failures (per-trial rows in
  `newton_paired.csv`). Reproduces the independent corrected campaign
  (8.775 vs 4.382 mean, max 12/6) — still numerical replica measurements, not
  observed native iteration counts.
- **3.2 Constrained-3D coverage:** extended from an 800-state subset to the
  **full** deterministic campaigns — all 20,000 virgin states and all 15,000
  incremental increments (worst 1.31e-10 / 1.30e-10 MPa vs native). Exact
  counts recorded in `summary.json`.
- **3.3 Rotational covariance:** extended to committed plastic strain vector
  and 3x3 tensor, equivalent plastic strain, and the algorithmic tangent with
  the derived transform C′ = R_s C R_sᵀ (R_e = R_s⁻ᵀ verified numerically to
  1.1e-16; the engineering-Voigt operators are not orthogonal). Worst relative
  diffs: stress 4.3e-16, ep vector/tensor 6.5e-19, alpha 8.7e-19, tangent
  3.6e-16. Small-strain material-frame covariance only.
- **3.4 Literature flow residuals:** no more zero placeholders — actual
  residuals where an update and flow increment exist (internal plastic variable
  for native/modal-BE/constrained-3D; explicitly labelled *inferred through
  elastic compliance* for the stress-only route-(39) reconstruction), `NA`
  otherwise; signed computed `(q−fy)/fy` on every row.
- **3.5 Packaging:** `.gitignore` exceptions added for
  `results/scientific_qualification/*.csv` and
  `results/constitutive_performance/*.csv`; hashes regenerated in
  `metadata.json`.

## 5. Measured native results (median ns/call; full table in native_timing_summary.csv)

| workload (regime) | op | stock | j2 | projected |
|---|---|---|---|---|
| A elastic virgin | stress | 160 | 134 | **22** |
| A elastic virgin | combined | 161 | 133 | 42 |
| C plastic virgin | stress | 453 | 1165 | **124** |
| C plastic virgin | tangent | 3403 | 1157 | **123** |
| C plastic virgin | combined | 3421 | 1153 | 237 |
| B elastic after plastic history | tangent | 813 | 133 | 22 |
| G large overstress (q/fy 3–8) | combined | 4057 | 1177 | 238 |
| F1 near-yield elastic | stress | 164 | 134 | 22 |
| F2 near-yield plastic | stress | 311 | 831 | 103 |
| H mixed history (96 accepted increments) | stress | 425 | 996 | **100** |
| H | combined | 2966 | 996 | 199 |
| H | increment_total (eval+finalize) | 2918 | 1010 | **344** |
| H | finalize (pool, new target each call) | 351 | 981 | 101 |
| any | finalize_repeat (same target) | 146 | **6** | 26 |
| any | empty (harness overhead) | 0.9 | 0.9 | 0.9 |

Measured speedups (projected vs stock): stress-only 3.7–7.4× (elastic 7.4×,
plastic 3.7×, mixed history 4.3×); tangent-only up to **27–30×** in plastic
regimes (stock pays for second-order numerical perturbation; projected/j2 pay
~one analytical tangent); combined 3.8× elastic to **14–15×** plastic; accepted
increment (H) **8.5×**. j2 vs stock: ~1.2× elastic, ~0.4× plastic stress-only
(constrained 3D iteration is more expensive), ~3× for tangent/combined/increment.

Behavioral cost findings:

- **Projected law combined = 2× stress-only** (measured 42 vs 22 ns elastic,
  237 vs 124 ns plastic) because stress and tangent each re-run `Integrate`;
  its finalize also re-runs `Integrate` (101 ns plastic) — finalization is
  **not** trivial for this law.
- **j2 law finalize-after-trial is nearly free** (finalize_repeat ≈ 6 ns): it
  only recomputes when the target changed since the last trial
  (`SameTarget` check). With a new target per call it costs a full integrate
  (981 ns plastic).
- **Stock law finalize is a full re-integration** (~146–560 ns) — it recomputes
  elastic matrix + plastic return on every finalize regardless of repetition.
- Elastic vs plastic cost ratio: projected ~5.7× (22→124 ns), stock ~2.8×
  stress-only but ~21× for the tangent (numerical perturbation dominates),
  j2 ~8.7×.
- Near-yield states (F1/F2) behave like their side of the transition; large
  overstress (G, q/fy up to 8) costs ~1.25× a normal plastic step for
  projected, ~1.2× for stock stress, ~1.2× tangent — no pathological blow-up.

## 6. Accuracy measured alongside cost (accuracy_comparison.csv, native_verify.csv)

- **projected**: worst error vs exact discrete modal BE over all 4,608 trial +
  96 history states: **1.3e-10 MPa** (target 1e-4) — PASS on every workload.
- **j2 (constrained 3D)**: worst vs independent constrained-3D reference
  **2.2e-6 MPa** (target 0.005) — PASS on every workload; vs modal BE
  2.2e-6 MPa reported. Yield residuals ≤ 9.3e-9 relative.
- **stock**: actual error vs exact BE reported (not required to match): 0 in
  virgin elastic, 22.8 MPa elastic-after-plastic, 57–85 MPa plastic virgin,
  168 MPa at large overstress, 14.3 MPa over history H — consistent with the
  documented stock finite-step scheme difference (Tasks 01/02).
- **Tangent FD spot checks** (central FD h=1e-8 at fixed committed state, 72
  states): worst relative Frobenius stock 6.8e-10, j2 1.4e-6, projected 1.7e-10.
- All responses finite (the projected law hard-errors on non-finite output;
  none occurred).

## 7. Accuracy vs cost — uniaxial-strain refinement (increment_refinement_cost.csv)

Path exx: 0 → 0.002 (uniaxial strain), n = 1…1024 committed increments,
median of 3 reps; errors vs exact discrete BE at the same n and vs a fine
reference (modal BE n = 4096, endpoint 269.9903 MPa):

- **projected**: err vs same-n BE ≤ 3.4e-11 MPa at every n; 165–371 ns per
  accepted increment; total path cost 0.37 µs (n=1) → 169 µs (n=1024).
- **j2**: err vs same-n BE ≤ 5.0e-7 MPa (nonmonotone in n, reported as
  measured); 463–1723 ns/inc; 1.4 µs → 490 µs.
- **stock**: err vs same-n BE 19.1 MPa (n=1) → 0.055 MPa (n=1024), monotone;
  1.2–3.7 µs/inc; 3.7 µs → 1.28 ms.
- Endpoint accuracy at lowest measured cost: projected reaches the fine
  reference within 0.014 MPa at n=1024 for 169 µs total; j2 within 0.014 MPa
  at 490 µs; stock needs n≥1024 for 0.04 MPa at 1.28 ms. Exact discrete BE at
  the same n is a discrete-reference comparison, not the exact
  continuous-path solution; no claim is made that lower constitutive error
  reduces global FE time.

## 8. Python-interface (API-level) measurements — python_interface_timing.csv

Same workloads through Python bindings, median ns/call: stock 4,970–5,560;
j2 3,589–4,608; projected 3,457–3,955. The Python/pybind11 overhead is
~3.4–3.5 µs per call on top of the native kernel (e.g. projected stress-only
22 ns native vs 3,457 ns API) and roughly equalizes the three laws at API
level. These are API-level measurements only; the native numbers above are the
kernel costs.

## 9. Variability and limitations

- Per-process medians agree within a few percent; p10–p90 spread is small
  (see `timing_variability.svg`); harness empty-loop overhead 0.9 ns/call,
  reported not subtracted. Single core pinned; machine otherwise idle during
  timed runs (Task 04 suite ran on a different core earlier, not during timed
  runs).
- Medians are over 630 batches per (law, workload, op) per process run;
  individual batch rows are retained in `native_timing_raw.csv`.
- Workloads are deterministic material-point states (seed 20261205), verified
  regime-by-regime against the modal-BE reference before timing
  (`workload_coverage.json`): A 512/512 elastic, C/D 512/512 plastic,
  E 479/512 plastic nonproportional, F1 512 elastic / F2 512 plastic within
  ±0.5% of fy, G q/fy 3.0–8.0, H 23 elastic + 73 plastic + 3 transitions.
- These are material-point microbenchmarks; no shell-level or global FE
  speedup is inferred.

## 10. Through-thickness cost model for Tasks 06a/06b (Sec 14, model — not measured shell performance)

`ThicknessIntegratedIsotropicConstitutiveLaw` (inspected, unmodified):
composite **Simpson** rule through the thickness with N points (default
**5**, configurable via `thickness_integration_points`), uniform spacing
t/(N−1). It owns **N independent cloned sub-laws** (`mConstitutiveLaws[i]`),
each with its own committed history. One section response calls
`CalculateMaterialResponseCauchy` on **every layer** (flags forwarded, so one
call per layer yields stress and tangent together); strain per layer is
membrane + z·curvature; transverse shear (components 6/7) is elastic
Stenberg-stabilized inside the wrapper, not delegated to the sub-law.
`FinalizeMaterialResponseCauchy` loops all N layers calling the sub-law
finalize. Operation-count model for a modern shell (labelled model, not a
measurement): per element per surface quadrature point per Newton iteration:
N_layer inner combined evaluations; per accepted step: N_layer evaluations +
N_layer finalizations. E.g. MITC4 (4 surface points) × 5 thickness points =
**20 inner law calls per element-iteration**, 40 per accepted step with
finalization. With the measured medians (plastic combined ~237 ns projected /
~3.4 µs stock; H increment ~344 ns projected / ~2.9 µs stock), that is the
per-material-point multiplier to apply in shell-level benchmarks of 06a/06b —
measure at shell level there, do not extrapolate this microbenchmark.

## 11. Implications for Tasks 06a/06b

- At shell level, the dominant constitutive cost is **combined
  stress+tangent per Newton iteration** and **finalize per accepted step**;
  measure those at section/element level (wrapper multiplies by N_layer=5 by
  default). Stress-only trial evaluations are cheap for all laws but are not
  the production workload.
- The stock law's numerical tangent dominates its plastic cost (~3.4 µs vs
  453 ns stress-only); the projected law's combined cost is 2× its
  stress-only cost by construction; the j2 law's combined ≈ stress-only but its
  stress integration itself is the most expensive of the three in plastic
  regimes (~1.1 µs).
- Accuracy at equal cost strongly favors the projected law at material-point
  level (1.3e-10 MPa at ~237 ns combined plastic vs stock's 57–168 MPa at
  ~3.4 µs); whether this survives to global FE time is a 06a/06b question.
- Python-API overhead (~3.4 µs/call) dominates all three laws at scripting
  level; irrelevant inside a compiled element loop.

## 12. Modified and created files

Created: `bench/constitutive_benchmark.cpp`,
`scripts/{generate_constitutive_workloads,build_constitutive_benchmark,run_constitutive_benchmark,probe_bench_ops,record_benchmark_environment,run_python_interface_benchmark,analyze_constitutive_performance,plot_constitutive_performance}.{py,sh}`,
`docs/constitutive_performance_findings.md`, `results/constitutive_performance/`
(full evidence package).
Modified (diagnostic corrections only, production code untouched):
`verification/scientific_reference.py`, `tests/test_scientific_qualification.py`,
`.gitignore`, `WORK_PLAN.md`, `docs/VERIFICATION_PLAN.md`.
No production constitutive law, shell element, wrapper or Core file was
modified. No files were staged or committed.
