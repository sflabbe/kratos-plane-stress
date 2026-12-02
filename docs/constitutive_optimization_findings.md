# Task 05b — Fused projected constitutive response and controlled performance regression (findings)

Qualification of the owner-supplied optimization patch
`kratos-plane-stress-task05b-fused-response.patch`, which adds a
`CalculateMaterialResponsePK2()` override to `PlaneStressJ2ProjectedLaw` that
computes a combined stress+tangent request from a **single** local
`Integrate()` result instead of two. All numbers below come from the
**corrected** Task 05b benchmark harness measured fresh against both the
unmodified (baseline) and the optimized implementation on the pinned Kratos
v10.4.3 Release install (`96bad120e292818e24589cb5edc5a1237c89c550`, GCC 13.3,
`-O3 -DNDEBUG`, single core `taskset -c 4`, `OMP_NUM_THREADS=1`).
Evidence package: `results/constitutive_optimization/`
(`metadata.json`, `baseline/`, `optimized/`, `numerical_regression.csv`,
`response_contract_checks.csv`, `performance_comparison.csv`, `summary.json`,
`test.log`, `analyze.log`, build/run/probe/verify logs, source+binary hashes,
`workload_input_hashes.txt`, `reproduction_commands.txt`).
The historical Task 05 evidence in `results/constitutive_performance/` is
untouched and remains the *historical* baseline; it was produced with the
uncorrected harness and is not mixed with the Task 05b numbers.

**Task 06a preflight closure (evidence-consistency note).** The archived
`results/constitutive_optimization/test.log`, `baseline/test_baseline.log` and
`optimized/test_optimized.log` record `probe_exit=127` and
`j2_projected_shell_patch exit=1 vtk_files=0` /
`j2_projected_mitc4_patch exit=1 vtk_files=0`. Those attempts were invoked from
a working directory that did not contain `MainKratos.py` /
`ProjectParameters.json` (the canonical examples require the process CWD to
be the example directory); they are preserved unchanged as *historical failed
attempts* and are not evidence about the constitutive implementations. The
separately identified successful reruns live in
`results/constitutive_optimization/preflight_rerun/` (`probe_rerun.log`,
`examples_rerun.log`, `vtk_comparison.csv`, baseline/optimized example trees):
the initial-state probe was rerun against both the preserved baseline install
and the optimized install (exact executables, sha256 hashes, `ldd` output,
exit=0, 640 rows each, CSVs byte-identical), and both canonical projected shell
examples were rerun from their own directories on both installs (exit=0,
8 VTK files each, VTK trees byte-identical baseline vs optimized). See
`docs/modern_shell_integration_findings.md` §0.

## 1. Original redundant dispatch mechanism (verified against the pinned sources)

`LinearPlaneStress` (base of the projected law) does not override
`CalculateMaterialResponsePK2`; the dispatch resolves to
`ElasticIsotropic3D::CalculateMaterialResponsePK2` on the pinned Core
(`applications/StructuralMechanicsApplication/custom_constitutive/elastic_isotropic_3d.cpp:59`),
which prepares the strain vector once, then calls
`CalculatePK2Stress(...)` **and** `CalculateElasticMatrix(...)` when both
`COMPUTE_STRESS` and `COMPUTE_CONSTITUTIVE_TENSOR` are set. The projected
law's overrides each call `Integrate()` once, so a combined request performed
**two identical local integrations** (same committed history, same effective
strain) and kept only the first stress and the second tangent. `CalculateMaterialResponsePK1/Kirchhoff/Cauchy`
all delegate to the PK2 virtual on this base, so the redundancy applied to all
four stress-measure entry points.

## 2. Fused response design (patch review)

The override (`plane_stress_j2_projected_law.cpp`) intercepts only requests
with **both** flags set; every other request is forwarded unchanged to
`BaseType::CalculateMaterialResponsePK2`, preserving the inherited
single-output and no-output paths byte-for-byte. For the combined request it:

1. prepares the caller's strain vector exactly as the pinned base does
   (`CalculateCauchyGreenStrain` when `USE_ELEMENT_PROVIDED_STRAIN` is off,
   then `AddInitialStrainVectorContribution`, i.e. subtract the initial strain
   exactly once);
2. calls `Integrate()` **once**;
3. writes `result.stress` to both the returned stress vector and the internal
   `mTrialStress` (trial-stress convention preserved: the internal trial stress
   is the pure return result), then applies
   `AddInitialStressVectorContribution` **only to the externally returned
   stress vector** — the initial stress is added exactly once and never enters
   the trial stress;
4. writes `result.tangent` to the constitutive matrix, resizing 3x3 buffers as
   the inherited paths do.

`Integrate()` is `const` and a pure function of the committed history and the
effective strain, so both outputs from one call are bitwise identical to the
two calls of the baseline. No cache, no new state, no change to
`FinalizeMaterialResponse*` (finalization still reintegrates the accepted
target once). The override occupies an existing vtable slot (the base declares
the virtual), so the class layout and ABI are unchanged; the benchmark and
probe executables are ABI-compatible with both libraries.

Patch application state: the owner had already applied the patch to the
working tree (unstaged). Verified with `git apply --check --reverse` (clean)
and by hunk-level comparison of `git diff` against the patch file. One
minimal necessary correction was made to the supplied test
`tests/test_projected_combined_response.py`: `KM.VON_MISES_STRESS` does not
exist on the pinned Core bindings; the variable lives in
`KratosMultiphysics.StructuralMechanicsApplication`, so the test now uses
`SMA.VON_MISES_STRESS` (2 lines). No production-code corrections were needed.

## 3. Build and binary verification

- Baseline binaries were preserved **before** any rebuild
  (`.build/install` copied to `.build/install-task05b-baseline`; hashes in
  `baseline/source_and_binary_hashes.txt`). The preserved baseline
  `libKratosShellConstitutiveLawsCore.so` (sha256 `5b85aad5…`) has **no**
  `PlaneStressJ2ProjectedLaw::CalculateMaterialResponsePK2` symbol.
- Incremental rebuild (`cmake --build .build/build --target install`) recompiled
  exactly the two affected application objects and relinked/installed the
  ShellConstitutiveLaws targets — no full Kratos rebuild
  (`optimized/build.log`). The new core library (sha256 `5dfd40d9…`) exports
  `Kratos::PlaneStressJ2ProjectedLaw::CalculateMaterialResponsePK2` (symbol
  present, `nm -DC`). Each benchmark/probe binary is rpath-bound to its own
  install; per-run loaded-library paths and hashes are in
  `<impl>/provenance_run*.txt` and the run logs (`[loaded-lib]` lines).

## 4. Corrected benchmark methodology (Section 5 of the task)

`bench/constitutive_benchmark.cpp` was corrected:

- **5.1** Output buffers are poisoned (`-777`/`-999`) before every operation;
  the timed loop consumes **only** contractually requested outputs; unrequested
  buffers are checked to be untouched afterwards (`untouched_ok`). Finalization
  ops never read the stress buffer in the timed region (an unchanged buffer is
  not a calculated result); committed diagnostics are taken outside the timed
  region. Requested outputs are accumulated into a checksum inside the timed
  loop so the measured calculations cannot be eliminated.
- **5.2** Per trial operation: committed observables (plastic strain vector,
  equivalent plastic strain, plastic dissipation) are snapshotted before/after,
  and a subsequent independent probe response at `pool[0]` must be bitwise
  identical to the warm-up probe. Committed vs trial semantics are explicit:
  only the projected law's `SHELL_CL_*` `GetValue` variables are committed-valued
  (they read `mCommitted*`); for the j2 law they read `mTrialResult` and for the
  stock law the trial internal state, so for those laws the bitwise probe
  response is the committed-state evidence (limitation recorded in the
  `committed_semantics` column). Repeated finalization at an already committed
  target is checked idempotent (189/189 rows).
- **5.3** Deterministic schedule: within each workload, each repetition rotates
  **both** the law order and the op order by `rep`; identical `--laws/--ops/--reps`
  for baseline and optimized. Process runs were interleaved (baseline run1, then
  optimized run1 / baseline run2 / optimized run2 / baseline run3 / optimized run3).
- **5.4** Workloads regenerated with the existing generator and seed
  (`scripts/generate_constitutive_workloads.py`, seed 20261205): byte-identical
  to the archived Task 05 workload CSVs; counts and regime classifications
  verified against `results/constitutive_performance/workload_coverage.json`;
  SHA-256 in `workload_input_hashes.txt`.
- **5.5** Separate ops for all six timing boundaries: `stress`, `tangent`,
  `combined`, `finalize` (no matching prior trial), `finalize_repeat` (repeated
  at committed target), `finalize_after_trial` (matching trial, finalize timed),
  `increment_total` (complete accepted increments, one full 96-step history
  pass per batch, batch-level clock) plus `increment_eval`/`increment_finalize`
  per-step splits. `empty` measures loop overhead (0.84 ns/call); `clock`
  measures the `steady_clock` call overhead (**19.2–19.6 ns/call**) — batch-level
  clocks are used for all primary measurements, so the per-call clock overhead
  is negligible there (<0.1% of a 512-call batch) and is reported as the
  limitation for the per-call component splits (`clock_mode=per_call` rows).

## 5. Response-contract qualification (Section 8)

Run against **both** implementations (logs: `<impl>/test_<impl>.log`):

- Supplied `tests/test_projected_combined_response.py` (all four stress
  measures, all flag combinations, elastic/plastic targets, virgin and
  non-virgin histories, rejected trials, finalize at a different target,
  untouched buffers, committed plastic strain / equivalent plastic strain /
  dissipation): **PASS on both**.
- Extended `tests/test_projected_task05b_contracts.py`: **PASS on both** —
  8.2 internally calculated strain (`USE_ELEMENT_PROVIDED_STRAIN` off, valid
  deformation gradient, all four measures, response matches the element-provided
  path at the same Cauchy-Green strain, committed history unchanged);
  8.3 output dimensions (empty buffers resized to 3 / 3x3; tangent-only leaves
  the stress vector poisoned; stress-only leaves the tangent poisoned);
  8.4 material history (trial idempotence, trial A then B, rejected trials then
  a different accepted target, multiple trials then one finalize, clone
  independence, reinitialization, elastic unloading and renewed yielding);
  8.5 failure behavior (E<=0, nu outside (-1, 0.5), fy<=0, missing YIELD_STRESS
  in `Check`, non-finite strain — all still raise on both implementations).
- 8.1 initial state: the pinned v10.4.3 Python bindings do not expose
  `InitialState`/`ConstitutiveLaw.SetInitialState`, so a native probe
  (`bench/task05b_initial_state_probe.cpp`) exercises it: initial strain only,
  initial strain + initial stress, virgin/preloaded/after-finalize, F-based
  strain. **640/640 rows bitwise identical** baseline vs optimized, and the
  analytic contract holds exactly (0 deviation over 20 checked rows): returned
  stress = pure return at `target − initial_strain` plus initial stress added
  exactly once; `VON_MISES_STRESS` (internal trial stress) = q of the pure return
  without the initial stress.

## 6. Numerical regression (Section 9)

- Benchmark verify passes (12,576 rows: all laws × all workloads ×
  trial/history): **bitwise identical** optimized vs baseline for every law
  (projected 4192/4192, j2 4192/4192, stock 4192/4192), including committed
  observables. Python response dumps (full 3x3 tangent + committed state per
  input): projected 4192/4192 and j2 4192/4192 bitwise identical. Initial-state
  probe: 640/640 bitwise identical.
- Against the independent references carried in the workloads: projected worst
  error vs the modal backward-Euler reference **1.28e-10 MPa** (Task 05
  acceptance 1e-4) and vs the constrained-3D reference 1.28e-10 MPa; j2 worst
  2.23e-6 MPa (tolerance 5e-3); stock 168 MPa — the known stock
  integration-scheme difference, unchanged (stock is an unchanged control).
- Full regression suites on **both** implementations, all green:
  `test_native`, `test_canonical_native`, `test_reference`, `test_canonical_inputs`
  (native baseline tests), `test_projected_qualification` (03b),
  `test_projected_coverage_closure` (03b.1), `test_scientific_qualification`
  (Task 04). Canonical projected-law shell examples `j2_projected_shell_patch`
  and `j2_projected_mitc4_patch` run via `MainKratos.py` on both: exit 0 and
  **bitwise identical VTK output trees**.
- No regression found; no acceptance criterion was relaxed.

## 7. Controlled before-and-after timings (Section 11/12)

Median ns/call over 7 reps × 30 batches × 3 interleaved process runs
(512-call pools; full table in `performance_comparison.csv`):

| projected law, workload | op | baseline | optimized | speedup |
|---|---|---:|---:|---:|
| A_elastic_virgin | combined | 43.19 | 22.25 | 1.94x |
| C_plastic_virgin | combined | 224.85 | 116.76 | 1.93x |
| E_nonproportional_plastic | combined | 221.25 | 114.16 | 1.94x |
| F2_near_yield_plastic | combined | 196.47 | 99.67 | 1.97x |
| G_large_overstress | combined | 236.42 | 123.24 | 1.92x |
| H_mixed_history | combined | 198.81 | 100.92 | 1.97x |
| C_plastic_virgin | stress | 115.53 | 116.15 | 0.99x |
| C_plastic_virgin | tangent | 117.83 | 118.72 | 0.99x |
| C_plastic_virgin | finalize | 116.85 | 117.46 | 0.99x |
| C_plastic_virgin | finalize_repeat | 25.56 | 25.42 | 1.01x |
| C_plastic_virgin | finalize_after_trial | 127.61 | 128.31 | 0.99x |
| H_mixed_history | increment_total | 269.62 | 181.49 | 1.49x |
| H_mixed_history | increment_eval | 196.39 | 110.80 | 1.77x |
| H_mixed_history | increment_finalize | 111.22 | 111.87 | 0.99x |

- The combined response drops to essentially the single-integration cost
  (~100–124 ns plastic, ~22 ns elastic) — the expected outcome of removing the
  duplicate `Integrate()` — a **1.92–1.97x** speedup on combined requests,
  uniform across elastic, plastic, nonproportional, near-yield and
  large-overstress regimes. This is a measured result, not a claimed exact 2x.
- Unchanged operations are unchanged, as required: stress-only, tangent-only,
  finalize, finalize_repeat, finalize_after_trial all at 0.98–1.02x, and the
  stock/j2 controls show 1.00–1.07x (noise) on every op — no unexpected side
  effects. The complete accepted increment improves 1.49x overall (its
  evaluate part 1.77x, its finalize part unchanged).
- Speedups relative to the unchanged controls (median, combined plastic
  C_plastic_virgin, optimized): optimized projected is **27.5x faster than
  stock** (3213.71 vs 116.76 ns) and **9.5x faster than constrained-3D j2**
  (1107.56 vs 116.76 ns). These keep the established integration-scheme
  differences explicit (stock uses its default second-order numerical
  tangent; j2 uses the safeguarded constrained-3D integrator with substepping).
- No claim is made about shell-element or global-solver speedup; the wrapper
  calls the sub-law per integration point (see Task 05 Sec 14 cost model).

## 8. Timing limitations

- Single pinned core (`taskset -c 4`), 3 process runs, 7 reps × 30 batches;
  medians with p10/p90 dispersion are in `performance_comparison.csv`
  (per-process medians included). Microbenchmarks are not extrapolated to
  structural analyses.
- Per-call `steady_clock` overhead is 19.2–19.6 ns (quantified by the `clock`
  op); it affects only the `clock_mode=per_call` component splits
  (`finalize_after_trial`, `increment_eval`, `increment_finalize`), not the
  batch-level primary measurements.
- The stock law writes both output buffers regardless of the request flags
  (`untouched_ok=0` for its stress-only/tangent-only rows) — pre-existing stock
  behavior of the unchanged control, not a harness artifact.

## 9. Remaining optimization opportunities (analysis only — not implemented)

Inspection of `Integrate()` and the finalize path; documented only, per the
task restrictions:

- **A. Demand-driven tangent construction.** `Integrate()` always builds the
  consistent 3x3 tangent (three 3x3 products) even for stress-only requests
  and for finalization. Skipping it when only stress/state commitment is
  requested would save the tangent algebra there, but the tangent is also part
  of the law's validation surface; any skip must keep the finite-value and
  yield-consistency checks intact.
- **B. Demand-driven history construction.** The plastic-strain/history
  updates are cheap relative to the tangent, but for fixed-history trial
  requests the candidate history is only needed by `CalculateValue()` trial
  reporting; the existing trial-state semantics would have to be preserved.
- **C. Finalization reuse.** `FinalizeMaterialResponseCauchy` reintegrates the
  accepted target even when a matching trial already produced that result.
  Safe reuse would need to match effective target strain (including initial
  strain), properties, committed-state revision, and must not survive rejected
  trials, cloning, serialization or reinitialization, and must handle
  finalize-without-trial. A persistent cache is explicitly out of scope.
- **D. Modal tangent algebra.** The tangent is assembled as
  `T^-1 (R - h n^T R/(n^T h)) T D_e` with fixed 3x3 loops; the modal structure
  (diagonal R, rank-one update) admits a closed form, but any rewrite must
  preserve engineering shear conventions and the exact consistent discrete
  derivative — bitwise equality with the current tangent is the acceptance
  bar.

## 10. Files

Modified/added in the working tree (all unstaged; no Git operations performed):
owner-applied patch files (`plane_stress_j2_projected_law.{h,cpp}`,
`tests/test_projected_combined_response.py`, `.gitignore`) plus Task 05b
additions: `bench/constitutive_benchmark.cpp` (corrected harness),
`bench/task05b_initial_state_probe.cpp`,
`tests/test_projected_task05b_contracts.py`,
`scripts/build_constitutive_benchmark_05b.sh`,
`scripts/run_optimization_bench_05b.sh`, `scripts/build_task05b_probe.sh`,
`scripts/run_task05b_tests.sh`, `scripts/task05b_dump_responses.py`,
`scripts/analyze_constitutive_optimization.py`,
`results/constitutive_optimization/**`, `docs/constitutive_optimization_findings.md`,
`WORK_PLAN.md`, `docs/VERIFICATION_PLAN.md`.
