# Task 03a · Clean native baseline

The staging checkout started clean at `da06435c9fcc49901617965b8107fdb9e8eec244`.
The shared build uses a fresh source checkout of Kratos v10.4.3 at
`96bad120e292818e24589cb5edc5a1237c89c550` on Debian WSL2. Its source, objects
and installation are on the Debian filesystem. The stock regression run uses
the existing Windows CPython 3.12.13 environment.

All six applications installed together and their Python modules loaded
from the shared installation. The installed core reported
`10.4."3"--96bad120-Release-x86_64`. The two staging extensions and the four
upstream extensions resolved inside `.build/install/libs`. The build log
records the full source hash and the library fingerprints.

GCC 14.2.0 stopped at an internal compiler error in
`add_to_same_comdat_group` in `symtab.cc:492`. It affected multiple
KratosCore translation units, including `constitutive_law.cpp` and
`data_communicator.cpp`. The GCC 13.3.0 retry compiled those units in a clean
build directory. Both attempts are in the [build log](../results/native_baseline/build.log).

## Reproduction

Use Debian WSL2 with GCC 13.3.0, CMake 3.31.6, Ninja 1.12.1, Boost 1.83
and CPython 3.13.5 with development headers. Place the staging tree and a
fresh pinned Kratos source tree next to each other on the Linux filesystem.
The build uses C++20, Release, OpenMP, MPI off and Eigen MKL off.

```bash
git clone --depth 1 --branch v10.4.3 https://github.com/KratosMultiphysics/Kratos.git ../Kratos
git -C ../Kratos rev-parse HEAD
export CC=/usr/bin/gcc-13 CXX=/usr/bin/g++-13 CMAKE_GENERATOR=Ninja
export PYTHONNOUSERSITE=1
BUILD_SHELL_CONTACT=1 JOBS=12 bash scripts/build.sh ../Kratos
source scripts/env.sh
export OMP_NUM_THREADS=1
python3 -u scripts/check_native_install.py .build/install
python3 -u scripts/run_native_baseline.py .build/native-case-results.json
```

The runner invokes the three native modules, executes each original
`MainKratos.py` from a copy of its case directory and captures a separate
observer run for each of the five contact models. It records a process
exit code for every invocation and writes partial observations from cases
that stop during initialization.

```bash
cmake -S applications/ShellContactApplication/tests -B .build/contact-kernel \
  -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build .build/contact-kernel --parallel 1
ctest --test-dir .build/contact-kernel --output-on-failure
```

```powershell
$env:OMP_NUM_THREADS = '1'
.\.venv-stock\Scripts\python.exe -X faulthandler -m unittest -v `
  tests.test_reference tests.test_canonical_inputs tests.test_stock_replay `
  tests.test_stock_shell_contact tests.test_contact_canonical_inputs
```

## Baseline tooling

- The staging contact application exposes an explicit CMake target for the
  segmentation diagnostic. The regular shared installation excludes this
  target from its default build.
- `scripts/build.sh` supplies the source checkout's Git directory and work
  tree to CMake. Kratos looks up HEAD from the CMake process directory. The
  first clean installation reported revision `0`; supplying the source Git
  context rebuilt the version object and relinked in the same tree.
- `tests/shell_patch.py` initializes the strategy before calling `Check`,
  following `StructuralMechanicsAnalysis`. All material parameters, load
  paths and acceptance tolerances in the driver are the original ones.
- The import check verifies the embedded upstream revision and the source of
  all six Python extensions. The test runner keeps launcher and suite failures
  local to their subprocesses.
- The contact observer records raw default-triangulation area before solver
  initialization. For completed steps it samples the solved state before the
  step is finalized and reads reactions, contact-condition RHS resultants and
  solver state. All staged faces are horizontal. The observer uses their
  reference offsets and interpolated vertical translations for the physical gap.

## Independent checks

The stock and input run executed 22 tests. Eighteen passed and four had the
existing C01a expected failures. The portable contact kernel passed 1/1 with
GCC 13.3.0 in Release. The records are in the [test log](../results/native_baseline/test.log).

## Constitutive baseline

The original `tests.test_native` process stopped with SIGSEGV at
`strategy.Check()` in the direct MITC4 patch. Running its nine tests
independently gave eight passes and reproduced that crash. In pinned Kratos,
`MITCThickShellElement3D4N::Check` dereferences `mConstitutiveLawVector[0]`.
`Initialize` populates that vector. After adopting the standard analysis
lifecycle in the test driver, the complete suite passed 9/9 with the same
compiled libraries. The test log retains both outcomes.

| Constitutive case | Original `MainKratos.py` | `tests.test_canonical_native` reaction checks |
|---|---|---|
| `j2_hardening_shell_patch` | Exit 0 | PASS |
| `j2_projected_mitc4_patch` | Exit 0 | PASS |
| `j2_projected_shell_patch` | Exit 0 | PASS |
| `no_tension_shell_patch` | Exit 0 | PASS |

## Staged shell contact

The signed force columns below are the Z-component of the contact-condition
RHS summed on the slave and the model reactions on each plate. The
full-step record includes all vector components, condition equation IDs,
per-step physical gap, and free-node displacements. The test log preserves
nonlinear convergence norms and ratios.

| Case | Analytical / raw overlap (mm²) | Contact DOFs per condition | Assembled equations / free DOFs | Observed outcome |
|---|---:|---:|---:|---|
| `normal_full_overlap` | 100 / 100 | 48 | 48 / 0 | Exit 0. Four steps, one iteration each. At t=1, gap −0.05 mm, slave contact force +10 N, master/slave reaction +10/−10 N. |
| `normal_partial_overlap` | 50 / 46.875 | 36 × 4 | Assembly unreached | Exit 1. Reference physical gap 0 mm. Condition 4 rejected zero quadrature weights during initialization. |
| `normal_no_overlap` | 0 / 0 | 36 × 4 | 48 / 0 | Exit 0. Four steps, one iteration each. Contact force zero, reactions at roundoff, disjoint plane gap −0.1 mm at t=1. |
| `friction_cycle` | 100 / 100 | 48 | 48 / 0 | Exit 0. All 24 steps converged in one iteration each. Signed forces and moments are tabulated below. |
| `normal_free_dofs` | 100 / 100 | 48 | 48 / 4 | Exit 0. Four steps, one iteration each. At t=1, gap −0.1 mm, slave contact force +20 N, master reaction +20 N, free slave reaction at roundoff. Final slave `u_z` was −0.05 mm at each free node. |

The free-DOF case gave `u_z` of +0.025, 0, −0.025 and −0.05 mm at
t=0.25, 0.50, 0.75 and 1.00, in that order. Its largest absolute displacement
error from `0.05 - 0.1*t` was approximately `6.2e-15 mm`. The other three
completed cases also passed the existing contact gallery assertions.

| Friction cycle t | Gap (mm) | Slave contact RHS X/Z (N) | Master reaction X/Z (N) | Slave reaction X/Z (N) | Master/slave reaction moment Y (N mm) |
|---:|---:|---:|---:|---:|---:|
| 1 | −0.10 | 0 / +20 | 0 / +20 | 0 / −20 | 0 / 0 |
| 2 | −0.10 | −1 / +20 | −1 / +20 | +1 / −20 | −1 / −2 |
| 3 | −0.10 | −6 / +20 | −6 / +20 | +6 / −20 | −6 / −12 |
| 4 | +0.10 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| 5 | +0.10 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| 6 | −0.10 | 0 / +20 | 0 / +20 | 0 / −20 | 0 / 0 |

The partial-overlap pairs gave 31.25, 6.25, 6.25 and 3.125 mm² from
both direct cell area and the raw order-4 weight sum. The analytical pair
targets are 31.25, 6.25, 6.25 and 6.25 mm². Pair 4 (slave element 4, master
element 2) reproduces G02 and contains six zero weights in the 12 returned
points. Its condition stopped with `Invalid mortar weight.` The benchmark
therefore produced no solved reactions, assembled equation count or Newton
history. Its four raw pair observations are retained. The other four
benchmarks completed 36 steps in aggregate.

## Decision

- **Shared build operational.** All imports verified from the clean pinned
  Release installation.
- **Constitutive regression pass.** The original direct patch failed during
  API setup. The corrected test lifecycle yielded nine passes and all four
  canonical reaction checks passed.
- **Contact benchmark execution.** Four cases passed their existing checks.
  The partial-overlap case failed before global assembly, with a measured
  upstream segmentation error. This is the single error in
  `tests.test_contact_canonical_native`.
- **Geometry correction required.** G01, G02 and G03 reproduce in both
  specializations independently of equilibrium. G02 also accounts for the
  observed staged partial-overlap failure.
- **Contact and solver coverage.** The passing cases met the existing
  resultant, reaction and equilibrium targets. The portable kernel
  tangent check passed. The partial-overlap case did not exercise the
  assembled contact residual, tangent or global Newton iteration.

[Build and case metadata](../results/native_baseline/metadata.json) ·
[Full test log](../results/native_baseline/test.log) ·
[Mortar findings](mortar_segmentation_findings.md)
