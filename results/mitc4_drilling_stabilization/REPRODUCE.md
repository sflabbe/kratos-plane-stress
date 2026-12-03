# Reproduce 07b-C1.1-C

Run in Debian WSL from the project root. Retain the Kratos v10.4.3 Release
checkout at `96bad120e292818e24589cb5edc5a1237c89c550`, the matching
CMake/Ninja build tree, the stock installation and the 07b-B section stage.
Retain the C1.1-B source copy, overlay and observer. Use the existing
[B reproduction procedure](../mitc4_eas_local_equilibrium/REPRODUCE.md) to
reconstruct them. `TASK07BC1C_B_WORK` selects that scratch directory. The
default is `.build/task07bc1b`.

The stock, B and C libraries use separate runtime paths. The B patch hash
and exact pinned and B source hashes are verified before compilation.
The C overlay recompiles the MITC4, StructuralMechanics registration and
StructuralMechanics Python translation units. All include the changed
element declaration. The link recipes reuse the remaining Release objects
and the stock Core. The Eigen headers are required as for B. Historical
contact lifecycle regression uses its own A+B2 process.

```bash
set -euo pipefail
source scripts/task07bb/environment.sh
archive="$PWD/results/mitc4_drilling_stabilization"
work="$PWD/.build/task07bc1c"
bash scripts/task07bc1c/run.sh preflight "$archive" "$work"
bash scripts/task07bc1c/run.sh baseline "$archive" "$work"
bash scripts/task07bc1c/run.sh build "$archive" "$work"
bash scripts/task07bc1c/run.sh candidate "$archive" "$work"
bash scripts/task07bc1c/run.sh structure "$archive" "$work"
bash scripts/task07bc1c/run.sh regressions "$archive" "$work"
bash scripts/task07bc1c/run.sh stock_drilling "$archive" "$work"
bash scripts/task07bc1c/run.sh cost "$archive" "$work"
bash scripts/task07bc1c/run.sh evidence "$archive" "$work"
bash scripts/task07bc1c/run.sh final "$archive" "$work"
bash scripts/task07bc1c/run.sh package "$archive" "$work"
```

For figures use a Python with NumPy and matplotlib. Set
`TASK07BC1C_PLOT_PYTHON` to change the recorded default
`/home/sebastian/miniconda3/bin/python`. Timing repeats run after the native
campaigns finish. The complete input histories and mesh connectivity are
in `element_inputs.json` and `structural_inputs.json`. The P06 and low-load
historical comparisons use `archived_replica_inputs.json`. The original
solver decks and trajectories are in the pinned C1 and B fixtures and the
fresh outputs under `baseline_native/` and `regression/`.

## Patch and runtime selection

Apply the incremental patch from a source root with the exact archived B
blobs. Apply the cumulative patch from a source root with the three pinned
blobs. Verify with `git apply --check` before applying either patch to
an isolated copy. The `build` phase checks both applications against their
complete expected hashes and builds from the cumulative patch.
`patch_metadata.json` identifies the files, statistics and SHA-256 digests.
Keep the preserved A and B installations available for comparison.

Use the `MITCThickShellElement3D4N` registration. Set
`MITC4_EAS_REFERENCE_RESULTANT` on element Properties to the fixed
elastic reference resultant or `YIELD_STRESS * THICKNESS` for the
qualified plastic section. Supply `STABILIZATION_FACTOR` explicitly. Zero
reproduces B. The experimental input validation permits finite factors
through 0.2. The tested mechanical recommendation is 0.02 with free
normal rotations, zero drilling moments and the bounded controls
described in `supported_envelope.json`.

```bash
export PYTHONPATH="$work/overlay:$PYTHONPATH"
export LD_LIBRARY_PATH="$work/overlay:$LD_LIBRARY_PATH"
# Run from the directory containing the model and material inputs.
python3 -m scripts.task07bc1b.acceptance ProjectParameters.json
```

Configure serial static solution with the residual convergence criterion.
Use a fresh initialized element after a geometry, section or factor
change. Structural restart, initialized cloning, corotational
activation and rollback of a rejected live model are outside this scope.
Both original distorted S03 variants remain unqualified.

## Evidence integrity

Use a fresh evidence copy when reproducing. The package phase seals stable
files and computes raw and applicable LF-normalized hashes, exports files
eligible under read-only Git inspection, extracts the private archive and
verifies its raw hashes. The packaging log and zip live in the scratch
directory outside the sealed evidence tree. The execution indexes give
the actual log for each phase. Initial failed setup and reused-object
attempts are retained separately from the successful executions.
