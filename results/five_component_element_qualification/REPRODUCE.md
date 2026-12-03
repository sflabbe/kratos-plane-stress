# Reproducing 07b-C1 locally

The commands below run from the repository root in Debian WSL. The native
runner uses Kratos v10.4.3 Release and the existing 07b-B stage. It records
the resolved libraries and verifies the archived SHA-256 digests before and
after the campaign. It compiles the verification observer only. The existing
Task 06b residual-criterion module is used for the Newton controls. Build
that observer with the archived script if it is absent.

```bash
mkdir -p .build/task07bc1/replay
out=.build/task07bc1/replay
work=.build/task07bc1/replay_work
cp results/five_component_element_qualification/acceptance_metrics.json "$out/"
test -f .build/task06b/observer/task06b_newton.cpython-313-x86_64-linux-gnu.so ||
  bash scripts/task06b/build_observer.sh .build/task06b/observer
python3 -m scripts.task07bc1.close_baseline "$out" .build/task07bb-portable.zip
bash scripts/task07bc1/run_native.sh "$out" "$work"
bash scripts/task07bc1/regressions.sh "$out" "$work/regression"
bash scripts/task07bc1/regressions.sh "$out" "$work/regression" material
python3 -m scripts.task07bc1.report "$out"
python3 -m scripts.task07bb.portable seal "$out"
python3 -m scripts.task07bb.portable export "$out" --archive .build/task07bc1-replay.zip
```

Task 07a runs under its archived stage. The other material, section and shell
controls use the verified 07b-B libraries. The established contact driver
selects the previously verified A+B2 interposition only for contact. The
03b–06b regression drivers report grouped executable logs inside the
`regression/established/logs/regression/` directory.

The fixture module generates the coordinates and target DOFs. `reproduction_inputs.json`
records the resulting element inputs in physical units. `solver_inputs.csv`
also records the prescribed and free components and independently manufactured
loads for the actual Newton solves.

## Individual observations

```bash
source scripts/task07bb/environment.sh
work=.build/task07bc1/replay_work
export PYTHONPATH="$work/probe:.build/task06b/observer:$PYTHONPATH"
mkdir -p .build/task07bc1/s01 .build/task07bc1/d04 .build/task07bc1/p05 .build/task07bc1/diagnostics
python3 -m scripts.task07bc1.solver_controls .build/task07bc1/s01 --case S01_elastic
python3 -m scripts.task07bc1.drilling .build/task07bc1/d04 --case D04
python3 -m scripts.task07bc1.campaign .build/task07bc1/p05 --case P05
python3 -m scripts.task07bc1.diagnostics .build/task07bc1/diagnostics
```

Run `S01_plain` to observe the same accepted residual with the uninstrumented
scheme. Run `S01_legacy` with the legacy three-component section. Run
`S03_coupled_bending_shear` or `S03_subdivided` to reproduce the rejected
distorted solves. Each control starts with a fresh model.

## Verify the archived working-tree evidence

```bash
out=results/five_component_element_qualification
python3 -m scripts.task07bb.portable export "$out" --repository . --archive .build/task07bc1-portable.zip
```

The verifier extracts the archive into a fresh directory, checks its ZIP CRC
and verifies the exact SHA-256 files and text LF hashes. Neither report nor
manifest writes should run while the export is in progress. The packaging
and verification logs are external envelopes and do not belong to their own
hash list. The local ZIP is a verification artifact under the ignored
`.build/` directory.
