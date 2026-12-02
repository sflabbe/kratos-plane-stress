# Reproduce C02

Run from the repository root in Debian WSL. The pinned Release binaries
and selected A+B2 interposer must match the fingerprints in
[metadata.json](metadata.json). The environment wrapper shares the C01b
path overrides. It sets OpenMP, OpenBLAS and MKL to one thread.

The campaign reuses the C01b native observer and the Task 06a.1 section
trace extension. If they are absent, build the two verification extensions
against the existing Release libraries and point the campaign at them.

```bash
mkdir -p "$PWD/.build/taskc02-observers"
export C02_OBSERVER="$PWD/.build/taskc02-observers"
export C02_SECTION_TRACE="$C02_OBSERVER"
bash scripts/taskc01b/build_native.sh "$C02_OBSERVER"
bash scripts/task06a1/build_trace.sh "$C02_SECTION_TRACE"
```

With the previously built extensions in their original locations, the two
environment overrides can be omitted. Use a fresh evidence and work
directory for the native campaign.

```bash
evidence="$PWD/.build/taskc02-reproduction/evidence"
work="$PWD/.build/taskc02-reproduction/work"
mkdir -p "$evidence"
cp results/contact_qualification/acceptance_metrics.json "$evidence/"
cp results/contact_qualification/REPRODUCE.md "$evidence/"
git --no-optional-locks status --short --branch > "$evidence/workspace_status_initial.txt"
for phase in baseline A B C supplement audit review pressure final; do
    bash scripts/taskc01b/environment.sh G python3 -m scripts.taskc02.run "$phase" \
        --out "$evidence" --work "$work" || exit "$?"
done
python3 -m scripts.taskc02.plot "$evidence"
git --no-optional-locks status --short --branch > "$evidence/workspace_status_final.txt"
python3 -m scripts.taskc02.package package --out "$evidence" --work "$work"
python3 -m scripts.taskc02.package verify --out "$evidence" --work "$work"
```

`run B` and `run C` deterministically generate only their C02 input decks.
Each native subprocess executes from a staged copy. The C02-C observer
uses the native Newton iteration cap at the specific attempted increment
in `Case.json`. Its standard and guarded executions use the same staged
inputs. For the six guarded failure controls, exit 2 is the inspected
native unsuccessful result. The ordinary example launcher uses its standard
iteration budget. The archived ledger also records the dedicated original
C01b lifecycle contrast.

Run `python3 -m scripts.taskc02.package verify` for the portable package.
Append `--work .build/taskc02` to verify local scratch outputs as raw
bytes. Text evidence has both raw and canonical LF SHA-256 values.
The continuous accepted histories are fingerprinted in the C02-C tables.
Their full per-step observations are in the regenerable JSON files.

To compare a fresh run against the archived numerical tables, use
`python3 -m scripts.taskc02.package compare --fresh "$evidence"`.
[Execution index](execution_index.log)
[Gate summary](gate_summary.json)
