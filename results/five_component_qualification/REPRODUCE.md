# Reproduce Task 07a locally

Use Debian WSL with the pinned Kratos v10.4.3 Release Ninja build and installation, GCC 13, Python 3.13, NumPy and the existing Task 06a.1, 06b and C01b observers. Run from the repository root. Environment paths can be set before sourcing the script. Use fresh output, stage and deck directories to keep historical evidence intact.

```bash
export TASK07A_STAGE=$(mktemp -d)
out=$(mktemp -d)
decks=$(mktemp -d)
source scripts/task07a/environment.sh
cp results/five_component_qualification/{interface_audit.json,implementation_design.md,REPRODUCE.md} "$out/"
python3 - "$out/baseline_source_hashes.json" <<'PY'
import hashlib, json, pathlib, sys
directory = pathlib.Path("applications/ShellConstitutiveLawsApplication/custom_constitutive")
files = sorted(directory.glob("plane_stress_j2_projected_law.*"))
target = pathlib.Path(sys.argv[1])
target.write_text(json.dumps({p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files}, indent=2) + "\n")
PY
git status --short --branch > "$out/git_status_initial.txt"
python3 -u scripts/task07a/build.py "$KRATOS_SOURCE" "$KRATOS_INSTALL/../build" "$KRATOS_INSTALL" "$TASK07A_STAGE" > "$out/build.log" 2>&1
bash scripts/task07a/build_probe.sh > "$out/native_probe_build.log" 2>&1
python3 -u -m scripts.task07a.qualify "$out" > "$out/qualification.log" 2>&1
"$TASK07A_STAGE/task07a_native_probe" contracts "$out" > "$out/native_contracts.log" 2>&1
python3 -u -m scripts.task07a.regression stock "$out/regression/stock" "$decks/stock" > "$out/regression_stock.log" 2>&1
python3 -u -m scripts.task07a.regression contact "$out/regression/contact" "$decks/contact" > "$out/regression_contact.log" 2>&1
python3 -u -m scripts.task07a.timing "$out"
python3 -m scripts.task07a.plot "$out"
python3 -m scripts.task07a.package finalize "$out"
python3 -m scripts.task07a.package verify "$out"
```

For a Windows Git checkout accessed from WSL, capture the initial Git status and run the two package commands using Windows Git and Python from PowerShell. Use a fresh results directory on the Windows drive for `$out`. This keeps both snapshots in the same checkout environment and avoids line-ending artifacts in the status.

Default observer paths are `.build/task06b/observer` and `.build/taskc01b/observer`. For fresh paths, build them with `bash scripts/task06b/build_observer.sh "$TASK07A_SECTION_OBSERVER"` and `bash scripts/taskc01b/build_native.sh "$TASK07A_CONTACT_OBSERVER"`, with the environment variables exported and referring to empty build directories. The existing Task 05b optimized probe is taken beside the baseline installation by default. `TASK07A_LEGACY_PROBE` selects a different existing executable. Contact alone uses `C01B_AB2` and `C01B_G01D_TEST` with the qualified G environment defaults. Historical raw C01b and C02 JSON is compared when present under `.build/taskc01b` and `.build/taskc02`. The portable package archives the fresh comparisons and their exit statuses.

`deterministic_inputs.csv.gz` lists the actual target strains for the campaigns in execution order. Each `incremental/PP/SSS` or gallery history prefixes a sequence beginning in a virgin state. Follow steps in increasing index. Read the corresponding material row in `parameter_sweep.csv` for `parameter/...` cases. `worst_case_reproducers.json` identifies the complete target and material for each worst metric. Earlier accepted targets for a reproducer can be read from its input sequence. The case targets, poison buffers and timing target generation for the native probe are in its C++ source.

The cost plot orders the operations as elastic stress, tangent, combined, plastic stress, tangent, combined, plastic finalize and full accepted history. The timing table also records elastic finalize. Median absolute deviation describes dispersion over three pinned processes and seven measured repetitions per process. The binary path and hash and the disassembly of the fused response are retained in the logs.
