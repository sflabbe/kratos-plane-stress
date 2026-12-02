# Reproduce C01b

Run from the repository root in Debian WSL. The pinned Kratos v10.4.3 Release
installation, the archived stock libraries and the previously qualified G01d
interposition library are inputs. Their paths and SHA-256 values are in
[metadata.json](metadata.json). The environment wrapper allows equivalent
paths via `KRATOS_SOURCE`, `KRATOS_INSTALL`, `C01B_STOCK_LIBS`, `C01B_AB2` and
`C01B_G01D_TEST`. Keep the prior focused `membership-AB2` executable beside
`AB2.so`. The loader fingerprints must agree with the recorded configurations.

```bash
evidence="$PWD/.build/taskc01b-reproduction/evidence"
work="$PWD/.build/taskc01b-reproduction/work"
mkdir -p "$evidence"
cp results/modern_shell_contact/acceptance_metrics.json "$evidence/"
git --no-optional-locks status --short --branch > "$evidence/workspace_status_initial.txt"
bash scripts/taskc01b/environment.sh G python3 -m scripts.taskc01b.campaign legacy "$evidence" "$work"
bash scripts/taskc01b/environment.sh G python3 -m scripts.taskc01b.campaign focused "$evidence" "$work"
bash scripts/taskc01b/environment.sh S python3 -m scripts.taskc01b.campaign legacy "$evidence" "$work"
python3 -m scripts.taskc01b.generate --evidence "$evidence"
bash scripts/taskc01b/environment.sh G python3 -m scripts.taskc01b.campaign build "$evidence" "$work"
bash scripts/taskc01b/environment.sh G python3 -m scripts.taskc01b.campaign modern "$evidence" "$work"
bash scripts/taskc01b/environment.sh S python3 -m scripts.taskc01b.campaign modern "$evidence" "$work"
python3 -m scripts.taskc01b.package collect "$evidence" "$work"
python3 -m scripts.taskc01b.plot "$evidence"
git --no-optional-locks status --short --branch > "$evidence/workspace_status_final.txt"
cp results/modern_shell_contact/REPRODUCE.md "$evidence/"
python3 -m scripts.taskc01b.package manifest "$evidence" "$work"
python3 -m scripts.taskc01b.package verify "$evidence" "$work"
```

Each `logs/*.log` gives the executable command, staged working directory,
dynamic-library and thread settings, output and exit status. The five original
inputs are copied to scratch paths for the launchers and observers. A stock
segmentation failure is an expected control. The forced one-iteration run
reproduces finalization after a false Newton return. See [test.log](test.log).
The small translated-edge row of the previously qualified standalone G01d
executable was intermittent on repetition. The focused replay preserves
individual exit codes and classifies that specific signature in
[segmentation_environment_checks.csv](segmentation_environment_checks.csv).
The original partial-overlap deck and captured geometry are checked separately.

Run an individual standalone example by passing its absolute directory as the
first Bash argument. This checks all four inputs before launching:

```bash
deck="$PWD/examples/contact_structural_mechanics/modern_shell_validation/e02_flexible"
bash scripts/taskc01b/environment.sh G bash -c '
    cd "$1" && test -f MainKratos.py && test -f Mesh.mdpa &&
    test -f ProjectParameters.json && test -f StructuralMaterials.json &&
    python3 -u MainKratos.py
' _ "$deck"
```

Run `python3 -m scripts.taskc01b.package verify results/modern_shell_contact`
to check the portable files alone. Append the matching work directory to check
raw intermediate output and observer binaries as well. Text files carry raw
and canonical LF SHA-256 values. Binary files use their raw bytes. The local
`WORK_PLAN.md` follows the pre-existing Git ignore rule.

Compare the archived numerical rows with a fresh campaign using
`python3 -m scripts.taskc01b.package compare results/modern_shell_contact "$evidence"`.
This verifies the numerical tables after dropping measured wall times.
The standalone translated-edge results carry their own per-run status.
