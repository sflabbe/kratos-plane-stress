# Reproduce Task 06b

Run in Debian WSL from the repository root. The pinned checkout and Release
installation are inputs. The defaults and environment overrides are defined in
`scripts/task06a1/environment.sh`. The two thin observer extensions are compiled
against the existing libraries. Python uses NumPy and the standard library.

```bash
output="$PWD/.build/task06b-reproduction/evidence"
work="$PWD/.build/task06b-reproduction/work"
bash scripts/task06b/run_campaign.sh baseline "$output" "$work"
bash scripts/task06b/run_campaign.sh prepare "$output" "$work"
bash scripts/task06b/run_campaign.sh linear "$output" "$work"
bash scripts/task06b/run_campaign.sh canonical "$output" "$work"
bash scripts/task06b/run_campaign.sh refinement "$output" "$work"
bash scripts/task06b/run_campaign.sh spatial_fine "$output" "$work"
bash scripts/task06b/run_campaign.sh corotational "$output" "$work"
bash scripts/task06b/run_campaign.sh timing "$output" "$work"
bash scripts/task06b/run_campaign.sh package "$output" "$work"
```

Use a fresh output directory for the baseline rerun. Time the cases after the
other campaigns finish. The timing command pins the process to the first
available logical CPU and records the actual CPU in the raw rows. Wall times are
machine and load dependent. The step outcomes and engineering quantities can be
compared independently of runtime.

The archived initial and final workspace status used Windows Git, the
workspace's native Git client. The Release source checkout status was
collected separately with Git inside WSL.

To regenerate only plots from existing portable CSV files, run
`python3 scripts/task06b/plot.py results/structural_benchmarks`. To verify both
manifests against the current files, run the following command using the
campaign directory paired with the evidence package.

```bash
bash scripts/task06a1/run_python.sh scripts/task06b/package.py verify \
  results/structural_benchmarks .build/task06b/campaign
```

The portable manifest hashes text with its original bytes and with LF newline
normalization. The separate regenerable-output manifest tracks the baseline
VTK output and intermediate campaign JSON. The archived logs start with the
working directory and argument vector and end with the actual process exit
status. Individual fixed-step failures inside a successful campaign process
are recorded by run ID and step.

After packaging the canonical evidence directory, run
`bash scripts/task06b/run_campaign.sh export` to create the local ZIP and
rerun the 10 examples and 48 primary runs from the exported tree. The check
compares the numerical rows and exit status records. The native binaries
and raw intermediate output are supplied separately by the pinned environment
and the regenerating commands.
